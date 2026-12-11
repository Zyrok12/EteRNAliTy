import gzip
import json
from pathlib import Path
from datetime import date

import numpy as np
import pandas as pd
import pytest
import yaml

from rnadata.models import (MODELS, best_prediction, collect_predictions, collect_runs,
                            find_predictions, input_text, write_inputs)

TID = "9XYZ_A"


def targets():
    return pd.DataFrame({"pdb_id": ["9XYZ", "8ABC"], "label_asym_id": ["A", "B"],
                         "seqres_seq": ["GGAXU", "ACGUACGU"], "length": [150, 30],
                         "deposit_date": ["2025-08-01", "2024-01-01"],
                         "release_date": ["2025-09-01", "2024-02-01"]})


def test_input_formats_single_rna_chain_no_msa():
    b = yaml.safe_load(input_text("boltz2", TID, "GGAXU"))
    assert b["sequences"] == [{"rna": {"id": "A", "sequence": "GGANU"}}] and b["version"] == 1
    assert input_text("chai1", TID, "ggau") == ">rna|name=9XYZ_A\nGGAU\n"
    p = json.loads(input_text("protenix", TID, "GGAU"))
    assert p == [{"name": TID, "sequences": [{"rnaSequence": {"sequence": "GGAU", "count": 1}}]}]
    o = json.loads(input_text("openfold3", TID, "GGAU"))
    # only fields OpenFold3 0.5.1 accepts on a chain (extra keys are rejected)
    assert o["queries"][TID]["chains"] == [{"molecule_type": "rna", "chain_ids": "A", "sequence": "GGAU"}]
    with pytest.raises(ValueError):
        input_text("af4", TID, "GGAU")


@pytest.mark.parametrize("model", MODELS)
def test_write_inputs_length_sorted_and_stale_files_removed(tmp_path, model):
    (tmp_path / f"OLD_A{'.yaml' if model == 'boltz2' else '.json' if model in ('protenix', 'openfold3') else '.fasta'}").write_text("x")
    assert write_inputs(model, targets(), tmp_path) == 2
    assert (tmp_path / "order.txt").read_text() == "8ABC_B\n9XYZ_A\n"     # shortest first
    assert not any(p.name.startswith("OLD_A") for p in tmp_path.iterdir())


def _fake_outputs(model, d):
    """Files laid out exactly as each model writes them (2 seeds x 2 samples)."""
    for seed in (1, 2):
        for k in (0, 1):
            score = 0.1 * seed + 0.01 * k            # best: seed 2, sample 1
            if model == "boltz2":
                p = d / f"seed_{seed}" / f"boltz_results_{TID}" / "predictions" / TID
                p.mkdir(parents=True, exist_ok=True)
                (p / f"{TID}_model_{k}.cif").write_text("data_x\n")
                (p / f"confidence_{TID}_model_{k}.json").write_text(json.dumps(
                    {"confidence_score": score, "ptm": 0.5, "complex_plddt": 0.62}))
            elif model == "chai1":
                p = d / f"seed_{seed}"
                p.mkdir(parents=True, exist_ok=True)
                (p / f"pred.model_idx_{k}.cif").write_text("data_x\n")
                np.savez(p / f"scores.model_idx_{k}.npz", aggregate_score=np.array([score]),
                         ptm=np.array([0.5]))
            elif model == "protenix":
                p = d / TID / f"seed_{seed}" / "predictions"
                p.mkdir(parents=True, exist_ok=True)
                (p / f"{TID}_sample_{k}.cif").write_text("data_x\n")
                (p / f"{TID}_summary_confidence_sample_{k}.json").write_text(json.dumps(
                    {"ranking_score": score, "ptm": 0.5, "plddt": 62.0}))
            else:
                p = d / TID / f"seed_{seed}"
                p.mkdir(parents=True, exist_ok=True)
                prefix = p / f"{TID}_seed_{seed}_sample_{k + 1}"
                prefix.with_name(prefix.name + "_model.cif").write_text("data_x\n")
                prefix.with_name(prefix.name + "_confidences_aggregated.json").write_text(json.dumps(
                    {"sample_ranking_score": score, "ptm": 0.5, "avg_plddt": 62.0}))


@pytest.mark.parametrize("model", MODELS)
def test_find_predictions_and_best_by_model_ranking(tmp_path, model):
    _fake_outputs(model, tmp_path / TID)
    rows = find_predictions(model, tmp_path / TID, TID)
    assert len(rows) == 4 and {r["seed"] for r in rows} == {1, 2}
    best = best_prediction(rows)
    assert best["seed"] == 2 and best["sample"] == (2 if model == "openfold3" else 1)
    assert best["ptm"] == 0.5
    if model != "chai1":                 # Chai-1 pLDDT comes from the CIF B-factors
        assert best["plddt"] == 62.0


def test_best_prediction_falls_back_to_ptm():
    rows = [{"seed": 1, "sample": 0, "ranking_score": None, "ptm": 0.3, "plddt": 50},
            {"seed": 1, "sample": 1, "ranking_score": None, "ptm": 0.6, "plddt": 40}]
    assert best_prediction(rows)["sample"] == 1
    assert best_prediction([]) is None


def test_collect_predictions_copies_top_model(tmp_path):
    raw = tmp_path / "raw"
    _fake_outputs("protenix", raw / TID)
    df = collect_predictions("protenix", raw, [TID, "MISSING_A"], tmp_path / "res")
    assert list(df["target_id"]) == [TID] and df.loc[0, "n_predictions"] == 4
    src = raw / TID / TID / "seed_2" / "predictions" / f"{TID}_sample_1.cif"
    assert gzip.decompress((tmp_path / "res" / "models" / f"{TID}.cif.gz").read_bytes()) == src.read_bytes()
    assert (tmp_path / "res" / "predictions.tsv").exists()
    assert df.loc[0, "source"].endswith("seed_2/predictions/9XYZ_A_sample_1.cif")


def test_collect_runs_status_memory_and_retries(tmp_path):
    job = tmp_path / "job_20261204_100000"
    (job / "logs").mkdir(parents=True)
    (job / "logs" / "A.seed_1.attempt1.log").write_text("ok\n")
    (job / "logs" / "B.seed_1.attempt1.log").write_text("torch.OutOfMemoryError: CUDA out of memory\n")
    (job / "logs" / "B.seed_1.attempt2.log").write_text("CUDA out of memory\n")
    (job / "logs" / "C.seed_1.attempt1.log").write_text("killed\n")
    (job / "timing.tsv").write_text(
        "target\tunit\tstart\tend\texit_code\tgpu_model\tattempt\tlog\n"
        "A\tseed_1\t100\t150\t0\tV100\t1\tA.seed_1.attempt1.log\n"
        "B\tseed_1\t200\t210\t1\tV100\t1\tB.seed_1.attempt1.log\n"
        "B\tseed_1\t210\t220\t1\tV100\t2\tB.seed_1.attempt2.log\n"
        "C\tseed_1\t300\t400\t124\tV100\t1\tC.seed_1.attempt1.log\n")
    (job / "mem.log").write_text("120.0, 5000\n140.0, 7000\n215.0, 31000\n")
    df = collect_runs(tmp_path, "boltz2", tmp_path / "out" / "boltz2_runs.tsv").set_index("target_id")
    assert df.loc["A", "status"] == "ok" and df.loc["A", "peak_gpu_mem_mib"] == 7000
    assert bool(df.loc["A", "first_in_job"]) is True
    assert df.loc["B", "status"] == "oom" and df.loc["B", "attempt"] == 2
    assert df.loc["C", "status"] == "timeout" and df.loc["C", "wall_s"] == 100
    assert (tmp_path / "out" / "boltz2_runs.tsv").exists()


def test_smoke_targets_pick_three_lengths():
    from rnadata.cli import smoke_targets
    t = pd.DataFrame({"length": [21, 70, 80, 160, 390, 495]})
    assert list(smoke_targets(t)["length"]) == [80, 160, 390]


def test_parse_tm_rmsd_uses_native_normalisation():
    from rnadata.scoring import parse_tm_rmsd
    out = ("#PDBchain1\tPDBchain2\tTM1\tTM2\tRMSD\tID1\tID2\tIDali\tL1\tL2\tLali\n"
           "pred.cif:A\tnative.pdb.gz:A\t0.5100\t0.4800\t6.21\t1\t1\t1\t76\t80\t76\n")
    assert parse_tm_rmsd(out) == (0.48, 6.21)


def test_new_to_model_uses_each_models_own_cutoff_by_release_date():
    from rnadata.config import load_config
    from rnadata.scoring import new_to_model
    cfg = load_config()
    # the third was deposited before OpenFold3's cutoff but released after: never public to it
    t = pd.DataFrame({"deposit_date": ["2023-07-01", "2025-06-01", "2025-05-15", "2025-07-15"],
                      "release_date": ["2023-09-01", "2025-06-29", "2025-08-20", "2025-09-01"]})
    assert list(new_to_model(t, "openfold3", cfg)) == [False, False, True, True]
    assert new_to_model(t, "boltz2", cfg).all() and new_to_model(t, "af3", cfg).all()


def test_plan_query_reuses_chunks_whose_best_hit_is_still_a_reference():
    from rnadata.model_similarity import plan_query
    chunks = [(0.8, "R2_A", ["R1_A.pdb", "R2_A.pdb"]), (0.5, "R4_A", ["R4_A.pdb"])]
    # earlier cutoff: R2 is gone -> chunk 0 rerun on what is left, chunk 1 reused, R3 is new
    best, todo, n = plan_query({"R1_A.pdb", "R3_A.pdb", "R4_A.pdb"}, chunks)
    assert best == (0.5, "R4_A") and todo == ["R1_A.pdb", "R3_A.pdb"] and n == 1
    # later cutoff: every old chunk reused, only the new chain is aligned
    best, todo, n = plan_query({"R1_A.pdb", "R2_A.pdb", "R4_A.pdb", "R5_A.pdb"}, chunks)
    assert best == (0.8, "R2_A") and todo == ["R5_A.pdb"] and n == 2
    # a missing chunk list, or no stage 7 result: align everything
    assert plan_query({"R1_A.pdb"}, [(0.8, "R2_A", None)]) == ((0.0, ""), ["R1_A.pdb"], 0)
    assert plan_query({"R1_A.pdb"}, None) == ((0.0, ""), ["R1_A.pdb"], 0)


def _ref_rows():
    #       name  released     cluster resolution
    rows = [("1R1", "2020-01-01", "c1", 2.0), ("2R2", "2022-01-01", "c2", 2.0),
            ("3R3", "2020-06-01", "c2", 3.5), ("4R4", "2019-01-01", "c3", 2.0),
            ("5R5", "2024-01-01", "c4", 2.0)]
    return pd.DataFrame({"pdb_id": [r[0] for r in rows], "label_asym_id": "A",
                         "release_date": [r[1] for r in rows], "deposit_date": [r[1] for r in rows],
                         "clu90": [r[2] for r in rows], "resolution": [r[3] for r in rows],
                         "polymer_type": "RNA", "length": 50, "n_observed": 50, "coverage": 1.0,
                         "seqres_seq": ["A" * 50, "C" * 50, "G" * 50, "U" * 50, "AC" * 25],
                         "structure_path": "x", "split": ["reference"] * 4 + ["test"]})


def test_cutoff_similarity_reuses_stage7_and_aligns_only_the_rest(tmp_path, monkeypatch):
    import copy
    import rnadata.model_similarity as ms
    import rnadata.similarity as sim
    from rnadata import extract
    from rnadata.config import load_config
    monkeypatch.setenv("RNA_CACHE", str(tmp_path))
    cfg = copy.deepcopy(load_config())
    cfg["similarity"]["chunk_size"] = 2
    refs = _ref_rows()
    refs.to_csv(tmp_path / "chains.tsv", sep="\t", index=False)
    refs.to_csv(tmp_path / "stage6.tsv", sep="\t", index=False)
    s7 = tmp_path / "work" / "similarity"
    (s7 / "lists").mkdir(parents=True)
    # stage 7 (references 1R1, 2R2, 4R4; 3R3 is not its cluster's representative)
    rows = ["query\tchunk\tmax_tm\tmax_tm_ref"]
    for q in ("8OLD_A", "9NEW_A"):
        (s7 / "lists" / f"{q}.0.txt").write_text("1R1_A.pdb\n2R2_A.pdb\n")
        (s7 / "lists" / f"{q}.1.txt").write_text("4R4_A.pdb\n")
        rows += [f"{q}\t0\t0.8\t2R2_A", f"{q}\t1\t0.5\t4R4_A"]
    (s7 / sim.done_name(cfg)).write_text("\n".join(rows) + "\n")
    pair = {"1R1_A": 0.6, "2R2_A": 0.8, "3R3_A": 0.7, "4R4_A": 0.5, "5R5_A": 0.9}
    aligned = []

    def fake_usalign(cfg, query_file, ref_dir, ref_list):
        names = [n[:-4] for n in Path(ref_list).read_text().split()]
        aligned.extend((Path(query_file).stem, n) for n in names)
        return max((pair[n], n) for n in names)

    monkeypatch.setattr(extract, "run_extract", lambda df, cfg, workers=4: (df, df.iloc[:0]))
    monkeypatch.setattr(ms, "_cluster90", lambda refs, cfg, work: refs["clu90"])
    monkeypatch.setattr(sim, "_seq_similarity", lambda cfg, q, r, work: {})
    monkeypatch.setattr(sim, "make_c3", lambda *a, **k: None)
    monkeypatch.setattr(sim, "usalign_max_tm", fake_usalign)
    targets = pd.DataFrame({"pdb_id": ["8OLD", "9NEW"], "label_asym_id": "A",
                            "deposit_date": ["2024-01-01", "2025-08-01"],
                            "release_date": ["2024-02-01", "2025-09-01"], "length": 50,
                            "n_observed": 50, "structure_path": "x", "seqres_seq": "A" * 50})

    early = ms.cutoff_similarity(date(2021, 9, 30), targets, cfg, workers=1).set_index("target_id")
    # 2R2 released 2022 -> gone; 3R3 becomes c2's representative. Chunk 1 (best 4R4) is reused.
    assert sorted(aligned) == [("8OLD_A", "1R1_A"), ("8OLD_A", "3R3_A"),
                               ("9NEW_A", "1R1_A"), ("9NEW_A", "3R3_A")]
    assert early.loc["8OLD_A", "max_tm"] == 0.7 and early.loc["8OLD_A", "max_tm_ref"] == "3R3_A"
    assert early.loc["8OLD_A", "n_chunks_reused"] == 1 and early.loc["8OLD_A", "n_aligned"] == 2

    aligned.clear()
    late = ms.cutoff_similarity(date(2025, 6, 30), targets, cfg, workers=1).set_index("target_id")
    # only 9NEW is new to this model; every stage 7 chunk holds, only 5R5 (2024) is aligned
    assert list(late.index) == ["9NEW_A"] and aligned == [("9NEW_A", "5R5_A")]
    assert late.loc["9NEW_A", "max_tm"] == 0.9 and late.loc["9NEW_A", "n_chunks_reused"] == 2


def test_by_model_table_and_primary_cutoff_copied(tmp_path, monkeypatch):
    import rnadata.model_similarity as ms
    from rnadata.config import load_config
    t = targets().assign(max_seqid=[0.9, 0.2], seq_hit=[True, True], max_tm=[0.7, 0.3],
                         max_tm_ref=["1ABC_A", "2DEF_B"], release_date=["2025-09-01", "2024-03-01"])
    t.to_csv(tmp_path / "targets_mvp.tsv", sep="\t", index=False)
    calls = []

    def fake(cut, targets, cfg, workers, plan_only=False, models=None):
        calls.append(cut)
        new = targets[ms.new_to_model(targets, cut)]
        return pd.DataFrame({"target_id": ms._key(new).values, "max_tm": 0.5})

    monkeypatch.setattr(ms, "cutoff_similarity", fake)
    table = ms.run_model_similarity(load_config(), workers=1, results=tmp_path)
    assert date(2023, 6, 1) not in calls                       # boltz2 = stage 7, copied
    assert sorted(calls) == [date(2021, 1, 12), date(2021, 9, 30), date(2025, 6, 30)]
    b = table[table["model"] == "boltz2"].set_index("target_id")
    assert b.loc["9XYZ_A", "max_tm"] == 0.7
    of3 = table[table["model"] == "openfold3"].set_index("target_id")
    assert of3.loc["9XYZ_A", "new_to_model"] and of3.loc["9XYZ_A", "max_tm"] == 0.5
    assert not of3.loc["8ABC_B", "new_to_model"] and pd.isna(of3.loc["8ABC_B", "max_tm"])
    assert set(table["model"]) == {"af3", "boltz2", "chai1", "protenix", "openfold3"}
    assert (tmp_path / "similarity_by_model.tsv").exists()


# ---- extended targets ------------------------------------------------------------------------

def _write_sets(res):
    res.mkdir(parents=True, exist_ok=True)
    targets().assign(max_seqid=[0.9, 0.2], seq_hit=[True, True], max_tm=[0.7, 0.3],
                     max_tm_ref=["1ABC_A", "2DEF_B"]).to_csv(res / "targets_mvp.tsv", sep="\t", index=False)
    pd.DataFrame({"pdb_id": ["7AAA", "7BBB"], "label_asym_id": "A", "seqres_seq": ["GGGG", "CCCC"],
                  "length": [40, 60], "deposit_date": ["2021-05-01", "2022-03-01"],
                  "release_date": ["2021-06-01", "2022-04-01"],
                  "extended_for": ["chai1", "af3,chai1"]}).to_csv(
        res / "targets_extended.tsv", sep="\t", index=False)


def test_load_targets_and_model_sets(tmp_path):
    from rnadata.config import load_config, model_cutoffs
    from rnadata.targets import in_model_set, load_targets, target_key
    _write_sets(tmp_path)
    cut = model_cutoffs(load_config())
    chai, af3 = load_targets("chai1", tmp_path), load_targets("af3", tmp_path)
    assert list(target_key(chai)) == ["9XYZ_A", "8ABC_B", "7AAA_A", "7BBB_A"]
    assert list(target_key(af3)) == ["9XYZ_A", "8ABC_B", "7BBB_A"]
    assert set(load_targets("boltz2", tmp_path)["target_set"]) == {"mvp"}
    t = load_targets(results=tmp_path)
    assert list(in_model_set(t, "chai1", cut["chai1"])) == [True, True, True, True]
    assert list(in_model_set(t, "af3", cut["af3"])) == [True, True, False, True]
    assert list(in_model_set(t, "boltz2", cut["boltz2"])) == [True, True, False, False]
    assert list(in_model_set(t, "openfold3", cut["openfold3"])) == [True, False, False, False]


def test_model_inputs_include_the_models_extended_targets(tmp_path):
    from rnadata.cli import main
    _write_sets(tmp_path / "res")
    main(["model-inputs", "chai1", "--out", str(tmp_path / "in"), "--results", str(tmp_path / "res")])
    assert (tmp_path / "in" / "order.txt").read_text().split() == ["8ABC_B", "7AAA_A", "7BBB_A", "9XYZ_A"]   # by length
    main(["model-inputs", "protenix", "--out", str(tmp_path / "in2"), "--results", str(tmp_path / "res")])
    assert "7AAA_A" not in (tmp_path / "in2" / "order.txt").read_text()


def test_model_inputs_only_judged_targets_unless_all(tmp_path):
    from rnadata.cli import main
    _write_sets(tmp_path / "res")
    res = ["--results", str(tmp_path / "res")]
    main(["model-inputs", "protenix", "--out", str(tmp_path / "judged"), *res])
    assert (tmp_path / "judged" / "order.txt").read_text().split() == ["9XYZ_A"]   # after 2025-06-30
    main(["model-inputs", "protenix", "--out", str(tmp_path / "all"), "--all", *res])
    assert sorted((tmp_path / "all" / "order.txt").read_text().split()) == ["8ABC_B", "9XYZ_A"]
    main(["model-inputs", "boltz2", "--out", str(tmp_path / "b"), *res])
    assert sorted((tmp_path / "b" / "order.txt").read_text().split()) == ["8ABC_B", "9XYZ_A"]


def test_build_extended_new_sequences_per_early_cutoff(tmp_path, monkeypatch):
    from rnadata import extract
    from rnadata.config import load_config
    from rnadata.targets import build_extended, read_frozen_extended, write_extended
    monkeypatch.setenv("RNA_CACHE", str(tmp_path / "cache"))
    monkeypatch.setattr(extract, "run_extract", lambda df, cfg, workers=4: (
        df.assign(n_observed=df["length"], coverage=1.0, structure_path="none"), df.iloc[:0]))
    base = dict(label_asym_id="A", polymer_type="RNA", context="rna_monomer", resolution=2.5,
                n_unknown=0, split="reference")
    c = lambda pdb, seq, dep, rel, **kw: {**base, "pdb_id": pdb, "seqres_seq": seq, "length": len(seq),
                                          "deposit_date": dep, "release_date": rel, **kw}
    chains = pd.DataFrame([
        c("7AAA", "G" * 40, "2021-05-01", "2021-06-01"),
        c("7BBB", "C" * 60, "2022-03-01", "2022-04-01"),
        c("7CCC", "A" * 50, "2022-04-01", "2022-05-01"),
        c("7DDD", "U" * 30, "2022-05-01", "2022-06-01", context="protein_rna"),
        c("7EEE", "AC" * 300, "2022-06-01", "2022-07-01"),
        c("7GGG", "GC" * 20, "2021-08-01", "2021-11-01"),         # held: deposited before AF3's cutoff
        c("7FFF", "GU" * 20, "2023-05-01", "2023-08-01", split="grey"),
        c("6OLD", "CU" * 20, "2020-05-01", "2020-06-01"),
        c("9XYZ", "GA" * 40, "2024-02-01", "2024-03-01", split="test"),
    ])
    mvp = pd.DataFrame({"seqres_seq": ["A" * 50, "GA" * 40]})     # 7CCC's sequence is in the MVP
    cfg = load_config()
    ext = build_extended(chains, mvp, cfg, workers=1).set_index("pdb_id")
    # 7DDD: protein context; 7EEE: > 500 nt; 7CCC: sequence already an MVP target; 9XYZ: deposited
    # after 2023-06-01 (MVP); 6OLD: released before every cutoff
    assert sorted(ext.index) == ["7AAA", "7BBB", "7FFF", "7GGG"]
    assert ext.loc["7AAA", "extended_for"] == "chai1"                  # released before AF3's cutoff
    assert ext.loc["7BBB", "extended_for"] == "af3,chai1"
    assert ext.loc["7GGG", "extended_for"] == "af3,chai1"              # released after it
    assert ext.loc["7FFF", "extended_for"] == "af3,boltz2,chai1"       # grey: new to Boltz-2 too
    assert ext.loc["7AAA", "split"] == "reference"                     # main split kept
    frozen = tmp_path / "extended_targets.txt"
    write_extended(ext.reset_index(), cfg, results=tmp_path / "res", frozen_path=frozen)
    assert read_frozen_extended(frozen) == {"7AAA_A": "chai1", "7GGG_A": "af3,chai1",
                                            "7FFF_A": "af3,boltz2,chai1", "7BBB_A": "af3,chai1"}
    again = build_extended(chains, mvp, cfg, workers=1, frozen=read_frozen_extended(frozen))
    assert list(again["pdb_id"]) == ["7AAA", "7FFF", "7GGG", "7BBB"]     # by length
    assert list(again["extended_for"]) == ["chai1", "af3,boltz2,chai1", "af3,chai1", "af3,chai1"]


def test_merge_extended_keeps_frozen_targets_and_one_target_per_sequence():
    from rnadata.targets import merge_extended
    frozen = {"7AAA_A": "chai1", "7BBB_A": "af3", "7CCC_A": "chai1"}
    seq_of = {"7AAA_A": "GGGG", "7BBB_A": "CCCC", "7CCC_A": "CCCC"}    # 7BBB and 7CCC: same sequence
    new = pd.DataFrame({"pdb_id": ["7AAA", "7DDD", "7EEE", "7FFF"], "label_asym_id": "A",
                        "seqres_seq": ["GGGG", "CCCC", "UUUU", "AAAA"],
                        "extended_for": ["af3,chai1", "af3,boltz2,chai1", "af3,chai1", "boltz2"]})
    out = merge_extended(frozen, seq_of, new)
    assert out["7AAA_A"] == "af3,chai1"            # model added to the frozen target
    assert out["7BBB_A"] == "af3,boltz2"           # same sequence as 7DDD: no second target
    assert out["7CCC_A"] == "chai1" and "7DDD_A" not in out
    assert out["7EEE_A"] == "af3,chai1" and out["7FFF_A"] == "boltz2"
    assert merge_extended(frozen, seq_of, new.iloc[:0]) == frozen      # nothing found: unchanged


def test_add_clusters_takes_stage6_clusters_by_sequence():
    from rnadata.targets import add_clusters
    ext = pd.DataFrame({"pdb_id": ["7AAA", "7BBB"], "label_asym_id": ["A", "B"],
                        "seqres_seq": ["GGGA", "CCCU"]})
    s6 = pd.DataFrame({"seqres_seq": ["GGGA", "GGGA", "CCCU", "AAAA"],
                       "clu100": ["u1", "u1", "u2", "u3"], "clu90": ["u1", "u1", "u3", "u3"],
                       "clu80": ["u3", "u3", "u3", "u3"]})
    out = add_clusters(ext, s6)
    assert list(out["clu90"]) == ["u1", "u3"] and list(out["clu80"]) == ["u3", "u3"]
    assert len(out) == 2                                       # duplicate stage 6 rows not repeated
    with pytest.raises(ValueError, match="7CCC_A"):
        add_clusters(pd.DataFrame({"pdb_id": ["7CCC"], "label_asym_id": ["A"],
                                   "seqres_seq": ["UUUU"]}), s6)


def test_similarity_queries_include_extended_targets(tmp_path, monkeypatch):
    import rnadata.model_similarity as ms
    from rnadata.config import load_config
    _write_sets(tmp_path)
    calls = {}

    def fake(cut, targets, cfg, workers, plan_only=False, models=None):
        q = targets[ms.new_to_model(targets, cut, models)]
        calls[cut] = sorted(ms._key(q))
        return pd.DataFrame({"target_id": ms._key(q).values, "max_tm": 0.5})

    monkeypatch.setattr(ms, "cutoff_similarity", fake)
    table = ms.run_model_similarity(load_config(), workers=1, results=tmp_path)
    assert calls[date(2021, 1, 12)] == ["7AAA_A", "7BBB_A", "8ABC_B", "9XYZ_A"]     # chai1
    assert calls[date(2021, 9, 30)] == ["7BBB_A", "8ABC_B", "9XYZ_A"]               # af3
    assert calls[date(2025, 6, 30)] == ["9XYZ_A"]                                   # openfold3
    af3 = table[table["model"] == "af3"].set_index("target_id")
    assert af3.loc["7BBB_A", "new_to_model"] and not af3.loc["7AAA_A", "new_to_model"]
    assert pd.isna(table[(table["model"] == "boltz2")].set_index("target_id").loc["7BBB_A", "max_tm"])


def test_same_cutoff_similarity_is_reused_not_recomputed(tmp_path, monkeypatch):
    import rnadata.model_similarity as ms
    from rnadata.config import load_config
    _write_sets(tmp_path)
    pd.DataFrame({"target_id": ["9XYZ_A", "8ABC_B"], "model": "openfold3", "cutoff": "2025-06-30",
                  "new_to_model": [True, False], "max_seqid": [0.4, None], "seq_hit": [True, None],
                  "max_tm": [0.61, None], "max_tm_ref": ["8QQQ_A", None]}).to_csv(
        tmp_path / "similarity_by_model.tsv", sep="\t", index=False)
    called = []
    monkeypatch.setattr(ms, "cutoff_similarity", lambda *a, **k: called.append(a[0]))
    table = ms.run_model_similarity(load_config(), models=["protenix"], workers=1, results=tmp_path)
    assert not called                                   # protenix shares openfold3's cutoff
    p = table[table["model"] == "protenix"].set_index("target_id")
    assert p.loc["9XYZ_A", "max_tm"] == 0.61 and p.loc["9XYZ_A", "max_tm_ref"] == "8QQQ_A"
    assert not p.loc["8ABC_B", "new_to_model"]
    assert set(table["model"]) == {"openfold3", "protenix"}   # other rows kept
    # recomputing openfold3 itself never reuses its own rows
    ms.run_model_similarity(load_config(), models=["openfold3"], workers=1, results=tmp_path)
    assert called == [date(2025, 6, 30)]


def test_primary_cutoff_copies_stage7_and_computes_boltz2_extended_targets(tmp_path, monkeypatch):
    import rnadata.model_similarity as ms
    from rnadata.config import load_config
    _write_sets(tmp_path)
    ext = pd.read_csv(tmp_path / "targets_extended.tsv", sep="\t")
    ext.loc[ext["pdb_id"] == "7BBB", "extended_for"] = "af3,boltz2,chai1"    # a grey target
    ext.to_csv(tmp_path / "targets_extended.tsv", sep="\t", index=False)
    calls = {}

    def fake(cut, targets, cfg, workers, plan_only=False, models=None):
        q = targets[ms.new_to_model(targets, cut, models)]
        calls[cut] = sorted(ms._key(q))
        return pd.DataFrame({"target_id": ms._key(q).values, "max_tm": 0.5})

    monkeypatch.setattr(ms, "cutoff_similarity", fake)
    table = ms.run_model_similarity(load_config(), models=["boltz2"], workers=1, results=tmp_path)
    assert calls == {date(2023, 6, 1): ["7BBB_A"]}          # only the extended target is aligned
    b = table[table["model"] == "boltz2"].set_index("target_id")
    assert b.loc["9XYZ_A", "max_tm"] == 0.7 and b.loc["7BBB_A", "max_tm"] == 0.5   # stage 7 / new
    assert not b.loc["7AAA_A", "new_to_model"]
