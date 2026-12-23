import types

import pandas as pd

from rnadata import scoring
from rnadata.config import load_config
from rnadata.evaluation import model_summary, pairwise, runs_per_target, shared_targets


def _targets():
    return pd.DataFrame({"pdb_id": ["9XYZ", "8ABC", "7AAA"], "label_asym_id": "A",
                         "length": [150, 30, 60], "context": ["rna_monomer", "rna_homomer", "rna_monomer"],
                         "clu90": ["c1", "c2", None], "target_set": ["mvp", "mvp", "extended"],
                         "extended_for": ["", "", "protenix"],
                         "deposit_date": ["2025-08-01", "2024-01-01", "2022-01-01"],
                         "release_date": ["2025-09-01", "2024-02-01", "2022-03-01"]})


def _results(tmp_path):
    res = tmp_path / "results"
    for tid in ("9XYZ_A", "8ABC_A", "7AAA_A"):
        (res / "natives").mkdir(parents=True, exist_ok=True)
        (res / "natives" / f"{tid}.pdb.gz").write_bytes(b"x")
        (res / "protenix" / "models").mkdir(parents=True, exist_ok=True)
        (res / "protenix" / "models" / f"{tid}.cif.gz").write_bytes(b"x")
    pd.DataFrame({"target_id": ["9XYZ_A", "8ABC_A", "7AAA_A"], "model": "protenix",
                  "ranking_score": [0.8, 0.3, 0.5], "ptm": [0.7, 0.2, 0.4], "plddt": [80, 40, 60]}
                 ).to_csv(res / "protenix" / "predictions.tsv", sep="\t", index=False)
    pd.DataFrame({"target_id": ["9XYZ_A", "8ABC_A", "7AAA_A"], "model": "protenix",
                  "cutoff": "2025-06-30", "new_to_model": [True, False, True], "max_seqid": 0.0,
                  "max_tm": [0.8, 0.5, 0.3], "max_tm_ref": ["1ABC_A", "2ABC_A", "3ABC_A"]}
                 ).to_csv(res / "similarity_by_model.tsv", sep="\t", index=False)
    return res


def test_scores_carry_confidence_similarity_and_reuse_tm(tmp_path, monkeypatch):
    res = _results(tmp_path)
    calls = []
    tm = {"9XYZ_A": 0.85, "8ABC_A": 0.40, "7AAA_A": 0.20}

    def fake_usalign(cfg, tool, args):
        tid = args[0].name.split(".")[0]
        calls.append(tid)
        return types.SimpleNamespace(stdout=f"#header\npred\tnative\t0.1\t{tm[tid]}\t2.5\n")

    monkeypatch.setattr(scoring, "run_tool", fake_usalign)
    df = scoring.score_model("protenix", _targets(), load_config(), results=res).set_index("target_id")
    assert list(df.columns) == scoring.COLUMNS[1:]
    assert df.loc["9XYZ_A", "similarity_group"] == "seen" and bool(df.loc["9XYZ_A", "beats_nearest"])
    assert df.loc["8ABC_A", "similarity_group"] == "related" and not bool(df.loc["8ABC_A", "new_to_model"])
    assert df.loc["7AAA_A", "similarity_group"] == "novel" and df.loc["7AAA_A", "target_set"] == "extended"
    assert df.loc["9XYZ_A", "ptm"] == 0.7 and df.loc["9XYZ_A", "cutoff"] == "2025-06-30"
    assert len(calls) == 3
    scoring.score_model("protenix", _targets(), load_config(), results=res)
    assert len(calls) == 3                                   # TM reused, US-align not run again
    scoring.score_model("protenix", _targets(), load_config(), results=res, rescore=True)
    assert len(calls) == 6


def _scores(model, tms, judged=None):
    n = len(tms)
    return pd.DataFrame({"target_id": [f"T{i}" for i in range(n)], "model": model,
                         "new_to_model": judged if judged is not None else [True] * n,
                         "clu90": [f"c{i // 2}" for i in range(n)], "tm": tms,
                         "right_fold": [t >= 0.45 for t in tms],
                         "beats_nearest": [t > 0.5 for t in tms], "ptm": tms, "cutoff": "2021-09-30",
                         "max_tm": [0.3, 0.5, 0.6, 0.8, 0.9, 0.95][:n],
                         "similarity_group": ["novel", "related", "related", "seen", "seen", "seen"][:n]})


def test_runs_per_target_sums_seeds_and_keeps_worst_status(tmp_path):
    res = tmp_path / "results"
    (res / "chai1").mkdir(parents=True)
    pd.DataFrame({"target_id": ["T0", "T0", "T0", "T1"], "model": "chai1",
                  "unit": ["seed_1", "seed_2", "seed_3", "seed_1"], "status": ["ok", "ok", "oom", "ok"],
                  "exit_code": [0, 0, 1, 0], "attempt": [1, 2, 1, 1], "wall_s": [10.0, 20.0, 30.0, 5.0],
                  "first_in_job": [True, False, False, False], "peak_gpu_mem_mib": [100, 300, 200, 50],
                  "gpu_model": "V100", "job": "job_1", "stderr_tail": ""}
                 ).to_csv(res / "chai1" / "chai1_runs.tsv", sep="\t", index=False)
    r = runs_per_target("chai1", res).set_index("target_id")
    assert r.loc["T0", "wall_s"] == 60.0 and r.loc["T0", "peak_mib"] == 300
    assert r.loc["T0", "status"] == "oom" and r.loc["T0", "retried"] and r.loc["T0", "n_units"] == 3
    assert r.loc["T1", "status"] == "ok" and not r.loc["T1", "retried"]
    s = model_summary("chai1", _scores("chai1", [0.2, 0.5, 0.6, 0.7, 0.8, 0.9]), r.reset_index())
    assert s["failed"] == 1 and s["oom"] == 1 and s["retried"] == 1 and s["peak_gpu_mib"] == 300
    assert s["peak_gpu_mib_after_warmup"] == 50                # T0 was the first unit of its job
    assert s["judged"] == 6 and s["right_fold"] == 5 and s["seen_n"] == 3 and s["novel_right_fold"] == 0


def test_pairwise_and_shared_use_only_targets_judged_for_both():
    a = _scores("af3", [0.2, 0.5, 0.6, 0.7, 0.8, 0.9])
    b = _scores("protenix", [0.3, 0.4, 0.7, 0.8, 0.9, 0.95], judged=[False, True, True, True, True, True])
    p = pairwise({"af3": a, "protenix": b}).iloc[0]
    assert p["shared"] == 5 and p["a_better"] == 1 and p["b_better"] == 4
    assert 0 < p["wilcoxon_p"] <= 1
    assert p["median_diff"] < 0 and p["mean_diff_lo"] <= p["mean_diff"] <= p["mean_diff_hi"]
    sh = shared_targets({"af3": a, "protenix": b})
    assert list(sh["target_id"]) == ["T1", "T2", "T3", "T4", "T5"] and list(sh.columns) == ["target_id", "af3", "protenix"]
