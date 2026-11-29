import json

import pandas as pd

from rnadata.config import load_config
from rnadata.export import af3_input, select_mvp, write_outputs


def test_write_outputs_copies_mvp_natives(tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    monkeypatch.setenv("RNA_CACHE", str(cache))
    (cache / "chains").mkdir(parents=True)
    (cache / "chains" / "T1_A.pdb.gz").write_bytes(b"native")
    meta = _meta().assign(structure_path="chains/T1_A.pdb.gz")
    excl = pd.DataFrame(columns=["pdb_id", "entity_id", "chain", "stage", "rule_code",
                                 "observed_value", "threshold"])
    res = tmp_path / "results"
    write_outputs(meta, excl, [(0, "candidates", 3)], _cfg(), results_dir=res)
    assert (res / "natives" / "T1_A.pdb.gz").read_bytes() == b"native"
    assert sorted(p.name for p in (res / "natives").iterdir()) == ["T1_A.pdb.gz"]


def test_af3_input_single_seq():
    d = af3_input({"pdb_id": "9XYZ", "label_asym_id": "A", "seqres_seq": "GGAPU"}, [1, 2, 3])
    rna = d["sequences"][0]["rna"]
    assert d["name"] == "9XYZ_A" and d["dialect"] == "alphafold3"
    assert d["modelSeeds"] == [1, 2, 3]
    assert rna == {"id": "A", "sequence": "GGANU", "unpairedMsa": ""}


def test_af3_input_msa_condition_omits_msa():
    d = af3_input({"pdb_id": "9XYZ", "label_asym_id": "A", "seqres_seq": "GGAU"}, [1], msa=True)
    assert "unpairedMsa" not in d["sequences"][0]["rna"]


def _cfg():
    cfg = load_config()
    cfg["mvp_targets"] = None          # synthetic tables: no frozen list
    return cfg


def _meta():
    base = dict(entity_id="1", label_asym_id="A", seqres_seq="GGGAAACCC", length=9,
                resolution=2.0, coverage=1.0, deposit_date="2024-01-01")
    return pd.DataFrame([
        {**base, "pdb_id": "T1", "split": "test", "context": "rna_monomer"},
        {**base, "pdb_id": "T2", "split": "test", "context": "protein_rna"},
        {**base, "pdb_id": "R1", "split": "reference", "context": "rna_monomer",
         "deposit_date": "2000-01-01"},
    ])


def test_select_mvp_without_clusters():
    assert list(select_mvp(_meta())["pdb_id"]) == ["T1"]


def test_select_mvp_dedupes_identical_sequences_before_clustering():
    m = _meta()
    dup = m.iloc[0].copy()
    dup["pdb_id"], dup["resolution"] = "T0", 1.5        # same sequence, better resolution
    m = pd.concat([m, dup.to_frame().T], ignore_index=True)
    assert list(select_mvp(m)["pdb_id"]) == ["T0"]


def test_write_outputs(tmp_path, monkeypatch):
    monkeypatch.setenv("RNA_CACHE", str(tmp_path / "cache"))
    flow = [(0, "candidates", 3), (4, "filters", 3)]
    excl = pd.DataFrame(columns=["pdb_id", "entity_id", "chain", "stage", "rule_code",
                                 "observed_value", "threshold"])
    res = tmp_path / "results"
    write_outputs(_meta(), excl, flow, _cfg(), results_dir=res)
    mvp = pd.read_csv(res / "targets_mvp.tsv", sep="\t")
    assert list(mvp["pdb_id"]) == ["T1"]
    assert list(pd.read_csv(res / "flow_counts.tsv", sep="\t").columns) == ["stage", "rule",
                                                                           "n_remaining"]
    assert (res / "targets_mvp.fasta").read_text().startswith(">T1_A")
    j = json.loads((tmp_path / "cache" / "af3_inputs" / "single_seq" / "T1_A.json").read_text())
    assert j["modelSeeds"] == [1, 2, 3]
    assert (tmp_path / "cache" / "af3_inputs" / "msa" / "T1_A.json").exists()
    assert (tmp_path / "cache" / "af3_inputs" / "single_seq" / "order.txt").read_text() == "T1_A.json\n"
    assert json.loads((res / "provenance.json").read_text())["primary_cutoff"] == "2023-06-01"
    # a re-export with fewer targets removes stale AF3 inputs
    write_outputs(_meta().iloc[1:], excl, flow, _cfg(), results_dir=res)
    assert not (tmp_path / "cache" / "af3_inputs" / "single_seq" / "T1_A.json").exists()


def test_af3_inputs_from_targets_table(tmp_path, monkeypatch):
    from rnadata.cli import main
    monkeypatch.setenv("RNA_CACHE", str(tmp_path / "cache"))
    tsv = tmp_path / "targets_mvp.tsv"
    _meta().iloc[:1].assign(length=9).to_csv(tsv, sep="\t", index=False)
    main(["af3-inputs", "--targets", str(tsv)])
    d = tmp_path / "cache" / "af3_inputs" / "single_seq"
    assert (d / "order.txt").read_text() == "T1_A.json\n"
    assert json.loads((d / "T1_A.json").read_text())["sequences"][0]["rna"]["unpairedMsa"] == ""


def test_select_mvp_frozen_list_wins_over_clusters():
    import pytest
    m = _meta().assign(is_rep=[False, True, True])          # T1 lost its cluster representative role
    assert list(select_mvp(m, ["T1_A"])["pdb_id"]) == ["T1"]
    with pytest.raises(ValueError, match="1 frozen"):
        select_mvp(m, ["T1_A", "ZZZZ_A"])


def test_frozen_list_file_has_118_targets():
    from rnadata.config import frozen_targets
    ids = frozen_targets(load_config())
    assert len(ids) == 118 and len(set(ids)) == 118


def test_write_outputs_keeps_natives_with_same_content(tmp_path, monkeypatch):
    import gzip, os
    cache = tmp_path / "cache"
    monkeypatch.setenv("RNA_CACHE", str(cache))
    (cache / "chains").mkdir(parents=True)
    (cache / "chains" / "T1_A.pdb.gz").write_bytes(gzip.compress(b"ATOM", mtime=2))
    nat = tmp_path / "results" / "natives"
    nat.mkdir(parents=True)
    (nat / "T1_A.pdb.gz").write_bytes(gzip.compress(b"ATOM", mtime=1))   # same structure, other timestamp
    (nat / "OLD_A.pdb.gz").write_bytes(b"x")                              # no longer a target
    excl = pd.DataFrame(columns=["pdb_id", "entity_id", "chain", "stage", "rule_code",
                                 "observed_value", "threshold"])
    meta = _meta().assign(structure_path="chains/T1_A.pdb.gz")
    write_outputs(meta, excl, [(0, "candidates", 3)], _cfg(), results_dir=tmp_path / "results")
    assert (nat / "T1_A.pdb.gz").read_bytes() == gzip.compress(b"ATOM", mtime=1)   # untouched
    assert sorted(os.listdir(nat)) == ["T1_A.pdb.gz"]
