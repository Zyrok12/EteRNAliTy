import gzip
from pathlib import Path

import gemmi
import pandas as pd

from rnadata.config import load_config
from rnadata.extract import extract_chain, run_extract

DATA = Path(__file__).parent / "data"
CIF = gzip.decompress((DATA / "1EHZ.cif.gz").read_bytes()).decode()


def test_extract_1EHZ():
    st, stats = extract_chain(CIF, "A", 76)
    assert stats["n_observed"] == 76
    assert stats["coverage"] == 1.0
    assert len(stats["observed_seq"]) == 76
    assert len(st) == 1 and len(st[0]) == 1 and st[0][0].name == "A"
    chain = st[0][0]
    assert [r.seqid.num for r in chain] == list(range(1, 77))
    names = {r.name for r in chain}
    assert "HOH" not in names and "MG" not in names
    assert all(r.het_flag == "A" for r in chain)
    assert not any(a.is_hydrogen() for r in chain for a in r)


def test_extract_missing_chain():
    st, stats = extract_chain(CIF, "Z", 76)
    assert st is None
    assert stats["n_observed"] == 0 and stats["coverage"] == 0.0


def test_extract_single_model():
    doc = gemmi.cif.read_string(CIF)
    s = gemmi.make_structure_from_block(doc.sole_block())
    s.add_model(s[0])          # gemmi copies the model
    s[1].num = 2
    s.setup_entities()
    two = s.make_mmcif_document().as_string()
    st, stats = extract_chain(two, "A", 76)
    assert stats["n_models_in_file"] == 2
    assert len(st) == 1


def test_extract_resumes(tmp_path, monkeypatch):
    monkeypatch.setenv("RNA_CACHE", str(tmp_path))
    calls = []

    def fake_fetch(pdb_id, sess):
        calls.append(pdb_id)
        return CIF

    df = pd.DataFrame([dict(pdb_id="1EHZ", entity_id="1", label_asym_id="A", length=76,
                            split="reference")])
    cfg = load_config()
    kept, excl = run_extract(df, cfg, workers=1, fetch=fake_fetch)
    assert len(kept) == 1 and len(excl) == 0 and calls == ["1EHZ"]
    assert (tmp_path / kept.iloc[0]["structure_path"]).exists()
    kept2, _ = run_extract(df, cfg, workers=1, fetch=fake_fetch)
    assert calls == ["1EHZ"]
    assert len(kept2) == 1 and kept2.iloc[0]["n_observed"] == 76


def test_load_done_ignores_partial_line(tmp_path):
    from rnadata.extract import DONE_COLS, _load_done
    p = tmp_path / "done.tsv"
    good = ["1EHZ", "A", "kept", "", "", "76", "1.0", "GC", "1", "chains/1EHZ_A.pdb.gz"]
    p.write_text("\t".join(DONE_COLS) + "\n" + "\t".join(good) + "\n" + "2ABC\tB\tke")
    done = _load_done(p)
    assert list(done) == [("1EHZ", "A")]


def test_extract_low_coverage_and_failures(tmp_path, monkeypatch):
    monkeypatch.setenv("RNA_CACHE", str(tmp_path))

    def fake_fetch(pdb_id, sess):
        if pdb_id == "FAIL":
            raise OSError("boom")
        return CIF

    df = pd.DataFrame([
        dict(pdb_id="1EHZ", entity_id="1", label_asym_id="A", length=200, split="test"),
        dict(pdb_id="FAIL", entity_id="1", label_asym_id="A", length=76, split="test"),
    ])
    kept, excl = run_extract(df, load_config(), workers=1, fetch=fake_fetch)
    assert len(kept) == 0
    codes = dict(zip(excl["pdb_id"], excl["rule_code"]))
    assert codes == {"1EHZ": "LOW_COVERAGE", "FAIL": "DOWNLOAD_FAILED"}


def test_write_chain_uses_unix_line_endings(tmp_path):
    import gzip
    from rnadata.extract import extract_chain, write_chain
    cif = gzip.decompress((DATA / "1EHZ.cif.gz").read_bytes()).decode()
    st, _ = extract_chain(cif, "A", 76)
    write_chain(st, tmp_path / "x.pdb.gz")
    assert b"\r" not in gzip.decompress((tmp_path / "x.pdb.gz").read_bytes())
