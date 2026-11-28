import json
from pathlib import Path

from rnadata.metadata import fetch_metadata, flatten_entry

DATA = Path(__file__).parent / "data"


def _entries():
    d = json.loads((DATA / "graphql_1EHZ_8T2P.json").read_text())
    return {e["rcsb_id"]: e for e in d["data"]["entries"]}


def test_flatten_1EHZ():
    rows = flatten_entry(_entries()["1EHZ"])
    assert len(rows) == 1
    r = rows[0]
    assert r["length"] == 76
    assert r["resolution"] == 1.93
    assert r["method"] == "X-ray"
    assert r["deposit_date"] == "2000-02-23"
    assert len(r["modified_list"].split(";")) == 11
    assert r["n_modified"] >= 11
    assert r["n_protein_entities"] == 0
    assert r["label_asym_id"] == "A" and r["n_chains_entity"] == 1
    assert set(r["seqres_seq"]) <= set("ACGU")


def test_flatten_8T2P():
    rows = flatten_entry(_entries()["8T2P"])
    assert len(rows) == 2
    assert all(r["resolution"] == 5.0 for r in rows)


def test_flatten_handles_nulls():
    e = json.loads(json.dumps(_entries()["1EHZ"]))
    e["rcsb_entry_info"]["resolution_combined"] = None
    e["nonpolymer_entities"] = None
    e["struct"] = None
    rows = flatten_entry(e)
    assert rows[0]["resolution"] is None and rows[0]["ligands"] == ""
    e["polymer_entities"] = None
    assert flatten_entry(e) == []


class _StubResp:
    def __init__(self, ids):
        self._ids = ids

    def raise_for_status(self):
        pass

    def json(self):
        return {"data": {"entries": [{"rcsb_id": i} for i in self._ids]}}


class _StubSession:
    def __init__(self):
        self.calls = 0

    def post(self, url, json, timeout):
        self.calls += 1
        return _StubResp(json["variables"]["ids"])


def test_fetch_metadata_resumes(tmp_path):
    out = tmp_path / "raw.jsonl"
    s = _StubSession()
    fetch_metadata(["1ABC", "2ABC"], out, s)
    assert s.calls == 1
    fetch_metadata(["1ABC", "2ABC"], out, s)
    assert s.calls == 1
    assert len(out.read_text().splitlines()) == 2
