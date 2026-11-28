import pandas as pd

from rnadata.cli import add_deferred, filter_splits, flow_counts, parse_stages, read_table


def test_filter_splits():
    df = pd.DataFrame({"split": ["test", "grey", "reference", "test"]})
    assert list(filter_splits(df, ["test", "grey"])["split"]) == ["test", "grey", "test"]
    assert len(filter_splits(df, None)) == 4


def test_add_deferred_row():
    flow = [(0, "candidate_chains", 10), (4, "RES_GT_4", 8)]
    assert add_deferred(flow, 3)[-1] == (5, "DEFERRED_reference_extraction", 5)
    assert add_deferred(flow, 0) == flow


def test_read_table_keeps_ids_as_text(tmp_path):
    p = tmp_path / "t.tsv"
    pd.DataFrame([dict(pdb_id="1E10", label_asym_id="NA", entity_id="1", length=76,
                       resolution=None, is_rep=True)]).to_csv(p, sep="\t", index=False)
    df = read_table(p)
    assert df.loc[0, "pdb_id"] == "1E10" and df.loc[0, "label_asym_id"] == "NA"
    assert df.loc[0, "entity_id"] == "1"
    assert df.loc[0, "length"] == 76 and pd.isna(df.loc[0, "resolution"])
    assert df.loc[0, "is_rep"] == True  # noqa: E712


def test_parse_stages():
    assert parse_stages("1-5,8") == [1, 2, 3, 4, 5, 8]
    assert parse_stages("6") == [6]


def test_flow_counts_order():
    excl = pd.DataFrame({"stage": [4, 4, 5], "rule_code": ["RES_GT_4", "NA_HYBRID", "LOW_COVERAGE"]})
    flow = flow_counts(10, excl)
    assert flow[0] == (0, "candidate_chains", 10)
    assert flow[1] == (4, "NA_HYBRID", 9)
    assert flow[-1] == (5, "LOW_COVERAGE", 7)
