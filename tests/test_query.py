import pytest

from rnadata.query import build_entity_query, search_entity_ids
from rnadata.rcsb import session


def test_build_query_is_broad():
    q = build_entity_query()
    assert q["return_type"] == "polymer_entity"
    assert q["request_options"]["return_all_hits"] is True
    node = q["query"]
    assert node["type"] == "terminal"
    params = node["parameters"]
    assert params["attribute"] == "entity_poly.rcsb_entity_polymer_type"
    assert params["operator"] == "in"
    assert sorted(params["value"]) == ["NA-hybrid", "RNA"]


@pytest.mark.network
def test_search_live():
    ids = search_entity_ids(session())
    assert "1EHZ_1" in ids
    assert len(ids) > 10_000
