from pathlib import Path

import pytest

from rnadata.similarity import parse_m8_max_identity, parse_usalign_outfmt2

DATA = Path(__file__).parent / "data"


def test_parse_m8_max_identity():
    best = parse_m8_max_identity(DATA / "search.m8", {"q1": 76, "q2": 40, "q3": 30})
    assert best["q1"] == pytest.approx(70 / 76)
    assert best["q2"] == pytest.approx(10 / 40)
    assert "q3" not in best


def test_parse_usalign_outfmt2():
    rows = parse_usalign_outfmt2((DATA / "usalign_outfmt2.txt").read_text())
    assert rows == [("9XYZ_A", "1EHZ_A", 0.4123), ("9XYZ_A", "2BBB_C", 0.8123)]
