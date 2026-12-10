import importlib.util
from pathlib import Path

import numpy as np

_spec = importlib.util.spec_from_file_location(
    "icshape", Path(__file__).parents[1] / "evaluation" / "icshape.py")
icshape = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(icshape)

Q = "GGCUAGCUUAGCGAUCCGAUAGCUAGG"


def test_align_finds_the_embedded_copy():
    s = "AAAAAAAAAA" + Q + "CCCCCCCCCC"
    score, pairs = icshape.align(Q, s)
    assert score == 2 * len(Q)
    assert pairs == [(i, i + 10) for i in range(len(Q))]


def test_align_with_a_mismatch_keeps_the_mapping():
    q = Q[:10] + ("A" if Q[10] != "A" else "C") + Q[11:]
    _, pairs = icshape.align(q, "UUUUU" + Q + "UUUUU")
    assert pairs == [(i, i + 5) for i in range(len(Q))]


def test_locate_uses_the_reverse_strand_and_the_probed_copy():
    comp = str.maketrans("ACGU", "UGCA")
    genome = "A" * 30 + Q + "A" * 30 + Q.translate(comp)[::-1] + "A" * 30
    probed = np.full(len(genome), np.nan)
    fwd = ("g(+)", genome, probed)
    rev_react = np.zeros(len(genome))
    rev = ("g(-)", genome.translate(comp)[::-1], rev_react)
    name, s, pairs, react = icshape.locate(Q, [fwd, rev])
    assert name == "g(-)" and len(pairs) == len(Q)
    assert all(s[j] == Q[i] for i, j in pairs)


def test_auc():
    assert icshape.auc([1.0, 0.9], [0.0, 0.1]) == 1.0
    assert icshape.auc([0.0], [1.0]) == 0.0
    assert icshape.auc([0.5], [0.5]) == 0.5
    assert icshape.auc([], [0.1]) is None
