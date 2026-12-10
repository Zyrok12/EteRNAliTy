import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "base_pairs", Path(__file__).parents[1] / "evaluation" / "base_pairs.py")
bp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bp)


def test_is_canonical_uses_the_seqres_letter():
    # The residue may be named GTP or CCC in the structure; only SEQRES decides.
    assert bp.is_canonical(1, 4, "cWW", "GAUC")
    assert bp.is_canonical(2, 3, "cWW", "GAUC")
    assert not bp.is_canonical(1, 2, "cWW", "GAUC")     # G-A
    assert not bp.is_canonical(1, 4, "tWW", "GAUC")     # right letters, other geometry
    assert not bp.is_canonical(1, 4, "cWW", "GAUX")     # unknown parent base


def test_seqres_covers_every_target():
    s = bp.seqres()
    assert len(s) == 168 and s["9DE6_A"].startswith("GG")
