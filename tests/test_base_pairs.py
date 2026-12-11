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
    # Every frozen target (config/mvp_targets.txt + config/extended_targets.txt) has a sequence.
    config = Path(__file__).parents[1] / "config"
    frozen = {line.split()[0] for f in ("mvp_targets.txt", "extended_targets.txt")
              for line in (config / f).read_text().splitlines() if line.strip() and not line.startswith("#")}
    s = bp.seqres()
    assert set(s) == frozen and len(s) == 184 and s["9DE6_A"].startswith("GG")


def test_resolved_skips_missing_bases():
    # 9DE8: residue 57 is absent, 1 and 4 have no base.
    assert set(range(1, 58)) - bp.resolved(bp.RESULTS / "natives" / "9DE8_A.pdb.gz") == {1, 4, 57}


def test_pairs_on_unresolved_residues_are_ignored(monkeypatch):
    nat, pred = {(2, 9, "cWW", True)}, {(2, 9, "cWW", True), (1, 10, "cWW", True)}
    monkeypatch.setattr(bp, "base_pairs", lambda path, seq: nat if "natives" in str(path) else pred)
    monkeypatch.setattr(bp, "resolved", lambda path: set(range(2, 10)))
    assert bp.target_row("af3", "9DE8_A", "")["inf_all"] == 1.0
