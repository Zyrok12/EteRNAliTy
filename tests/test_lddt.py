import numpy as np

from rnadata.lddt import lddt, read_atoms
from rnadata.scoring import RESULTS


def _helix(n=12, seed=0):
    """A toy chain: two atoms per residue along a noisy spiral, 1.5 A apart within a residue."""
    rng = np.random.default_rng(seed)
    out = {}
    for r in range(1, n + 1):
        c = np.array([8 * np.cos(r * 0.6), 8 * np.sin(r * 0.6), 2.8 * r]) + rng.normal(0, 0.2, 3)
        out[(r, "C3'")] = c
        out[(r, "P")] = c + np.array([1.5, 0, 0])
    return out


def test_identical_and_rigidly_moved_structures_score_one():
    nat = _helix()
    rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])
    moved = {k: rot @ v + np.array([30.0, -5, 7]) for k, v in nat.items()}
    assert lddt(nat, nat)["lddt"] == 1.0
    assert lddt(nat, moved)["lddt"] == 1.0                 # no superposition needed


def test_noise_lowers_the_score_and_a_larger_error_lowers_it_more():
    nat = _helix()
    rng = np.random.default_rng(1)
    small = {k: v + rng.normal(0, 0.3, 3) for k, v in nat.items()}
    big = {k: v + rng.normal(0, 2.5, 3) for k, v in nat.items()}
    s, b = lddt(nat, small)["lddt"], lddt(nat, big)["lddt"]
    assert 0 < b < s < 1


def test_missing_atoms_count_as_not_preserved_and_lower_the_coverage():
    nat = _helix()
    pred = {k: v for k, v in nat.items() if k[0] != 5}     # residue 5 absent from the prediction
    r = lddt(nat, pred)
    assert r["lddt"] < 1 and abs(r["atom_coverage"] - 22 / 24) < 1e-9


def test_pairs_inside_one_residue_are_not_scored():
    nat = {(1, "C3'"): np.zeros(3), (1, "P"): np.array([1.5, 0, 0])}
    assert lddt(nat, nat)["lddt"] is None


def test_native_against_itself_on_a_real_target():
    nat = read_atoms(RESULTS / "natives" / "9DE8_A.pdb.gz")
    assert len(nat) > 500 and lddt(nat, nat)["lddt"] == 1.0
