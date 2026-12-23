"""Steric clashes in a predicted RNA chain: a heavy-atom proxy, not MolProbity's clashscore.

MolProbity and RNAdvisor count overlaps of van der Waals spheres including hydrogens. We do not
add hydrogens, so we count heavy-atom pairs that no covalent bond or normal contact can explain:
two atoms of residues at least 2 apart in the numbering that are closer than 2.2 A (hydrogen-bonded
heavy atoms sit at 2.6 A or more). The same rule is applied to the native and to every model, so
the numbers compare with each other, not with published clashscores.
"""
from __future__ import annotations

import numpy as np

CUTOFF = 2.2
MIN_SEPARATION = 2


def clashes(atoms: dict, cutoff: float = CUTOFF) -> dict:
    """atoms: {(residue number, atom name): xyz} (rnadata.lddt.read_atoms). Returns the number of
    clashing atom pairs, the atom count and clashes per 1000 atoms."""
    from scipy.spatial import cKDTree
    keys = list(atoms)
    if len(keys) < 2:
        return {"n_clashes": 0, "n_atoms": len(keys), "clashes_per_1000": 0.0}
    x = np.array([atoms[k] for k in keys])
    res = np.array([k[0] for k in keys])
    pairs = cKDTree(x).query_pairs(cutoff, output_type="ndarray")
    n = int((np.abs(res[pairs[:, 0]] - res[pairs[:, 1]]) >= MIN_SEPARATION).sum()) if len(pairs) else 0
    return {"n_clashes": n, "n_atoms": len(keys), "clashes_per_1000": 1000 * n / len(keys)}
