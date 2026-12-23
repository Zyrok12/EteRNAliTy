import numpy as np

from rnadata.clash import clashes


def test_close_atoms_of_distant_residues_clash_but_neighbours_do_not():
    atoms = {(1, "A"): np.zeros(3), (2, "A"): np.array([1.6, 0, 0]),      # bonded neighbours: ignored
             (5, "A"): np.array([0, 1.9, 0]),                              # 1.9 A from residue 1: clash
             (9, "A"): np.array([20.0, 0, 0])}
    r = clashes(atoms)
    assert r["n_clashes"] == 1 and r["n_atoms"] == 4 and r["clashes_per_1000"] == 250.0


def test_no_clash_at_normal_hydrogen_bond_distance():
    assert clashes({(1, "O"): np.zeros(3), (6, "N"): np.array([2.9, 0, 0])})["n_clashes"] == 0
