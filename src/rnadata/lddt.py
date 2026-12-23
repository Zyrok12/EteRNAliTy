"""lDDT of a predicted RNA chain against its experimental native (Mariani et al. 2013).

Our own numpy implementation of the standard definition (the one OpenStructure and RNAdvisor use),
because RNAdvisor is not installed in this project:
- reference pairs: every pair of heavy atoms of the native that lie in different residues and
  closer than `radius` (15 A) in the native;
- a pair is preserved at threshold t when its distance in the prediction differs from the native
  distance by less than t; lDDT is the share of preserved pairs, averaged over t = 0.5, 1, 2, 4 A;
- an atom that the prediction lacks makes all its pairs not preserved.
The score needs no superposition. The prediction and the native share the SEQRES residue numbering,
so atoms are matched by (residue number, atom name).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

THRESHOLDS = (0.5, 1.0, 2.0, 4.0)
RADIUS = 15.0


def read_atoms(path, c3_only: bool = False) -> dict[tuple[int, str], np.ndarray]:
    """{(residue number, atom name): xyz} of the first chain of the first model, heavy atoms only.
    With c3_only just the C3' atoms (one per residue)."""
    import gemmi
    st = gemmi.read_structure(str(path))
    out = {}
    for res in st[0][0]:
        for a in res:
            if a.element.name in ("H", "D") or (c3_only and a.name != "C3'"):
                continue
            out.setdefault((res.seqid.num, a.name), np.array(a.pos.tolist()))   # first altloc wins
    return out


def lddt(native: dict, pred: dict, radius: float = RADIUS, thresholds=THRESHOLDS) -> dict:
    """lDDT of `pred` against `native` (both {(residue, atom): xyz}).
    Returns lddt (None when the native has no pair), n_pairs and atom_coverage (the share of native
    atoms that the prediction has: a low value means the numbering does not match)."""
    from scipy.spatial import cKDTree
    keys = list(native)
    x = np.array([native[k] for k in keys])
    res = np.array([k[0] for k in keys])
    p = np.array([pred.get(k, (np.nan,) * 3) for k in keys], dtype=float)
    coverage = float(np.isfinite(p[:, 0]).mean()) if len(keys) else 0.0
    pairs = cKDTree(x).query_pairs(radius, output_type="ndarray")
    if len(pairs):
        pairs = pairs[res[pairs[:, 0]] != res[pairs[:, 1]]]
    if not len(pairs):
        return {"lddt": None, "n_pairs": 0, "atom_coverage": coverage}
    i, j = pairs[:, 0], pairs[:, 1]
    dev = np.abs(np.linalg.norm(p[i] - p[j], axis=1) - np.linalg.norm(x[i] - x[j], axis=1))
    dev = np.where(np.isnan(dev), np.inf, dev)          # missing atom: never preserved
    score = float(np.mean([(dev < t).mean() for t in thresholds]))
    return {"lddt": score, "n_pairs": int(len(pairs)), "atom_coverage": coverage}


def lddt_files(native_path: Path, pred_path: Path) -> dict:
    """All-atom lDDT and C3'-only lDDT of one prediction (files may be .pdb.gz or .cif.gz)."""
    nat, pred = read_atoms(native_path), read_atoms(pred_path)
    a = lddt(nat, pred)
    c = lddt({k: v for k, v in nat.items() if k[1] == "C3'"}, {k: v for k, v in pred.items() if k[1] == "C3'"})
    return {"lddt_all": a["lddt"], "lddt_c3": c["lddt"], "n_pairs": a["n_pairs"],
            "atom_coverage": a["atom_coverage"]}
