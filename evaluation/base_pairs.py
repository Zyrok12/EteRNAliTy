"""Base-pair accuracy (INF) of each model's top-ranked prediction against the native.

    python evaluation/base_pairs.py <model> [<model> ...]   # needs: pip install rnapolis

INF (Parisien et al. 2009, used in RNA-Puzzles and CASP-RNA) = sqrt(PPV x sensitivity) over the
base pairs found in both structures. Pairs are annotated with RNApolis (Leontis-Westhof classes)
and matched by residue number (prediction and native share the SEQRES numbering) and class:
- inf_all: every base pair;
- inf_wc: canonical pairs only (cWW A-U, G-C, G-U), with the letters taken from SEQRES, so a
  modified or 5'-phosphorylated residue (GTP, GDP, CCC, 5MC, ...) counts as its parent base;
- inf_nwc: the other (non-canonical) pairs.
Predicted pairs are ignored when the native does not resolve both bases: nothing says whether they
exist. INF is empty when neither structure has a pair of that kind, and 0 when only one has.
Pseudoknots: a structure has one when two canonical helices cross (pseudoknot_pairs); pk_native /
pk_pred say so for the native and the prediction, n_pk_native_bp counts the native pairs involved
and pk_recall is the share of them the prediction also forms.

Writes results/<model>/base_pairs.tsv and prints INF by similarity group (scores.tsv).
"""
from __future__ import annotations

import argparse
import io
import logging
import math
import sys

import gemmi
import pandas as pd

from rnadata.evaluation import NAMES, judged, read_scores
from rnadata.scoring import GOOD_FOLD, RESULTS, prediction_path

CANONICAL = {"AU", "UA", "GC", "CG", "GU", "UG"}


def seqres() -> dict[str, str]:
    """SEQRES sequence (one letter per residue, parent base for modified ones) of every target."""
    t = pd.concat([pd.read_csv(RESULTS / f"targets_{s}.tsv", sep="\t") for s in ("mvp", "extended")])
    return dict(zip(t.pdb_id + "_" + t.label_asym_id, t.seqres_seq))


def is_canonical(i: int, j: int, lw: str, seq: str) -> bool:
    """cWW A-U, G-C or G-U between residues i and j (1-based) of the SEQRES sequence."""
    return lw == "cWW" and seq[i - 1] + seq[j - 1] in CANONICAL


def resolved(path) -> set[int]:
    """Residue numbers whose base is modelled (a disordered residue may be absent or lack its base).
    These four ring carbons exist in every base of the targets, deaza and pseudouridine included,
    except one synthetic base that RNApolis cannot pair either (A1J in 9RB4)."""
    return {r.seqid.num for r in gemmi.read_structure(str(path))[0][0]
            if {"C2", "C4", "C5", "C6"} <= {a.name for a in r}}


def base_pairs(path, seq: str) -> set[tuple[int, int, str, bool]]:
    """(residue i, residue j, Leontis-Westhof class, canonical) for every base pair, i < j.
    seq is the target's SEQRES sequence, whose numbering natives and predictions share.
    gemmi writes the structure as PDB text first: RNApolis's own mmCIF reader fails on Windows."""
    from rnapolis.annotator import extract_base_interactions, read_3d_structure
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    s3d = read_3d_structure(io.StringIO(st.make_pdb_string()), nucleic_acid_only=True)
    out = set()
    for bp in extract_base_interactions(s3d).base_pairs:
        i, j = sorted([bp.nt1.number, bp.nt2.number])
        out.add((i, j, bp.lw.value, is_canonical(i, j, bp.lw.value, seq)))
    return out


def inf(native: set, pred: set) -> float | None:
    if not native and not pred:
        return None
    tp = len(native & pred)
    if not tp:
        return 0.0
    return math.sqrt(tp / len(pred) * tp / len(native))


def pseudoknot_pairs(pairs: set) -> set[tuple[int, int]]:
    """Canonical base pairs (i, j) that cross another canonical pair (i < k < j < l): the pseudoknot.
    A pair with no stacked neighbour ((i+1, j-1) or (i-1, j+1)) is not a helix and is ignored, so
    one stray pair cannot make a structure a pseudoknot."""
    wc = {(p[0], p[1]) for p in pairs if p[3]}
    helix = sorted(p for p in wc if (p[0] + 1, p[1] - 1) in wc or (p[0] - 1, p[1] + 1) in wc)
    out = set()
    for a, (i, j) in enumerate(helix):
        for k, l in helix[a + 1:]:
            if k >= j:
                break
            if i < k < j < l:
                out |= {(i, j), (k, l)}
    return out


def target_row(model: str, tid: str, seq: str) -> dict:
    native = RESULTS / "natives" / f"{tid}.pdb.gz"
    nat, ok = base_pairs(native, seq), resolved(native)
    pred = {p for p in base_pairs(prediction_path(model, tid), seq) if p[0] in ok and p[1] in ok}
    wc = lambda s: {p for p in s if p[3]}            # noqa: E731
    nwc = lambda s: {p for p in s if not p[3]}       # noqa: E731
    pk_nat, pk_pred = pseudoknot_pairs(nat), pseudoknot_pairs(pred)
    wc_pred = {(p[0], p[1]) for p in wc(pred)}
    return {"target_id": tid, "n_native_bp": len(nat), "n_pred_bp": len(pred),
            "n_shared_bp": len(nat & pred), "inf_all": inf(nat, pred),
            "inf_wc": inf(wc(nat), wc(pred)), "inf_nwc": inf(nwc(nat), nwc(pred)),
            "pk_native": bool(pk_nat), "pk_pred": bool(pk_pred), "n_pk_native_bp": len(pk_nat),
            "pk_recall": len(pk_nat & wc_pred) / len(pk_nat) if pk_nat else None}


def run(model: str) -> None:
    name = NAMES.get(model, model)
    scores = read_scores(model)
    if scores is None:
        sys.exit(f"no results/{model}/scores.tsv: run python -m rnadata score {model} first")
    seqs = seqres()
    rows = [target_row(model, tid, seqs[tid]) for tid in scores.target_id]
    bp = pd.DataFrame(rows).round(3)
    bp.to_csv(RESULTS / model / "base_pairs.tsv", sep="\t", index=False, lineterminator="\n")
    d = judged(scores).merge(bp, on="target_id")
    d = d[d.max_tm.notna()]
    print(f"\n{name}: base pairs for {len(d)} judged targets -> results/{model}/base_pairs.tsv")
    agg = dict(n=("tm", "size"), inf_all=("inf_all", "median"), inf_wc=("inf_wc", "median"),
               inf_nwc=("inf_nwc", "median"))
    print(d.groupby("similarity_group").agg(**agg).round(2).to_string())
    print("all:", d.agg({"inf_all": "median", "inf_wc": "median", "inf_nwc": "median"}).round(2).to_dict())
    right = d.tm >= GOOD_FOLD
    print("right fold (TM >= 0.45):", d[right].agg({"inf_wc": "median", "inf_nwc": "median"}).round(2).to_dict(),
          "| wrong fold:", d[~right].agg({"inf_wc": "median", "inf_nwc": "median"}).round(2).to_dict())
    print(f"wrong fold but inf_wc >= 0.7: {int((~right & (d.inf_wc >= 0.7)).sum())} of {int((~right).sum())}")
    from scipy.stats import spearmanr
    print(f"rho(inf_wc, TM) {spearmanr(d.inf_wc, d.tm, nan_policy='omit').statistic:.2f}")


def main() -> None:
    logging.getLogger("rnapolis").setLevel(logging.ERROR)
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("models", nargs="+", help="af3, boltz2, chai1, protenix, openfold3")
    for m in ap.parse_args().models:
        run(m)


if __name__ == "__main__":
    main()
