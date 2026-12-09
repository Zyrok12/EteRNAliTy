"""Base-pair accuracy (INF) of each model's top-ranked prediction against the native.

    python evaluation/base_pairs.py <model> [<model> ...]   # needs: pip install rnapolis

INF (Parisien et al. 2009, used in RNA-Puzzles and CASP-RNA) = sqrt(PPV x sensitivity) over the
base pairs found in both structures. Pairs are annotated with RNApolis (Leontis-Westhof classes)
and matched by residue number (prediction and native share the SEQRES numbering) and class:
- inf_all: every base pair;
- inf_wc: canonical pairs only (cWW A-U, G-C, G-U);
- inf_nwc: the other (non-canonical) pairs.
INF is empty when neither structure has a pair of that kind, and 0 when only one has.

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


def base_pairs(path) -> set[tuple[int, int, str, bool]]:
    """(residue i, residue j, Leontis-Westhof class, canonical) for every base pair, i < j.
    gemmi writes the structure as PDB text first: RNApolis's own mmCIF reader fails on Windows."""
    from rnapolis.annotator import extract_base_interactions, read_3d_structure
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    s3d = read_3d_structure(io.StringIO(st.make_pdb_string()), nucleic_acid_only=True)
    out = set()
    for bp in extract_base_interactions(s3d).base_pairs:
        (i, a), (j, b) = sorted([(bp.nt1.number, bp.nt1.name), (bp.nt2.number, bp.nt2.name)])
        lw = bp.lw.value
        out.add((i, j, lw, lw == "cWW" and a[-1:] + b[-1:] in CANONICAL))
    return out


def inf(native: set, pred: set) -> float | None:
    if not native and not pred:
        return None
    tp = len(native & pred)
    if not tp:
        return 0.0
    return math.sqrt(tp / len(pred) * tp / len(native))


def target_row(model: str, tid: str) -> dict:
    nat = base_pairs(RESULTS / "natives" / f"{tid}.pdb.gz")
    pred = base_pairs(prediction_path(model, tid))
    wc = lambda s: {p for p in s if p[3]}            # noqa: E731
    nwc = lambda s: {p for p in s if not p[3]}       # noqa: E731
    return {"target_id": tid, "n_native_bp": len(nat), "n_pred_bp": len(pred),
            "n_shared_bp": len(nat & pred), "inf_all": inf(nat, pred),
            "inf_wc": inf(wc(nat), wc(pred)), "inf_nwc": inf(nwc(nat), nwc(pred))}


def run(model: str) -> None:
    name = NAMES.get(model, model)
    scores = read_scores(model)
    if scores is None:
        sys.exit(f"no results/{model}/scores.tsv: run python -m rnadata score {model} first")
    rows = [target_row(model, tid) for tid in scores.target_id]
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
