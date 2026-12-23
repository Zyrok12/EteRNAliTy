"""lDDT of each model's top-ranked prediction against the experimental native.

    python evaluation/lddt.py <model> [<model> ...]       # laptop is fine: numpy + gemmi only

lDDT (local distance difference test) compares every inter-residue atom distance of the native
within 15 A with the same distance in the prediction. It needs no superposition, so it also
credits correct local geometry when the global fold is wrong (src/rnadata/lddt.py has the exact
definition; RNAdvisor is not used). Two versions:
- lddt_all: all heavy atoms (the version RNAdvisor reports);
- lddt_c3: C3' atoms only, the same backbone trace US-align scores.
Writes results/<model>/lddt.tsv and prints lDDT by similarity group (scores.tsv).
"""
from __future__ import annotations

import argparse
import sys

import pandas as pd

from rnadata.evaluation import NAMES, judged, read_scores
from rnadata.lddt import lddt_files
from rnadata.scoring import GOOD_FOLD, RESULTS, prediction_path


def run(model: str) -> None:
    name = NAMES.get(model, model)
    scores = read_scores(model)
    if scores is None:
        sys.exit(f"no results/{model}/scores.tsv: run python -m rnadata score {model} first")
    rows = [{"target_id": tid, **lddt_files(RESULTS / "natives" / f"{tid}.pdb.gz",
                                            prediction_path(model, tid))} for tid in scores.target_id]
    out = pd.DataFrame(rows).round(4)
    out.to_csv(RESULTS / model / "lddt.tsv", sep="\t", index=False, lineterminator="\n")
    d = judged(scores).merge(out, on="target_id")
    low = out[out.atom_coverage < 0.9]
    print(f"\n{name}: lDDT for {len(d)} judged targets -> results/{model}/lddt.tsv")
    if len(low):
        print(f"  {len(low)} targets where the prediction lacks over 10% of the native atoms "
              f"(modified residues, extra atoms): {low.target_id.tolist()}")
    print(d.groupby("similarity_group").agg(n=("tm", "size"), tm=("tm", "median"),
                                            lddt_all=("lddt_all", "median"),
                                            lddt_c3=("lddt_c3", "median")).round(2).to_string())
    print("all:", d.agg({"lddt_all": "median", "lddt_c3": "median"}).round(2).to_dict())
    from scipy.stats import spearmanr
    print(f"rho(lddt_all, TM) {spearmanr(d.lddt_all, d.tm, nan_policy='omit').statistic:.2f} | "
          f"wrong fold (TM <= 0.45): median lddt_all "
          f"{d.loc[d.tm <= GOOD_FOLD, 'lddt_all'].median():.2f}, right fold {d.loc[d.tm > GOOD_FOLD, 'lddt_all'].median():.2f}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("models", nargs="+", help="af3, boltz2, chai1, protenix, openfold3")
    for m in ap.parse_args().models:
        run(m)


if __name__ == "__main__":
    main()
