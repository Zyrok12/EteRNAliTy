"""Steric clashes of each model's top-ranked prediction, next to the native's own.

    python evaluation/clash.py <model> [<model> ...]       # laptop is fine

Heavy-atom proxy (src/rnadata/clash.py): atom pairs of residues at least 2 apart closer than 2.2 A.
It is not MolProbity's clashscore (no hydrogens), so only compare the numbers with each other.
Writes results/<model>/clash.tsv (native and prediction per target), prints the judged targets and
writes results/comparison/clash.tsv (one row per model, on its own targets and on the targets new to
every model).
"""
from __future__ import annotations

import argparse
import sys

import pandas as pd

from rnadata.clash import clashes
from rnadata.evaluation import ALL_MODELS, NAMES, judged, read_scores, shared_targets
from rnadata.lddt import read_atoms
from rnadata.scoring import RESULTS, prediction_path


def run(model: str) -> None:
    scores = read_scores(model)
    if scores is None:
        sys.exit(f"no results/{model}/scores.tsv")
    rows = []
    for tid in scores.target_id:
        n = clashes(read_atoms(RESULTS / "natives" / f"{tid}.pdb.gz"))
        p = clashes(read_atoms(prediction_path(model, tid)))
        rows.append({"target_id": tid, "native_clashes": n["n_clashes"], "native_per_1000": n["clashes_per_1000"],
                     "pred_clashes": p["n_clashes"], "pred_per_1000": p["clashes_per_1000"]})
    out = pd.DataFrame(rows).round(3)
    out.to_csv(RESULTS / model / "clash.tsv", sep="\t", index=False, lineterminator="\n")
    d = judged(scores).merge(out, on="target_id")
    print(f"{NAMES[model]}: {len(d)} judged targets | with a clash: native {(d.native_clashes > 0).sum()}, "
          f"prediction {(d.pred_clashes > 0).sum()} | median per 1000 atoms: native "
          f"{d.native_per_1000.median():.2f}, prediction {d.pred_per_1000.median():.2f} | "
          f"mean clashes per prediction {d.pred_clashes.mean():.2f} | max {d.pred_clashes.max()}")


def summary() -> None:
    """results/comparison/clash.tsv from every results/<model>/clash.tsv."""
    scores = {m: s for m in ALL_MODELS if (s := read_scores(m)) is not None
              and (RESULTS / m / "clash.tsv").exists()}
    shared = set(shared_targets(scores).target_id)
    rows = []
    for m, s in scores.items():
        d = judged(s).merge(pd.read_csv(RESULTS / m / "clash.tsv", sep="\t"), on="target_id")
        for label, x in (("own judged targets", d), ("targets new to every model", d[d.target_id.isin(shared)])):
            right = x.tm > 0.45
            rows.append({"model": m, "targets": label, "n": len(x),
                         "native_with_clash": int((x.native_clashes > 0).sum()),
                         "pred_with_clash": int((x.pred_clashes > 0).sum()),
                         "median_native_per_1000": x.native_per_1000.median(),
                         "median_pred_per_1000": x.pred_per_1000.median(),
                         "median_pred_per_1000_right_fold": x.pred_per_1000[right].median(),
                         "median_pred_per_1000_wrong_fold": x.pred_per_1000[~right].median(),
                         "mean_pred_clashes": x.pred_clashes.mean()})
    out = RESULTS / "comparison"
    pd.DataFrame(rows).round(3).to_csv(out / "clash.tsv", sep="\t", index=False, lineterminator="\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("models", nargs="+")
    for m in ap.parse_args().models:
        run(m)
    summary()


if __name__ == "__main__":
    main()
