"""Case studies: the native next to every model's prediction for five instructive targets.

    python evaluation/case_studies.py            # needs the scores, lddt.tsv and base_pairs.tsv of every model

The targets are picked by rule, not by eye (printed, with the numbers):
  1 easy      the target new to all five models whose worst model does best
  2 hard      the target new to all five models (length >= 100) whose best model does worst
  3 split     the target new to all five models where the models disagree most (best - worst TM)
  4 novel     the target with no earlier structure of the same fold (max_tm <= 0.45) that its best
              model predicts best: the case the hypothesis is about
  5 pseudoknot the target new to all five models with a native pseudoknot and the highest mean TM
A target already chosen is skipped. Each panel draws the C3' backbone trace (native grey, prediction
blue) after a least-squares superposition (Kabsch) on the C3' atoms; US-align's superposition,
which gives the TM-score, can differ, so the picture is for orientation. Writes
results/comparison/case_studies.png and case_studies.tsv.
"""
from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from rnadata.evaluation import ALL_MODELS, NAMES, judged, read_scores  # noqa: E402
from rnadata.lddt import read_atoms  # noqa: E402
from rnadata.scoring import GOOD_FOLD, RESULTS, prediction_path  # noqa: E402

INK, INK2 = "#0b0b0b", "#52514e"
GREY, BLUE = "#9a998f", "#2a78d6"


def kabsch(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    """p rotated and moved onto q (rows are matched points)."""
    pc, qc = p - p.mean(0), q - q.mean(0)
    u, _, vt = np.linalg.svd(pc.T @ qc)
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1, 1, d]) @ vt
    return pc @ rot + q.mean(0)


def trace(model: str, tid: str):
    """(native, prediction) C3' coordinates over the residues both have, prediction superposed."""
    nat = read_atoms(RESULTS / "natives" / f"{tid}.pdb.gz", c3_only=True)
    pred = read_atoms(prediction_path(model, tid), c3_only=True)
    keys = sorted(k for k in nat if k in pred)
    n, p = np.array([nat[k] for k in keys]), np.array([pred[k] for k in keys])
    return n, kabsch(p, n)


def pick() -> pd.DataFrame:
    sc = {m: read_scores(m) for m in ALL_MODELS}
    j = {m: judged(s).set_index("target_id") for m, s in sc.items()}
    shared = sorted(set.intersection(*(set(v.index) for v in j.values())))
    tm = pd.DataFrame({m: j[m].loc[shared, "tm"] for m in ALL_MODELS})
    length = j["af3"].loc[shared, "length"]
    pk = pd.concat([pd.read_csv(RESULTS / m / "base_pairs.tsv", sep="\t").set_index("target_id")["pk_native"]
                    for m in ("af3",)]).reindex(shared)
    chosen, rows = set(), []

    def take(kind, order, why):
        for tid in order:
            if tid not in chosen:
                chosen.add(tid)
                rows.append({"kind": kind, "target_id": tid, "why": why})
                return

    take("easy", tm.min(axis=1).sort_values(ascending=False).index, "all five models right, worst model highest")
    take("hard", tm.max(axis=1)[length >= 100].sort_values().index, "no model right, best model lowest (>= 100 nt)")
    take("split", (tm.max(axis=1) - tm.min(axis=1)).sort_values(ascending=False).index,
         "largest gap between best and worst model")
    nov = [(m, t) for m in ("af3", "boltz2", "chai1", "protenix", "openfold3")
           for t in j[m].index[j[m].max_tm <= GOOD_FOLD]]
    best = max(nov, key=lambda mt: j[mt[0]].loc[mt[1], "tm"])
    take("novel", [best[1]], f"best prediction of a target without an earlier same-fold structure ({NAMES[best[0]]})")
    take("pseudoknot", tm[pk == True].mean(axis=1).sort_values(ascending=False).index,    # noqa: E712
         "native pseudoknot, highest mean TM")
    return pd.DataFrame(rows)


def main() -> None:
    cases = pick()
    meta = pd.concat([pd.read_csv(RESULTS / f"targets_{s}.tsv", sep="\t") for s in ("mvp", "extended")])
    meta["target_id"] = meta.pdb_id + "_" + meta.label_asym_id
    meta = meta.set_index("target_id")
    sc = {m: read_scores(m).set_index("target_id") for m in ALL_MODELS}
    ld = {m: pd.read_csv(RESULTS / m / "lddt.tsv", sep="\t").set_index("target_id") for m in ALL_MODELS}
    out = []
    fig = plt.figure(figsize=(2.5 * (len(ALL_MODELS) + 1), 2.6 * len(cases)))
    for r, c in enumerate(cases.itertuples()):
        m0 = meta.loc[c.target_id]
        label = f"{c.kind}: {c.target_id} (native)\n{m0.length} nt, {m0.rfam_id if m0.rfam_id != 'none' else 'no Rfam'}"
        for k, m in enumerate(("native",) + ALL_MODELS):
            ax = fig.add_subplot(len(cases), len(ALL_MODELS) + 1, r * (len(ALL_MODELS) + 1) + k + 1, projection="3d")
            ax.set_axis_off()
            try:
                if m == "native":
                    n, _ = trace("af3", c.target_id)
                    ax.plot(*n.T, color=GREY, lw=1.6)
                    ax.set_title(label, fontsize=7.5, color=INK, loc="left")
                else:
                    n, p = trace(m, c.target_id)
                    ax.plot(*n.T, color=GREY, lw=1.2, alpha=0.8)
                    ax.plot(*p.T, color=BLUE, lw=1.4)
                    s, l = sc[m].loc[c.target_id], ld[m].loc[c.target_id]
                    ax.set_title(f"{NAMES[m]}\nTM {s.tm:.2f} · lDDT {l.lddt_all:.2f}", fontsize=7.5, color=INK)
                    out.append({**c._asdict(), "model": m, "tm": s.tm, "lddt_all": l.lddt_all,
                                "judged": bool(s.new_to_model), "max_tm": s.max_tm, "title": m0.title})
            except FileNotFoundError:
                ax.set_title(f"{NAMES.get(m, m)}\nno prediction", fontsize=7.5, color=INK2)
    fig.suptitle("Native (grey) and top-ranked prediction (blue), C3' backbone after superposition",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    d = RESULTS / "comparison"
    fig.savefig(d / "case_studies.png", dpi=150, bbox_inches="tight")
    pd.DataFrame(out).round(3).drop(columns=["Index"], errors="ignore").to_csv(
        d / "case_studies.tsv", sep="\t", index=False, lineterminator="\n")
    pd.set_option("display.width", 220, "display.max_colwidth", 60)
    print(pd.DataFrame(out).pivot_table(index=["kind", "target_id", "title"], columns="model",
                                        values="tm").round(2).to_string())
    print(f"-> {d}/case_studies.png")


if __name__ == "__main__":
    main()
