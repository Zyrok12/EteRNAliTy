"""Figures for the manuscript that the per-model reports do not have, from the result tables.

    python evaluation/manuscript_figures.py

Writes results/comparison/fig_*.png:
    fig_pairwise_differences   paired TM differences with 95% cluster-bootstrap intervals
    fig_local_vs_global        lDDT and INF of right and wrong folds, per model
    fig_confidence             the model's pTM against the TM-score it earned, per model
    fig_breakdowns             median TM by length and by Rfam type, per model
    fig_clash                  steric-clash proxy on the 63 targets new to every model, with the native
    fig_cost_accuracy          GPU time against right folds on the same 63 targets
All use each model's own judged targets except where the title says otherwise.
"""
from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from rnadata.evaluation import ALL_MODELS, NAMES, judged, read_scores, runs_per_target, shared_targets  # noqa: E402
from rnadata.scoring import GOOD_FOLD, RESULTS  # noqa: E402

INK, INK2, GRID = "#0b0b0b", "#52514e", "#e6e5e0"
# one colour per model (Okabe-Ito, colour-blind safe); the same model has the same colour everywhere
COLOR = {"af3": "#0072B2", "boltz2": "#E69F00", "chai1": "#009E73", "protenix": "#CC79A7", "openfold3": "#D55E00"}
RIGHT, WRONG = "#2a78d6", "#b9b7ae"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight"})
OUT = RESULTS / "comparison"


def judged_frames() -> dict[str, pd.DataFrame]:
    out = {}
    for m in ALL_MODELS:
        s = read_scores(m)
        if s is None:
            continue
        d = judged(s)
        for name in ("lddt", "base_pairs", "clash"):
            p = RESULTS / m / f"{name}.tsv"
            if p.exists():
                d = d.merge(pd.read_csv(p, sep="\t"), on="target_id", suffixes=("", f"_{name}"))
        out[m] = d
    return out


def fig_pairwise(out) -> None:
    p = pd.read_csv(OUT / "pairwise.tsv", sep="\t").sort_values("mean_diff").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    y = np.arange(len(p))
    for i, r in p.iterrows():
        sig = r.mean_diff_lo > 0 or r.mean_diff_hi < 0
        ax.plot([r.mean_diff_lo, r.mean_diff_hi], [i, i], color=RIGHT if sig else WRONG, lw=2)
        ax.scatter(r.mean_diff, i, s=36, color=RIGHT if sig else WRONG, zorder=3)
    ax.axvline(0, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.set_yticks(y)
    ax.set_yticklabels([f"{NAMES[a]} − {NAMES[b]}  (n={n})" for a, b, n in zip(p.model_a, p.model_b, p.shared)])
    ax.set_xlabel("mean paired TM-score difference (95% bootstrap interval, 90% clusters resampled)")
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_title("Paired differences between models on the targets both were judged on\n"
                 "(blue = interval excludes 0; grey = it includes 0)", fontsize=10, loc="left", color=INK)
    fig.savefig(out / "fig_pairwise_differences.png")
    plt.close(fig)


def fig_local_global(out, frames) -> None:
    panels = [("lddt_all", "lDDT (all atoms)"), ("inf_wc", "canonical INF (helices)"),
              ("inf_nwc", "non-canonical INF (tertiary contacts)")]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    for ax, (col, title) in zip(axes, panels):
        for i, m in enumerate(frames):
            d = frames[m]
            for k, (sel, c, lab) in enumerate(((d.tm > GOOD_FOLD, RIGHT, "right fold"), (d.tm <= GOOD_FOLD, WRONG, "wrong fold"))):
                v = d.loc[sel, col].dropna()
                x = i + (k - 0.5) * 0.3
                if len(v):
                    ax.plot([x, x], np.percentile(v, [25, 75]), color=c, lw=3)
                    ax.scatter(x, v.median(), s=34, color=c, edgecolor="white", zorder=3,
                               label=lab if i == 0 else None)
        ax.set_xticks(range(len(frames)))
        ax.set_xticklabels([NAMES[m] for m in frames], rotation=30)
        ax.set_title(title, fontsize=10, loc="left", color=INK)
        ax.set_ylim(0, 1.02)
        ax.grid(axis="y", color=GRID, lw=0.8)
    axes[0].set_ylabel("median and interquartile range")
    axes[0].legend(frameon=False, loc="lower right")
    fig.suptitle("Local accuracy of right and wrong folds: helices survive a wrong fold, tertiary contacts do not",
                 x=0.01, ha="left", fontsize=11, color=INK)
    fig.savefig(out / "fig_local_vs_global.png")
    plt.close(fig)


def fig_confidence(out, frames) -> None:
    fig, axes = plt.subplots(1, len(frames), figsize=(2.6 * len(frames), 3.0), sharex=True, sharey=True)
    for ax, (m, d) in zip(axes, frames.items()):
        right = d.tm > GOOD_FOLD
        ax.scatter(d.ptm[~right], d.tm[~right], s=14, color=WRONG, edgecolor="white", lw=0.4)
        ax.scatter(d.ptm[right], d.tm[right], s=14, color=RIGHT, edgecolor="white", lw=0.4)
        ax.axhline(GOOD_FOLD, color=INK2, lw=0.8, ls=(0, (4, 3)))
        ax.axvline(0.5, color=INK2, lw=0.8, ls=(0, (1, 2)))
        rho = spearmanr(d.ptm, d.tm).statistic
        ax.set_title(f"{NAMES[m]}  ρ={rho:.2f}", fontsize=9, loc="left", color=INK)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("the model's pTM")
    axes[0].set_ylabel("TM-score vs native")
    fig.suptitle("Confidence against accuracy (blue = right fold; dashed: TM 0.45; dotted: pTM 0.5)",
                 x=0.01, y=1.06, ha="left", fontsize=10, color=INK)
    fig.savefig(out / "fig_confidence.png")
    plt.close(fig)


def fig_breakdowns(out) -> None:
    b = pd.read_csv(OUT / "breakdowns.tsv", sep="\t")
    panels = [("length (nt)", "RNA length (nt)", None),
              ("rfam_type", "Rfam type", ["riboswitch", "intron", "ribozyme", "tRNA", "other ncRNA gene", "no Rfam family"])]
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True, gridspec_kw={"width_ratios": [5, 6]})
    for ax, (factor, label, order) in zip(axes, panels):
        f = b[b.factor == factor]
        levels = order or list(dict.fromkeys(f.level))
        for j, m in enumerate(ALL_MODELS):
            sub = f[f.model == m].set_index("level")
            for i, lv in enumerate(levels):
                if lv not in sub.index or sub.loc[lv, "n"] < 3:
                    continue
                r = sub.loc[lv]
                x = i + (j - 2) * 0.13
                if pd.notna(r.tm_lo):
                    ax.plot([x, x], [r.tm_lo, r.tm_hi], color=COLOR[m], lw=1.3)
                ax.scatter(x, r.median_tm, s=22, color=COLOR[m], edgecolor="white", lw=0.4, zorder=3,
                           label=NAMES[m] if i == 0 or (lv == levels[1]) and m not in ("af3",) else None)
        ax.axhline(GOOD_FOLD, color=INK2, lw=0.8, ls=(0, (4, 3)))
        ax.set_xticks(range(len(levels)))
        ax.set_xticklabels(levels, rotation=20 if factor != "length (nt)" else 0)
        ax.set_xlabel(label)
        ax.set_ylim(0, 1)
        ax.grid(axis="y", color=GRID, lw=0.8)
    axes[0].set_ylabel("median TM-score (95% interval)")
    handles = [plt.Line2D([], [], marker="o", ls="", color=COLOR[m], label=NAMES[m]) for m in ALL_MODELS]
    axes[1].legend(handles=handles, frameon=False, ncol=5, loc="upper center", bbox_to_anchor=(0.0, 1.17), fontsize=8)
    fig.savefig(out / "fig_breakdowns.png")
    plt.close(fig)


def fig_clash(out, frames) -> None:
    ids = set(shared_targets({m: read_scores(m) for m in ALL_MODELS}).target_id)
    data, labels, colors = [], [], []
    nat = frames["protenix"][frames["protenix"].target_id.isin(ids)]
    data.append(nat.native_per_1000.to_numpy()); labels.append("native"); colors.append(INK2)
    for m, d in frames.items():
        d = d[d.target_id.isin(ids)]
        data.append(d.pred_per_1000.to_numpy()); labels.append(NAMES[m]); colors.append(COLOR[m])
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False, medianprops={"color": INK, "lw": 1.6})
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c); patch.set_alpha(0.45); patch.set_edgecolor(c)
    rng = np.random.default_rng(1)
    for i, v in enumerate(data, start=1):
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=8, color=colors[i - 1], alpha=0.8, lw=0)
    ax.set_xticklabels(labels)
    ax.set_ylabel("clashing atom pairs per 1,000 atoms")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_title("Steric-clash proxy (heavy atoms closer than 2.2 Å) on the 63 targets new to every model",
                 fontsize=10, loc="left", color=INK)
    fig.savefig(out / "fig_clash.png")
    plt.close(fig)


def fig_cost(out, frames) -> None:
    ids = set(shared_targets({m: read_scores(m) for m in ALL_MODELS}).target_id)
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    for m, d in frames.items():
        runs = runs_per_target(m)
        h = runs[runs.target_id.isin(ids)].wall_s.sum() / 3600
        right = int((d[d.target_id.isin(ids)].tm > GOOD_FOLD).sum())
        ax.scatter(h, right, s=90, color=COLOR[m], edgecolor="white", zorder=3)
        ax.annotate(NAMES[m], (h, right), xytext=(7, 4), textcoords="offset points", fontsize=9, color=INK)
    ax.set_xlabel("wall time for the 63 targets (hours, one V100S, 15 predictions each)")
    ax.set_ylabel("right folds (TM > 0.45), out of 63")
    ax.set_ylim(0, 45)
    ax.set_xlim(0, 9)
    ax.grid(color=GRID, lw=0.8)
    ax.set_title("Cost against accuracy on the 63 targets new to every model", fontsize=10, loc="left", color=INK)
    fig.savefig(out / "fig_cost_accuracy.png")
    plt.close(fig)


def main() -> None:
    frames = judged_frames()
    fig_pairwise(OUT)
    fig_local_global(OUT, frames)
    fig_confidence(OUT, frames)
    fig_breakdowns(OUT)
    fig_clash(OUT, frames)
    fig_cost(OUT, frames)
    print("wrote", ", ".join(sorted(p.name for p in OUT.glob("fig_*.png"))))


if __name__ == "__main__":
    main()
