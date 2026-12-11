"""Every model side by side: accuracy, similarity, confidence, runtime, GPU memory and errors.

    python -m rnadata score af3 boltz2 chai1 protenix openfold3     # the models that have results
    python evaluation/compare_models.py

Uses every model with a results/<model>/scores.tsv and writes results/comparison/:
    summary.tsv          one row per model: judged targets, median TM, right folds, per similarity
                         group, beats-nearest count, confidence; runtime, peak GPU memory and failed
                         runs over everything it ran
    pairwise.tsv         every pair of models on the targets judged for both (paired Wilcoxon)
    shared_targets.tsv   TM of every model on the targets judged for all of them
    comparison_by_group.png, comparison_shared.png

Each model is judged on its own targets and grouped by similarity at its own cutoff, so the summary
rows describe different target sets; pairwise.tsv and shared_targets.tsv compare like with like.
"""
from __future__ import annotations

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from rnadata.evaluation import (ALL_MODELS, NAMES, model_summary, pairwise, read_scores,  # noqa: E402
                                runs_per_target, shared_targets)
from rnadata.scoring import GOOD_FOLD, GROUPS, RESULTS  # noqa: E402

INK, INK2, GRID = "#0b0b0b", "#52514e", "#e6e5e0"
BLUE = {"novel": "#86b6ef", "related": "#2a78d6", "seen": "#104281"}
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight"})


def fig_by_group(summary: pd.DataFrame, out) -> None:
    """Median TM per similarity group, one cluster of bars per model (each at its own cutoff)."""
    fig, ax = plt.subplots(figsize=(9.0, 4.2))
    x = np.arange(len(summary))
    w = 0.26
    for i, (_, _, g) in enumerate(GROUPS):
        vals = summary[f"{g}_median_tm"].to_numpy(dtype=float)
        ax.bar(x + (i - 1) * w, np.nan_to_num(vals), w, color=BLUE[g], label=g)
        for xi, v, n in zip(x + (i - 1) * w, vals, summary[f"{g}_n"]):
            ax.text(xi, (0 if np.isnan(v) else v) + 0.01, f"n={n}", ha="center", fontsize=7, color=INK2)
    ax.axhline(GOOD_FOLD, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.set_xticks(x, [f"{NAMES[m]}\ncutoff {c}" for m, c in zip(summary.model, summary.cutoff)], fontsize=9)
    ax.set_ylim(0, 1)
    ax.set_ylabel("median TM-score on judged targets")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(title="similarity group", frameon=False, fontsize=9, title_fontsize=9)
    ax.set_title("Accuracy by similarity to each model's own training data", loc="left",
                 fontsize=11, color=INK)
    fig.savefig(out / "comparison_by_group.png")
    plt.close(fig)


def fig_shared(shared: pd.DataFrame, out) -> None:
    """TM of every model on the targets judged for all of them, one line per target."""
    models = [c for c in shared.columns if c != "target_id"]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    x = np.arange(len(models))
    for _, r in shared.iterrows():
        ax.plot(x, r[models].to_numpy(dtype=float), color=GRID, lw=0.8, zorder=1)
    for i, m in enumerate(models):
        y = shared[m].to_numpy(dtype=float)
        ax.scatter(np.full(len(y), i), y, s=20, color=BLUE["related"], edgecolor="white", lw=0.5, zorder=3)
        ax.plot([i - 0.25, i + 0.25], [np.median(y)] * 2, color=INK, lw=2, zorder=4)
        ax.text(i, 1.02, f"{(y >= GOOD_FOLD).sum()} of {len(y)}\nright fold", ha="center", va="bottom", fontsize=8.5)
    ax.axhline(GOOD_FOLD, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.set_xticks(x, [NAMES[m] for m in models])
    ax.set_ylim(0, 1.14)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel("TM-score vs native")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.set_title(f"All models on the {len(shared)} targets new to every one of them", loc="left",
                 fontsize=11, color=INK)
    fig.savefig(out / "comparison_shared.png")
    plt.close(fig)


def main() -> None:
    scores = {m: s for m in ALL_MODELS if (s := read_scores(m)) is not None}
    if not scores:
        raise SystemExit("no results/<model>/scores.tsv yet: run python -m rnadata score <model>")
    out = RESULTS / "comparison"
    out.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame([model_summary(m, s, runs_per_target(m)) for m, s in scores.items()])
    pairs = pairwise(scores)
    shared = shared_targets(scores)
    for df, name in ((summary, "summary"), (pairs, "pairwise"), (shared, "shared_targets")):
        df.round(4).to_csv(out / f"{name}.tsv", sep="\t", index=False, lineterminator="\n")
    fig_by_group(summary, out)
    if len(scores) > 1 and len(shared):
        fig_shared(shared, out)

    pd.set_option("display.width", 200)
    acc = ["model", "cutoff", "judged", "median_tm", "right_fold", "right_fold_pct", "beats_nearest",
           "rho_max_tm_tm", "median_ptm", "rho_ptm_tm"]
    print("Accuracy on each model's judged targets:\n" + summary[acc].round(3).to_string(index=False))
    grp = ["model"] + [f"{g}_{k}" for _, _, g in GROUPS for k in ("n", "median_tm", "right_fold")]
    print("\nBy similarity group (each at its own cutoff):\n" + summary[grp].round(3).to_string(index=False))
    run = ["model", "targets_run", "total_wall_h", "median_wall_s", "max_wall_s", "peak_gpu_mib",
           "peak_gpu_mib_after_warmup", "failed", "oom", "timeout", "error", "retried", "gpu"]
    print("\nRuntime, GPU memory and errors:\n" + summary[run].to_string(index=False))
    if len(pairs):
        print("\nHead to head on shared judged targets:\n" + pairs.round(3).to_string(index=False))
        print(f"\n{len(shared)} targets judged for all {len(scores)} models")
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
