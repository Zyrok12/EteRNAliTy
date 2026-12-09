"""Accuracy of one model against the similarity of its targets to what it could have trained on,
plus its runtime, GPU memory and errors.

    python -m rnadata score <model>                  # first: results/<model>/scores.tsv
    python evaluation/model_analysis.py <model> [<model> ...]

Uses the targets the model is judged on (new_to_model) and max_tm against the structures released
before the model's own cutoff (results/similarity_by_model.tsv, copied into scores.tsv).
Figures go to results/<model>/figures/; the numbers are printed (quote them in the write-up).
Runtime, GPU memory and errors come from results/af3/af3_runs.tsv or results/<model>/<model>_runs.tsv.
"""
from __future__ import annotations

import argparse
import sys

import matplotlib
import matplotlib.ticker
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import mannwhitneyu, spearmanr  # noqa: E402

from rnadata.evaluation import NAMES, judged, read_scores, runs_per_target  # noqa: E402
from rnadata.scoring import GOOD_FOLD, GROUPS, RESULTS  # noqa: E402

# chart style (reference dataviz palette: one blue ramp for the ordered groups, grey ink)
INK, INK2, GRID, MUTED = "#0b0b0b", "#52514e", "#e6e5e0", "#b4b3ab"
BLUE = {"novel": "#86b6ef", "related": "#2a78d6", "seen": "#104281"}
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight"})
LEN_BINS, LEN_LABELS = [0, 40, 80, 150, 300, 500], ["20–40", "41–80", "81–150", "151–300", "301–500"]
# hand-placed labels for the AF3 write-up (results/af3/af3_results.md); other models get none
NOTES = {"af3": {"9N3I_A": ("glycine riboswitch", (8, -12)),
                 "8V1I_B": ("mascRNA / menRNA (6 targets)", (-12, 14)),
                 "9OY3_A": ("RNase P RNA (4 conformers)", (10, -14)),
                 "8ZAU_A": ("methyltransferase ribozyme", (-10, -14)),
                 "9G7C_A": ("raiA RNA (5 targets)", (30, -28))}}
MIN_GROUP = 3      # tests and per-group medians only for groups with at least this many targets


def fig_similarity_hist(d: pd.DataFrame, name: str, cutoff: str, fig_dir) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    bins = np.arange(0.2, 1.0001, 0.05)
    for lo, hi, g in GROUPS:
        v = d.max_tm[(d.max_tm >= lo) & (d.max_tm < hi)]
        ax.hist(v, bins=bins, color=BLUE[g], edgecolor="white", lw=1.5, label=f"{g} ({len(v)})")
    ax.set_xlim(0.2, 1.0)
    ax.set_xlabel(f"max_tm: TM-score of the most similar structure released before {cutoff}")
    ax.set_ylabel("targets")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=9)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_title(f"{name}: {(d.max_tm < GOOD_FOLD).sum()} of {len(d)} targets have no earlier "
                 "structure with the same fold", loc="left", fontsize=11, color=INK)
    fig.savefig(fig_dir / "max_tm_distribution.png")
    plt.close(fig)


def fig_by_group(d: pd.DataFrame, name: str, model: str, fig_dir) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    rng = np.random.default_rng(1)
    for i, (_, _, g) in enumerate(GROUPS):
        y = d.loc[d.similarity_group == g, "tm"].to_numpy()
        if not len(y):
            continue
        x = i + rng.uniform(-0.18, 0.18, len(y))
        ax.scatter(x, y, s=22, color=BLUE[g], alpha=0.85, edgecolor="white", linewidth=0.6, zorder=3)
        ax.plot([i - 0.28, i + 0.28], [np.median(y)] * 2, color=INK, lw=2, zorder=4)
        ax.text(i + 0.31, np.median(y), f"median {np.median(y):.2f}", va="center", fontsize=9, color=INK)
        ax.text(i, 0.97, f"{(y >= GOOD_FOLD).sum()} of {len(y)} right fold", ha="center", fontsize=9, color=INK)
    ax.axhline(GOOD_FOLD, color=INK2, lw=1, ls=(0, (4, 3)), zorder=1)
    ax.text(-0.47, GOOD_FOLD + 0.012, "TM 0.45: right fold", ha="left", fontsize=8.5, color=INK2)
    labels = [f"{g}\nmax_tm {lo:.2f}–{min(hi, 1):.2f}\n(n = {(d.similarity_group == g).sum()})"
              for lo, hi, g in GROUPS]
    ax.set_xticks(range(3), labels)
    ax.set_xlim(-0.5, 2.6)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel(f"{name} TM-score vs native")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.set_title(f"{name} accuracy by similarity to structures before its cutoff",
                 loc="left", fontsize=11, color=INK)
    fig.savefig(fig_dir / f"{model}_by_similarity.png")
    plt.close(fig)


def fig_vs_nearest(d: pd.DataFrame, name: str, model: str, cutoff: str, fig_dir) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    above = d.tm > d.max_tm
    ax.fill_between([0, 1], [0, 1], 1, color="#f2f6fc", zorder=0)
    ax.plot([0, 1], [0, 1], color=INK2, lw=1, zorder=1)
    ax.text(0.22, 0.97, f"{name} beats the nearest\nearlier structure", fontsize=8.5, color=INK2, va="top")
    for lo, _, _ in GROUPS[1:]:
        ax.axvline(lo, color=GRID, lw=1, zorder=1)
    ax.scatter(d.max_tm[~above], d.tm[~above], s=22, color=MUTED, edgecolor="white", lw=0.6, zorder=3)
    ax.scatter(d.max_tm[above], d.tm[above], s=26, color=BLUE["related"], edgecolor="white", lw=0.6,
               zorder=4)
    for tid, (text, off) in NOTES.get(model, {}).items():
        if tid not in set(d.target_id):
            continue
        r = d.loc[d.target_id == tid].iloc[0]
        ax.annotate(text, (r.max_tm, r.tm), xytext=off, textcoords="offset points", fontsize=8.5,
                    color=INK, ha="right" if off[0] < 0 else ("left" if off[0] > 0 else "center"),
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    for (lo, hi, g) in GROUPS:
        ax.text((lo + min(hi, 1)) / 2 if lo else 0.36, 0.015, g, ha="center", fontsize=9, color=INK2)
    ax.set_xlim(0.2, 1.0)
    ax.set_ylim(0, 1.0)
    (x0, y0), (x1, y1) = ax.transData.transform([(0.2, 0.2), (1, 1)])
    ax.text(0.70, 0.715, f"{name} = nearest earlier structure", ha="center", va="bottom", fontsize=8.5,
            color=INK2, rotation=np.degrees(np.arctan2(y1 - y0, x1 - x0)), rotation_mode="anchor")
    ax.set_xlabel(f"max_tm: TM-score of the most similar structure released before {cutoff}")
    ax.set_ylabel(f"{name} TM-score vs native")
    ax.set_title(f"{name} beats simply copying the nearest earlier structure for {above.sum()} of "
                 f"{len(d)} targets", loc="left", fontsize=11, color=INK)
    fig.savefig(fig_dir / f"{model}_vs_nearest_structure.png")
    plt.close(fig)


def fig_confidence(d: pd.DataFrame, name: str, model: str, fig_dir) -> None:
    conf, label, cut = "ptm", "pTM", 0.5
    if d["ptm"].notna().sum() < 5:                 # no pTM written: fall back to pLDDT
        conf, label, cut = "plddt", "mean pLDDT", 70
    if d[conf].notna().sum() < 5:
        return
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for _, _, g in GROUPS:
        s = d[d.similarity_group == g]
        ax.scatter(s[conf], s.tm, s=22, color=BLUE[g], edgecolor="white", lw=0.6, label=g, zorder=3)
    ax.axhline(GOOD_FOLD, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.axvline(cut, color=INK2, lw=1, ls=(0, (4, 3)))
    wrong_conf = ((d[conf] >= cut) & (d.tm < GOOD_FOLD)).sum()
    ax.text(0.98, 0.05, f"confident but wrong: {wrong_conf}", fontsize=9, color=INK,
            transform=ax.transAxes, ha="right")
    ax.set_ylim(0, 1.0)
    ax.set_xlabel(f"{name} confidence ({label} of the top-ranked model)")
    ax.set_ylabel(f"{name} TM-score vs native")
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(title="similarity group", frameon=False, fontsize=9, title_fontsize=9, loc="upper left")
    rho = spearmanr(d[conf], d.tm, nan_policy="omit").statistic
    ax.set_title(f"{name}'s confidence against its accuracy (Spearman ρ = {rho:.2f})", loc="left",
                 fontsize=11, color=INK)
    fig.savefig(fig_dir / f"{model}_confidence.png")
    plt.close(fig)


def fig_runtime(t: pd.DataFrame, name: str, model: str, fig_dir) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.scatter(t.length, t.wall_s / 60, s=20, color=BLUE["related"], edgecolor="white", lw=0.5,
               label="total per target (all seeds)", zorder=3)
    if t.gpu_s.notna().any():
        ax.scatter(t.length, t.gpu_s / 60, s=14, color=MUTED, edgecolor="white", lw=0.5,
                   label="of which GPU inference", zorder=2)
    ax.set_xlim(0, 510)
    ax.set_ylim(0, None)
    ax.set_xlabel("target length (nt)")
    ax.set_ylabel("minutes")
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.set_title(f"{name} runtime per target ({t.wall_s.sum() / 3600:.1f} h in total, "
                 f"peak GPU memory {t.peak_mib.max() / 1024:.1f} GB)", loc="left", fontsize=11, color=INK)
    fig.savefig(fig_dir / f"{model}_runtime.png")
    plt.close(fig)


def summary(d: pd.DataFrame, name: str) -> None:
    print(f"\n{name}: {len(d)} judged targets ({d.target_set.value_counts().to_dict()})")
    print(d.groupby("target_set").agg(n=("tm", "size"), median=("tm", "median"),
                                      right_fold=("tm", lambda x: (x >= GOOD_FOLD).sum()),
                                      max_tm=("max_tm", "median")).round(3).to_string())
    print(f"all | median TM {d.tm.median():.3f} | right fold {(d.tm >= GOOD_FOLD).sum()} | "
          f"rho(max_tm, TM) {spearmanr(d.max_tm, d.tm).statistic:.2f} | "
          f"beats nearest {(d.tm > d.max_tm).sum()}: {d.loc[d.tm > d.max_tm, 'target_id'].tolist()}")
    print(d.groupby("similarity_group").agg(n=("tm", "size"), median=("tm", "median"),
                                            right_fold=("tm", lambda x: (x >= GOOD_FOLD).sum()),
                                            ptm=("ptm", "median"), length=("length", "median"),
                                            homomer=("context", lambda x: (x == "rna_homomer").mean()),
                                            clusters=("clu90", "nunique")).round(3).to_string())
    g = d.groupby("similarity_group").tm
    sizes = g.size()
    if sizes.get("novel", 0) >= MIN_GROUP and sizes.get("seen", 0) >= MIN_GROUP:
        print("novel vs seen Mann-Whitney p =",
              f"{mannwhitneyu(g.get_group('novel'), g.get_group('seen')).pvalue:.1e}")
    else:
        print(f"novel vs seen test skipped: fewer than {MIN_GROUP} targets in a group {sizes.to_dict()}")
    # extended targets have no 90% cluster: the per-cluster view covers the MVP targets only
    c = d.dropna(subset=["clu90"]).groupby("clu90").agg(tm=("tm", "median"), max_tm=("max_tm", "median"))
    if len(c) >= 5:
        c["g"] = pd.cut(c.max_tm, [lo for lo, _, _ in GROUPS] + [np.inf], right=False,
                        labels=[g for _, _, g in GROUPS])
        print("per 90% cluster:", c.groupby("g", observed=True).agg(
              n=("tm", "size"), median=("tm", "median"),
              right=("tm", lambda x: (x >= GOOD_FOLD).sum())).round(3).to_dict("index"),
              f"rho {spearmanr(c.max_tm, c.tm).statistic:.2f}")
    mono = d[d.context == "rna_monomer"]
    print("monomers only:", mono.groupby("similarity_group").agg(
          n=("tm", "size"), median=("tm", "median"),
          right=("tm", lambda x: (x >= GOOD_FOLD).sum())).round(2).to_dict("index"))
    if len(d) >= 10:
        import statsmodels.formula.api as smf
        m = smf.ols("tm ~ max_tm + np.log(length) + I(context == 'rna_homomer')", data=d).fit()
        print("OLS:", m.params.round(3).to_dict(), "p:", m.pvalues.map(lambda p: f"{p:.1e}").to_dict())
    seen_threshold_check(d)
    conf = d.ptm if d.ptm.notna().any() else d.plddt / 100
    print(f"confidence: rho(conf, TM) {spearmanr(conf, d.tm, nan_policy='omit').statistic:.2f}, "
          f"right folds with conf < 0.5: {((d.tm >= GOOD_FOLD) & (conf < 0.5)).sum()} of {(d.tm >= GOOD_FOLD).sum()}")


def seen_threshold_check(d: pd.DataFrame, cuts=(0.65, 0.70, 0.75)) -> None:
    """Sensitivity of the related/seen boundary (0.70 is our own convention; 0.45 is RNA-align's)."""
    print("seen threshold check (related/seen boundary):")
    for cut in cuts:
        rel, seen = d[(d.max_tm >= GOOD_FOLD) & (d.max_tm < cut)], d[d.max_tm >= cut]
        p = (f"{mannwhitneyu(rel.tm, seen.tm).pvalue:.1e}"
             if min(len(rel), len(seen)) >= MIN_GROUP else "n/a")
        print(f"  {cut:.2f}: related n={len(rel)} median {rel.tm.median():.2f} right "
              f"{(rel.tm >= GOOD_FOLD).sum()} | seen n={len(seen)} median {seen.tm.median():.2f} "
              f"right {(seen.tm >= GOOD_FOLD).sum()} | related vs seen p={p}")


def runtime_summary(t: pd.DataFrame, name: str) -> None:
    """Runtime, GPU memory and errors over every target run (also those not judged)."""
    if not len(t):
        print(f"\n{name}: no run log yet")
        return
    warm = t[~t.first_in_job]
    print(f"\n{name} runs: {len(t)} targets | status {t.status.value_counts().to_dict()} | "
          f"retried {int(t.retried.sum())} | GPU {t.gpu_model.dropna().unique().tolist()}")
    gpu = f", GPU inference {t.gpu_s.sum() / 3600:.2f} h" if t.gpu_s.notna().any() else ""
    print(f"total wall {t.wall_s.sum() / 3600:.2f} h{gpu}; peak GPU memory {t.peak_mib.max():.0f} MiB "
          f"({warm.peak_mib.max():.0f} MiB without the first target of each job)")
    t = t.assign(bin=pd.cut(t.length, LEN_BINS, labels=LEN_LABELS))
    print(t.groupby("bin", observed=True).agg(n=("length", "size"), wall_med_s=("wall_s", "median"),
                                              wall_max_s=("wall_s", "max"), peak_med_mib=("peak_mib", "median"),
                                              peak_max_mib=("peak_mib", "max")).round(0).to_string())
    bad = t[t.status != "ok"]
    if len(bad):
        print("failed:", bad[["target_id", "length", "status"]].to_dict("records"))


def analyse(model: str) -> None:
    name = NAMES.get(model, model)
    scores = read_scores(model)
    if scores is None:
        sys.exit(f"no results/{model}/scores.tsv: run python -m rnadata score {model} first")
    j = judged(scores)
    missing = j.max_tm.isna()
    if missing.any():
        print(f"WARNING: {missing.sum()} judged targets have no similarity yet, left out "
              f"(python -m rnadata model-similarity --models {model}, then rnadata score {model})")
    d = j[~missing].reset_index(drop=True)
    fig_dir = RESULTS / model / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    if len(d):
        cutoff = str(d.cutoff.iloc[0])
        fig_similarity_hist(d, name, cutoff, fig_dir)
        fig_by_group(d, name, model, fig_dir)
        fig_vs_nearest(d, name, model, cutoff, fig_dir)
        fig_confidence(d, name, model, fig_dir)
        summary(d, name)
    t = runs_per_target(model).merge(scores[["target_id", "length"]], on="target_id", how="left")
    if len(t):
        fig_runtime(t, name, model, fig_dir)
    runtime_summary(t, name)
    print(f"figures -> {fig_dir}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("models", nargs="+", help="af3, boltz2, chai1, protenix, openfold3")
    for m in ap.parse_args().models:
        analyse(m)


if __name__ == "__main__":
    main()
