"""AF3 accuracy on the 118 MVP targets against their similarity to pre-cutoff structures.

    python evaluation/af3_analysis.py [--rescore] [--usalign PATH]

1. Scores each top-ranked AF3 model against its native chain with US-align (-mol RNA -TMscore 1:
   residues matched by position, TM normalised by the native) -> results/af3/af3_scores.tsv.
   Skipped if that file exists, unless --rescore.
2. Joins scores, AF3 confidences and the stage 7 similarity (max_tm) -> results/af3/af3_analysis.tsv.
3. Draws the figures in results/af3/figures/ and prints the numbers quoted in
   results/af3/af3_results.md, including runtime and GPU memory from results/af3/af3_runs.tsv.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import gemmi
import matplotlib
import matplotlib.ticker
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import mannwhitneyu, spearmanr  # noqa: E402

from rnadata.config import REPO_ROOT, load_config  # noqa: E402
from rnadata.tools import run_tool  # noqa: E402

RES = REPO_ROOT / "results"
FIG = RES / "af3" / "figures"
GOOD = 0.45                                   # TM-score above which two RNAs share their fold
GROUPS = [(0.0, 0.45, "novel"), (0.45, 0.70, "related"), (0.70, 1.01, "seen")]

# chart style (reference dataviz palette: one blue ramp for the ordered groups, grey ink)
INK, INK2, GRID, MUTED = "#0b0b0b", "#52514e", "#e6e5e0", "#b4b3ab"
BLUE = {"novel": "#86b6ef", "related": "#2a78d6", "seen": "#104281"}
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight"})


def target_ids(t: pd.DataFrame) -> pd.Series:
    return t["pdb_id"].astype(str) + "_" + t["label_asym_id"].astype(str)


def score(targets: list[str], cfg: dict) -> pd.DataFrame:
    rows = []
    for tid in targets:
        model = RES / "af3" / "single_seq" / tid / f"{tid}_model.cif.gz"
        native = RES / "natives" / f"{tid}.pdb.gz"
        out = run_tool(cfg, "usalign", [model, native, "-mol", "RNA", "-TMscore", 1, "-outfmt", 2]).stdout
        f = next(line.split("\t") for line in out.splitlines() if line and not line.startswith("#"))
        conf = json.loads(next(model.parent.glob("*summary_confidences.json")).read_text())
        st = gemmi.read_structure(str(model))
        plddt = float(np.mean([a.b_iso for r in st[0][0] for a in r]))
        rows.append({"target": tid, "af3_tm": float(f[3]), "af3_rmsd": float(f[4]),
                     "ptm": conf["ptm"], "ranking_score": conf["ranking_score"],
                     "mean_plddt": round(plddt, 2)})
        print(f"scored {tid}: TM {float(f[3]):.3f}", flush=True)
    return pd.DataFrame(rows)


def group(max_tm: float) -> str:
    return next(name for lo, hi, name in GROUPS if lo <= max_tm < hi)


def table(cfg: dict, rescore: bool) -> pd.DataFrame:
    t = pd.read_csv(RES / "targets_mvp.tsv", sep="\t", dtype={"pdb_id": str, "label_asym_id": str})
    t["target"] = target_ids(t)
    scores_path = RES / "af3" / "af3_scores.tsv"
    if rescore or not scores_path.exists():
        score(t["target"].tolist(), cfg).to_csv(scores_path, sep="\t", index=False)
    d = t.merge(pd.read_csv(scores_path, sep="\t"), on="target", validate="one_to_one")
    d["similarity_group"] = d["max_tm"].map(group)
    cols = ["target", "length", "context", "method", "resolution", "rfam_id", "clu90", "max_tm",
            "max_tm_ref", "similarity_group", "af3_tm", "af3_rmsd", "ptm", "ranking_score",
            "mean_plddt", "title"]
    d[cols].to_csv(RES / "af3" / "af3_analysis.tsv", sep="\t", index=False)
    return d


def fig_by_group(d: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    rng = np.random.default_rng(1)
    for i, (_, _, g) in enumerate(GROUPS):
        y = d.loc[d.similarity_group == g, "af3_tm"].to_numpy()
        x = i + rng.uniform(-0.18, 0.18, len(y))
        ax.scatter(x, y, s=22, color=BLUE[g], alpha=0.85, edgecolor="white", linewidth=0.6, zorder=3)
        ax.plot([i - 0.28, i + 0.28], [np.median(y)] * 2, color=INK, lw=2, zorder=4)
        ax.text(i + 0.31, np.median(y), f"median {np.median(y):.2f}", va="center", fontsize=9, color=INK)
        ax.text(i, 0.97, f"{(y >= GOOD).sum()} of {len(y)} right fold", ha="center", fontsize=9, color=INK)
    ax.axhline(GOOD, color=INK2, lw=1, ls=(0, (4, 3)), zorder=1)
    ax.text(-0.47, GOOD + 0.012, "TM 0.45: right fold", ha="left", fontsize=8.5, color=INK2)
    labels = [f"{g}\nmax_tm {lo:.2f}–{min(hi, 1):.2f}\n(n = {(d.similarity_group == g).sum()})"
              for lo, hi, g in GROUPS]
    ax.set_xticks(range(3), labels)
    ax.set_xlim(-0.5, 2.6)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("AF3 TM-score vs native")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.set_title("AF3 is accurate mainly where a similar structure existed before the cutoff",
                 loc="left", fontsize=11, color=INK)
    fig.savefig(FIG / "af3_by_similarity.png")
    plt.close(fig)


def fig_vs_nearest(d: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    above = d.af3_tm > d.max_tm
    ax.fill_between([0, 1], [0, 1], 1, color="#f2f6fc", zorder=0)
    ax.plot([0, 1], [0, 1], color=INK2, lw=1, zorder=1)
    ax.text(0.22, 0.97, "AF3 beats the nearest\nearlier structure", fontsize=8.5, color=INK2, va="top")
    for lo, _, _ in GROUPS[1:]:
        ax.axvline(lo, color=GRID, lw=1, zorder=1)
    ax.scatter(d.max_tm[~above], d.af3_tm[~above], s=22, color=MUTED, edgecolor="white", lw=0.6, zorder=3)
    ax.scatter(d.max_tm[above], d.af3_tm[above], s=26, color=BLUE["related"], edgecolor="white", lw=0.6,
               zorder=4)
    notes = {"9N3I_A": ("glycine riboswitch", (8, -12)),
             "8V1I_B": ("mascRNA / menRNA (6 targets)", (-12, 14)),
             "9OY3_A": ("RNase P RNA (4 conformers)", (10, -14)),
             "8ZAU_A": ("methyltransferase ribozyme", (-10, -14)),
             "9G7C_A": ("raiA RNA (5 targets)", (30, -28))}
    for tid, (text, off) in notes.items():
        r = d.loc[d.target == tid].iloc[0]
        ax.annotate(text, (r.max_tm, r.af3_tm), xytext=off, textcoords="offset points", fontsize=8.5,
                    color=INK, ha="right" if off[0] < 0 else ("left" if off[0] > 0 else "center"),
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    for (lo, hi, g) in GROUPS:
        ax.text((lo + min(hi, 1)) / 2 if lo else 0.36, 0.015, g, ha="center", fontsize=9, color=INK2)
    ax.set_xlim(0.2, 1.0)
    ax.set_ylim(0, 1.0)
    (x0, y0), (x1, y1) = ax.transData.transform([(0.2, 0.2), (1, 1)])
    ax.text(0.70, 0.715, "AF3 = nearest earlier structure", ha="center", va="bottom", fontsize=8.5,
            color=INK2, rotation=np.degrees(np.arctan2(y1 - y0, x1 - x0)), rotation_mode="anchor")
    ax.set_xlabel("max_tm: TM-score of the most similar structure released before 2023-06-01")
    ax.set_ylabel("AF3 TM-score vs native")
    ax.set_title(f"AF3 beats simply copying the nearest earlier structure for {above.sum()} of {len(d)} targets",
                 loc="left", fontsize=11, color=INK)
    fig.savefig(FIG / "af3_vs_nearest_structure.png")
    plt.close(fig)


def fig_similarity_hist(d: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    bins = np.arange(0.2, 1.0001, 0.05)
    for lo, hi, g in GROUPS:
        v = d.max_tm[(d.max_tm >= lo) & (d.max_tm < hi)]
        ax.hist(v, bins=bins, color=BLUE[g], edgecolor="white", lw=1.5, label=f"{g} ({len(v)})")
    ax.set_xlim(0.2, 1.0)
    ax.set_xlabel("max_tm: TM-score of the most similar pre-cutoff structure")
    ax.set_ylabel("targets")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=9)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.set_title("A quarter of the targets have no earlier structure with the same fold",
                 loc="left", fontsize=11, color=INK)
    fig.savefig(FIG / "max_tm_distribution.png")
    plt.close(fig)


def fig_confidence(d: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for _, _, g in GROUPS:
        s = d[d.similarity_group == g]
        ax.scatter(s.ptm, s.af3_tm, s=22, color=BLUE[g], edgecolor="white", lw=0.6, label=g, zorder=3)
    ax.axhline(GOOD, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.axvline(0.5, color=INK2, lw=1, ls=(0, (4, 3)))
    wrong_conf = ((d.ptm >= 0.5) & (d.af3_tm < GOOD)).sum()
    ax.text(0.52, 0.05, f"confident but wrong: {wrong_conf}", fontsize=9, color=INK)
    ax.set_xlim(0, 0.8)
    ax.set_ylim(0, 1.0)
    ax.set_xlabel("AF3 confidence (pTM of the top-ranked model)")
    ax.set_ylabel("AF3 TM-score vs native")
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(title="similarity group", frameon=False, fontsize=9, title_fontsize=9, loc="upper left")
    rho = spearmanr(d.ptm, d.af3_tm).statistic
    ax.set_title(f"AF3's confidence tracks its accuracy (Spearman ρ = {rho:.2f})", loc="left",
                 fontsize=11, color=INK)
    fig.savefig(FIG / "af3_confidence.png")
    plt.close(fig)


def summary(d: pd.DataFrame) -> None:
    print(f"\n{len(d)} targets | AF3 median TM {d.af3_tm.median():.3f} | right fold "
          f"{(d.af3_tm >= GOOD).sum()} | rho(max_tm, AF3) {spearmanr(d.max_tm, d.af3_tm).statistic:.2f}")
    print(d.groupby("similarity_group").agg(n=("af3_tm", "size"), median=("af3_tm", "median"),
                                            right_fold=("af3_tm", lambda x: (x >= GOOD).sum()),
                                            ptm=("ptm", "median"), length=("length", "median"),
                                            homomer=("context", lambda x: (x == "rna_homomer").mean()),
                                            clusters=("clu90", "nunique")).round(3).to_string())
    g = d.groupby("similarity_group").af3_tm
    print("novel vs seen Mann-Whitney p =", f"{mannwhitneyu(g.get_group('novel'), g.get_group('seen')).pvalue:.1e}")
    c = d.groupby("clu90").agg(af3=("af3_tm", "median"), max_tm=("max_tm", "median"))
    c["g"] = c.max_tm.map(group)
    print("per 90% cluster:", c.groupby("g").agg(n=("af3", "size"), median=("af3", "median"),
          right=("af3", lambda x: (x >= GOOD).sum())).round(3).to_dict("index"),
          f"rho {spearmanr(c.max_tm, c.af3).statistic:.2f}")
    import statsmodels.formula.api as smf
    m = smf.ols("af3_tm ~ max_tm + np.log(length) + I(context == 'rna_homomer')", data=d).fit()
    print("OLS:", m.params.round(3).to_dict(), "p:", m.pvalues.map(lambda p: f"{p:.1e}").to_dict())
    print("AF3 above max_tm:", d.loc[d.af3_tm > d.max_tm, "target"].tolist())


LEN_BINS, LEN_LABELS = [0, 40, 80, 150, 300, 500], ["20–40", "41–80", "81–150", "151–300", "301–500"]


def runtime(d: pd.DataFrame) -> pd.DataFrame:
    """Per target: wall time (all 3 seeds), GPU inference time (sum over seeds), peak GPU memory."""
    r = pd.read_csv(RES / "af3" / "af3_runs.tsv", sep="\t", dtype={"target_id": str})
    print(f"\nAF3 runs: {len(r)} | status {r.status.value_counts().to_dict()} | exit codes "
          f"{r.exit_code.value_counts().to_dict()} | attempts {r.attempt.value_counts().to_dict()} | "
          f"jobs {r.job.nunique()} | GPU {r.gpu_model.unique().tolist()} | version {r.af3_version.unique().tolist()}")
    t = r.groupby("target_id").agg(wall_s=("wall_s", "first"), gpu_s=("t_inference_s", "sum"),
                                   peak_mib=("peak_gpu_mem_mib", "max")).reset_index()
    t = t.merge(d[["target", "length"]], left_on="target_id", right_on="target")
    t["bin"] = pd.cut(t.length, LEN_BINS, labels=LEN_LABELS)
    print(f"total wall {t.wall_s.sum() / 3600:.2f} h, GPU inference {t.gpu_s.sum() / 3600:.2f} h")
    print(t.groupby("bin", observed=True).agg(n=("length", "size"), wall_med_s=("wall_s", "median"),
                                              wall_max_s=("wall_s", "max"), peak_med_mib=("peak_mib", "median"),
                                              peak_max_mib=("peak_mib", "max")).round(0).to_string())
    print("highest peak:", t.loc[t.peak_mib.idxmax(), ["target_id", "length", "peak_mib"]].to_dict())
    return t


def fig_runtime(t: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.scatter(t.length, t.wall_s / 60, s=20, color=BLUE["related"], edgecolor="white", lw=0.5,
               label="total per target (3 seeds)", zorder=3)
    ax.scatter(t.length, t.gpu_s / 60, s=14, color=MUTED, edgecolor="white", lw=0.5,
               label="of which GPU inference", zorder=2)
    ax.set_xlim(0, 510)
    ax.set_ylim(0, 10.5)
    ax.set_xlabel("target length (nt)")
    ax.set_ylabel("minutes")
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.set_title(f"AF3 takes ~1 min per target under 75 nt and up to 10 min near 500 nt "
                 f"({t.wall_s.sum() / 3600:.1f} h in total)", loc="left", fontsize=11, color=INK)
    fig.savefig(FIG / "af3_runtime.png")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rescore", action="store_true")
    ap.add_argument("--usalign", help="US-align executable (default: from config)")
    a = ap.parse_args()
    cfg = load_config()
    if a.usalign:
        cfg["tools"]["usalign"] = a.usalign
    FIG.mkdir(parents=True, exist_ok=True)
    d = table(cfg, a.rescore)
    for f in (fig_similarity_hist, fig_by_group, fig_vs_nearest, fig_confidence):
        f(d)
    summary(d)
    fig_runtime(runtime(d))


if __name__ == "__main__":
    main()
