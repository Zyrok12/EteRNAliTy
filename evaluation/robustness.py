"""Accuracy against both similarity axes with bootstrap intervals, and breakdowns of the judged targets.

    python -m rnadata score <model> ...                    # on MyDocker (US-align)
    python evaluation/base_pairs.py <model> ...            # INF and pseudoknots
    python evaluation/lddt.py <model> ...                  # lDDT
    python evaluation/robustness.py [<model> ...]          # default: every model with results

Every model is judged on its own targets (new_to_model) and measured against the structures
released before its own cutoff, as in evaluation/model_analysis.py. Writes to results/comparison/:
    similarity_curves.tsv    median TM per bin of max_seqid (MMseqs2 sequence identity) and of
                             max_tm (TM-score to the most similar earlier structure), with 95%
                             intervals; similarity_curves.png shows both curves for every model
    breakdowns.tsv           the same statistics by length, Rfam family and type, pseudoknot, context,
                             experimental method, target set, cutoff rule (deposited vs released after
                             the cutoff) and resolution filter
                             ("pseudoknot recovery": of the targets whose native has a pseudoknot, the share
                             where the prediction also has one, and the median share of its pairs formed)
    factor_tests.tsv         one test per breakdown (Mann-Whitney for two levels, Kruskal-Wallis else)
and results/<model>/figures/<model>_similarity_curves.png.

It also runs the brief's own primary analysis (primary_set): the MVP monomers deposited on or after
the primary cutoff (2023-06-01), the same targets for AF3, Boltz-2 and Chai-1, with similarity
measured against structures released before that date for all three (so, unlike the rest, not
against each model's own cutoff). Writes primary_set_curves.tsv/.png and primary_set_pairwise.tsv.

Intervals are percentile bootstrap intervals that resample 90% sequence clusters (rnadata.bootstrap),
because near-identical targets are not independent. A bin with fewer than MIN_CI targets gets no
interval. The curves and tests describe association with similarity, not memorisation: the training
data of every model is only partly documented.
"""
from __future__ import annotations

import argparse
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.stats import kruskal, mannwhitneyu  # noqa: E402

from rnadata.bootstrap import cluster_bootstrap  # noqa: E402
from rnadata.evaluation import ALL_MODELS, NAMES, judged, read_scores  # noqa: E402
from rnadata.scoring import GOOD_FOLD, GROUPS, RESULTS  # noqa: E402

INK, INK2, GRID, MUTED = "#0b0b0b", "#52514e", "#e6e5e0", "#b4b3ab"
BLUE = "#2a78d6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight"})
MIN_CI = 5          # fewest targets in a bin for an interval
MIN_TEST = 3        # fewest targets in a level for a test
SEQID_BINS = [("no hit", None), ("0–0.3", (1e-9, 0.3)), ("0.3–0.5", (0.3, 0.5)), ("0.5–0.7", (0.5, 0.7)),
              ("0.7–0.9", (0.7, 0.9)), ("≥0.9", (0.9, 1.01))]
TM_BINS = [("<0.35", (0.0, 0.35)), ("0.35–0.45", (0.35, 0.45)), ("0.45–0.55", (0.45, 0.55)),
           ("0.55–0.7", (0.55, 0.7)), ("0.7–0.85", (0.7, 0.85)), ("≥0.85", (0.85, 1.01))]
LENGTH_BINS = [("20–40", 20, 40), ("41–80", 41, 80), ("81–150", 81, 150), ("151–300", 151, 300),
               ("301–500", 301, 500)]
MIN_FAMILY = 3      # families with fewer judged targets are pooled


def rfam_group(acc, rfam_type) -> str:
    """Coarse Rfam family type (Rfam's own 'type' field, results/rfam_types.tsv)."""
    if acc is None or pd.isna(acc) or acc == "none":
        return "no Rfam family"
    t = str(rfam_type)
    for key, label in (("riboswitch", "riboswitch"), ("Intron", "intron"), ("ribozyme", "ribozyme"),
                       ("tRNA", "tRNA")):
        if key in t:
            return label
    return "other cis-regulatory" if t.startswith("Cis-reg") else "other ncRNA gene"


def load(model: str) -> pd.DataFrame | None:
    """The model's judged targets with lDDT, INF/pseudoknot columns, dates, resolution and Rfam."""
    scores = read_scores(model)
    if scores is None:
        return None
    d = judged(scores)
    d = d[d.max_tm.notna()].copy()
    for name in ("lddt", "base_pairs"):
        p = RESULTS / model / f"{name}.tsv"
        if p.exists():
            d = d.merge(pd.read_csv(p, sep="\t", dtype={"target_id": str}), on="target_id", how="left")
    t = pd.concat([pd.read_csv(RESULTS / f"targets_{s}.tsv", sep="\t") for s in ("mvp", "extended")])
    t["target_id"] = t.pdb_id + "_" + t.label_asym_id
    d = d.merge(t[["target_id", "deposit_date", "release_date", "resolution", "method", "rfam_acc",
                   "rfam_id"]], on="target_id", how="left")
    types = pd.read_csv(RESULTS / "rfam_types.tsv", sep="\t")
    d = d.merge(types[["rfam_acc", "rfam_type"]], on="rfam_acc", how="left")
    d["rfam_group"] = [rfam_group(a, t) for a, t in zip(d.rfam_acc, d.rfam_type)]
    d["deposited_after_cutoff"] = d.deposit_date >= d.cutoff
    return d


def stats(d: pd.DataFrame) -> dict:
    """Median TM and share of right folds with cluster-bootstrap intervals, plus median lDDT/INF."""
    n = len(d)
    row = {"n": n, "clusters": d.clu90.nunique(), "median_tm": d.tm.median() if n else np.nan,
           "tm_lo": np.nan, "tm_hi": np.nan, "right_fold": int((d.tm > GOOD_FOLD).sum()),
           "frac_right": float((d.tm > GOOD_FOLD).mean()) if n else np.nan, "frac_lo": np.nan,
           "frac_hi": np.nan}
    if n >= MIN_CI:
        row["tm_lo"], row["tm_hi"] = cluster_bootstrap(d.tm, d.clu90, np.median)
        row["frac_lo"], row["frac_hi"] = cluster_bootstrap((d.tm > GOOD_FOLD).astype(float), d.clu90, np.mean)
    for col in ("lddt_all", "inf_wc", "inf_nwc"):
        row[f"median_{col}"] = d[col].median() if col in d and n else np.nan
    return row


def curves(d: pd.DataFrame, model: str) -> list[dict]:
    rows = []
    for axis, bins, col in (("max_seqid", SEQID_BINS, d.max_seqid), ("max_tm", TM_BINS, d.max_tm)):
        for label, rng in bins:
            sel = (col == 0) if rng is None else (col >= rng[0]) & (col < rng[1])
            rows.append({"model": model, "axis": axis, "bin": label, **stats(d[sel])})
    for lo, hi, g in GROUPS:
        rows.append({"model": model, "axis": "max_tm_group", "bin": g,
                     **stats(d[(d.max_tm >= lo) & (d.max_tm < hi)])})
    return rows


def breakdowns(d: pd.DataFrame, model: str) -> tuple[list[dict], list[dict]]:
    """Rows of breakdowns.tsv and the tests of factor_tests.tsv for one model."""
    rows, tests = [], []

    def add(factor, levels):          # levels: {label: boolean mask}, may overlap (resolution)
        for label, mask in levels.items():
            rows.append({"model": model, "factor": factor, "level": label, **stats(d[mask])})

    def test(factor, levels):         # non-overlapping levels only
        groups = [d.tm[m].to_numpy() for m in levels.values() if m.sum() >= MIN_TEST]
        if len(groups) < 2:
            return
        if len(groups) == 2:
            name, p = "Mann-Whitney", mannwhitneyu(*groups).pvalue
        else:
            name, p = "Kruskal-Wallis", kruskal(*groups).pvalue
        tests.append({"model": model, "factor": factor, "test": name, "levels_tested": len(groups),
                      "p": p})

    rows.append({"model": model, "factor": "all", "level": "all judged targets", **stats(d)})
    plain = {
        "length (nt)": {lab: (d.length >= lo) & (d.length <= hi) for lab, lo, hi in LENGTH_BINS},
        "rfam_type": {g: d.rfam_group == g for g in sorted(d.rfam_group.unique())},
        "context": {c: d.context == c for c in sorted(d.context.dropna().unique())},
        "method": {m: d.method == m for m in sorted(d.method.dropna().unique())},
        "target_set": {s: d.target_set == s for s in sorted(d.target_set.dropna().unique())},
        "cutoff_rule": {"deposited on/after cutoff (deposition rule)": d.deposited_after_cutoff,
                        "deposited before, released on/after cutoff (release rule only)": ~d.deposited_after_cutoff},
    }
    if "pk_native" in d:
        plain["pseudoknot in native"] = {"no pseudoknot": d.pk_native == False,       # noqa: E712
                                         "pseudoknot": d.pk_native == True}           # noqa: E712
    for factor, levels in plain.items():
        add(factor, levels)
        test(factor, levels)
    # Rfam families with enough judged targets
    counts = d[d.rfam_group != "no Rfam family"].rfam_id.value_counts()
    fam = {f"{f} ({d.rfam_group[d.rfam_id == f].iloc[0]})": d.rfam_id == f for f in counts[counts >= MIN_FAMILY].index}
    add("rfam_family", fam)
    # resolution filter sensitivity: cumulative, the primary filter is <= 4 A
    add("resolution filter (A)", {f"<= {r}": d.resolution <= r for r in (4.0, 3.5, 3.0, 2.5)})
    test("resolution (<= 3 vs > 3 A)", {"<=3": d.resolution <= 3.0, ">3": d.resolution > 3.0})
    # pseudoknot recovery among the targets whose native has one
    if "pk_native" in d and (d.pk_native == True).any():                              # noqa: E712
        k = d[d.pk_native == True]                                                    # noqa: E712
        rows.append({"model": model, "factor": "pseudoknot recovery", "level": "native has a pseudoknot",
                     "n": len(k), "clusters": k.clu90.nunique(), "median_tm": k.tm.median(),
                     "pk_pred_share": float(k.pk_pred.mean()), "median_pk_recall": k.pk_recall.median()})
    return rows, tests


def fig_curves(df: pd.DataFrame, models: list[str], out,
               title="Median TM-score by similarity to structures before each model's own cutoff") -> None:
    fig, axes = plt.subplots(2, len(models), figsize=(2.9 * len(models) + 0.6, 6.0), sharey=True,
                             squeeze=False)
    for c, m in enumerate(models):
        for r, (axis, bins, xlabel) in enumerate((
                ("max_seqid", SEQID_BINS, "max sequence identity to an earlier chain"),
                ("max_tm", TM_BINS, "max TM-score to an earlier structure"))):
            ax = axes[r][c]
            s = df[(df.model == m) & (df.axis == axis)].reset_index(drop=True)
            x = np.arange(len(s))
            ok = s.tm_lo.notna()
            ax.errorbar(x[ok], s.median_tm[ok], yerr=[s.median_tm[ok] - s.tm_lo[ok], s.tm_hi[ok] - s.median_tm[ok]],
                        fmt="o", color=BLUE, ecolor=BLUE, capsize=2.5, ms=5, lw=1.2, zorder=3)
            ax.scatter(x[~ok], s.median_tm[~ok], s=24, facecolor="white", edgecolor=MUTED, zorder=3)
            ax.axhline(GOOD_FOLD, color=INK2, lw=0.8, ls=(0, (4, 3)))
            ax.set_xticks(x, [f"{b}\nn={n}" for b, n in zip(s.bin, s.n)], fontsize=6.5)
            ax.set_xlim(-0.5, len(s) - 0.5)
            ax.set_ylim(0, 1)
            ax.set_xlabel(xlabel, fontsize=7.5)
            ax.grid(axis="y", color=GRID, lw=0.7)
            ax.set_axisbelow(True)
            if r == 0:
                ax.set_title(NAMES[m], loc="left", fontsize=10, color=INK)
            if c == 0:
                ax.set_ylabel("median TM-score vs native")
    fig.suptitle(f"{title} (95% bootstrap interval; hollow = fewer than 5 targets, no interval)", x=0.01,
                 ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def primary_set(out) -> None:
    """The brief's primary analysis: MVP monomers deposited on/after the primary cutoff, the same
    targets for AF3, Boltz-2 and Chai-1 (the models with predictions for all 118 MVP targets),
    similarity against structures released before that cutoff (Boltz-2's similarity columns)."""
    from rnadata.config import load_config, primary_cutoff
    from rnadata.evaluation import pairwise
    cutoff = primary_cutoff(load_config()).isoformat()
    ref = read_scores("boltz2").set_index("target_id")
    t = pd.concat([pd.read_csv(RESULTS / f"targets_{s}.tsv", sep="\t") for s in ("mvp", "extended")])
    t["target_id"] = t.pdb_id + "_" + t.label_asym_id
    t = t.set_index("target_id")
    ids = [i for i in ref.index if ref.loc[i, "target_set"] == "mvp" and t.loc[i, "context"] == "rna_monomer"
           and t.loc[i, "deposit_date"] >= cutoff]
    models = [m for m in ("af3", "boltz2", "chai1")]
    scores, rows = {}, []
    for m in models:
        s = read_scores(m).set_index("target_id").loc[ids].copy()
        for c in ("cutoff", "max_seqid", "max_tm", "max_tm_ref", "similarity_group"):
            s[c] = ref.loc[ids, c]
        s["new_to_model"] = True
        scores[m] = s.reset_index()
        rows += curves(scores[m], m)
    cur = pd.DataFrame(rows)
    cur.round(4).to_csv(out / "primary_set_curves.tsv", sep="\t", index=False, lineterminator="\n")
    pairwise(scores).round(4).to_csv(out / "primary_set_pairwise.tsv", sep="\t", index=False, lineterminator="\n")
    fig_curves(cur, models, out / "primary_set_curves.png",
               f"Primary set: {len(ids)} monomers deposited on/after {cutoff}; similarity to structures before it")
    print(f"primary set: {len(ids)} targets, {scores['boltz2'].clu90.nunique()} clusters")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("models", nargs="*", help="default: every model with a scores.tsv")
    models = ap.parse_args().models or list(ALL_MODELS)
    data = {m: d for m in models if (d := load(m)) is not None}
    if not data:
        sys.exit("no results/<model>/scores.tsv yet")
    curve_rows, break_rows, test_rows = [], [], []
    for m, d in data.items():
        for need in ("lddt", "base_pairs"):
            if not (RESULTS / m / f"{need}.tsv").exists():
                print(f"WARNING: results/{m}/{need}.tsv missing (python evaluation/{need}.py {m})")
        curve_rows += curves(d, m)
        b, t = breakdowns(d, m)
        break_rows += b
        test_rows += t
        print(f"{NAMES[m]}: {len(d)} judged targets done")
    out = RESULTS / "comparison"
    out.mkdir(parents=True, exist_ok=True)
    cur = pd.DataFrame(curve_rows)
    for df, name in ((cur, "similarity_curves"), (pd.DataFrame(break_rows), "breakdowns"),
                     (pd.DataFrame(test_rows), "factor_tests")):
        df.round(4).to_csv(out / f"{name}.tsv", sep="\t", index=False, lineterminator="\n")
    fig_curves(cur, list(data), out / "similarity_curves.png")
    primary_set(out)
    for m in data:
        (RESULTS / m / "figures").mkdir(parents=True, exist_ok=True)
        fig_curves(cur, [m], RESULTS / m / "figures" / f"{m}_similarity_curves.png")
    print(f"-> {out}")


if __name__ == "__main__":
    main()
