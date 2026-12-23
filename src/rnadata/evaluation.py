"""Tables behind evaluation/model_analysis.py and evaluation/compare_models.py.

Inputs, all in results/ (in git), written by `rnadata score` and `rnadata model-collect` /
`af3-collect`:
    <model>/scores.tsv                     accuracy, confidence and similarity per target
    af3/af3_runs.tsv, <model>/<model>_runs.tsv   runtime, peak GPU memory and status per run

Each model is judged on its own targets (new_to_model) and its similarity is measured against its
own training cutoff, so the per-model numbers are not computed on the same targets. Head-to-head
comparisons use only targets judged for both models (pairwise) or for all of them (shared).
"""
from __future__ import annotations

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from .bootstrap import N_BOOT, cluster_bootstrap
from .scoring import GOOD_FOLD, GROUPS, RESULTS

ALL_MODELS = ("af3", "boltz2", "chai1", "protenix", "openfold3")
NAMES = {"af3": "AF3", "boltz2": "Boltz-2", "chai1": "Chai-1", "protenix": "Protenix",
         "openfold3": "OpenFold3"}
STATUS_ORDER = ["ok", "error", "timeout", "oom"]      # worst last
PAIR_COLUMNS = ["model_a", "model_b", "shared", "median_tm_a", "median_tm_b", "right_fold_a",
                "right_fold_b", "a_better", "b_better", "wilcoxon_p", "mean_diff", "mean_diff_lo",
                "mean_diff_hi", "median_diff", "median_diff_lo", "median_diff_hi"]
RUN_COLUMNS = ["target_id", "wall_s", "gpu_s", "peak_mib", "status", "n_units", "retried",
               "first_in_job", "gpu_model"]


def read_scores(model: str, results: Path = RESULTS) -> pd.DataFrame | None:
    p = results / model / "scores.tsv"
    if not p.exists():
        return None
    return pd.read_csv(p, sep="\t", dtype={"target_id": str, "clu90": str, "cutoff": str})


def judged(scores: pd.DataFrame) -> pd.DataFrame:
    """The targets the model is evaluated on (Option A)."""
    return scores[scores["new_to_model"].astype(bool)].reset_index(drop=True)


def _worst(statuses: pd.Series) -> str:
    known = [s for s in statuses if s in STATUS_ORDER]
    return max(known, key=STATUS_ORDER.index) if known else "unknown"


def runs_per_target(model: str, results: Path = RESULTS) -> pd.DataFrame:
    """One row per target from the run log: wall time of all its seeds, GPU inference time (AF3
    only), peak GPU memory, final status (worst over its units), whether any unit needed a retry,
    and whether it was the first unit of a job (includes one-off start-up/compilation)."""
    if model == "af3":
        p = results / "af3" / "af3_runs.tsv"
    else:
        p = results / model / f"{model}_runs.tsv"
    if not p.exists():
        return pd.DataFrame(columns=RUN_COLUMNS)
    r = pd.read_csv(p, sep="\t", dtype={"target_id": str})
    g = r.groupby("target_id")
    if model == "af3":   # one row per seed, all with the target's total wall time
        out = g.agg(wall_s=("wall_s", "first"), gpu_s=("t_inference_s", "sum"))
        out["n_units"] = 1
    else:                # one row per work unit (a seed, or all seeds)
        out = g.agg(wall_s=("wall_s", "sum"), n_units=("unit", "size"))
        out["gpu_s"] = np.nan
    out["peak_mib"] = g["peak_gpu_mem_mib"].max()
    out["status"] = g["status"].agg(_worst)
    out["retried"] = g["attempt"].agg(lambda x: bool((x > 1).any()))
    out["first_in_job"] = g["first_in_job"].agg(lambda x: bool(x.astype(bool).any()))
    out["gpu_model"] = g["gpu_model"].first()
    return out.reset_index()[RUN_COLUMNS]


def _spearman(x: pd.Series, y: pd.Series) -> float:
    from scipy.stats import spearmanr
    ok = x.notna() & y.notna()
    return float(spearmanr(x[ok], y[ok]).statistic) if ok.sum() >= 5 else np.nan


def model_summary(model: str, scores: pd.DataFrame, runs: pd.DataFrame) -> dict:
    """One row of results/comparison/summary.tsv: accuracy on the judged targets, by similarity
    group, confidence, and runtime / GPU memory / errors over every target run."""
    j = judged(scores)
    row = {"model": model, "cutoff": j["cutoff"].dropna().iloc[0] if j["cutoff"].notna().any() else None,
           "judged": len(j), "median_tm": j["tm"].median(),
           "right_fold": int(j["right_fold"].sum()),
           "right_fold_pct": round(100 * j["right_fold"].mean(), 1) if len(j) else np.nan,
           "beats_nearest": int(j["beats_nearest"].fillna(False).astype(bool).sum()),
           "rho_max_tm_tm": _spearman(j["max_tm"], j["tm"]),
           "median_ptm": j["ptm"].median(), "rho_ptm_tm": _spearman(j["ptm"], j["tm"]),
           "no_similarity": int(j["max_tm"].isna().sum())}
    for _, _, g in GROUPS:
        s = j[j["similarity_group"] == g]
        row[f"{g}_n"], row[f"{g}_median_tm"] = len(s), s["tm"].median()
        row[f"{g}_right_fold"] = int(s["right_fold"].sum())
    warm = runs[~runs["first_in_job"].astype(bool)] if len(runs) else runs
    row.update({
        "targets_run": len(runs),
        "total_wall_h": round(runs["wall_s"].sum() / 3600, 2) if len(runs) else np.nan,
        "median_wall_s": runs["wall_s"].median(), "max_wall_s": runs["wall_s"].max(),
        "peak_gpu_mib": runs["peak_mib"].max(),
        "peak_gpu_mib_after_warmup": warm["peak_mib"].max() if len(warm) else np.nan,
        "failed": int((runs["status"] != "ok").sum()) if len(runs) else 0,
        "oom": int((runs["status"] == "oom").sum()) if len(runs) else 0,
        "timeout": int((runs["status"] == "timeout").sum()) if len(runs) else 0,
        "error": int((runs["status"] == "error").sum()) if len(runs) else 0,
        "retried": int(runs["retried"].sum()) if len(runs) else 0,
        "gpu": ", ".join(sorted(runs["gpu_model"].dropna().astype(str).unique())) if len(runs) else "",
    })
    return row


def pairwise(scores: dict[str, pd.DataFrame], n_boot: int = N_BOOT) -> pd.DataFrame:
    """For every pair of models: the targets judged for both, each model's median TM and right
    folds on them, how often each is more accurate, a paired Wilcoxon test (n >= 5), and a
    bootstrap interval (resampling 90% sequence clusters) of the paired TM difference a - b, as
    mean and as median."""
    from scipy.stats import wilcoxon
    rows = []
    for a, b in combinations(scores, 2):
        ja = judged(scores[a]).set_index("target_id")
        jb = judged(scores[b]).set_index("target_id")
        both = ja.index.intersection(jb.index)
        x, y = ja.loc[both, "tm"], jb.loc[both, "tm"]
        diff = x - y
        p = float(wilcoxon(x, y).pvalue) if len(both) >= 5 and (diff != 0).any() else np.nan
        clu = ja.loc[both, "clu90"].tolist()
        m_lo, m_hi = cluster_bootstrap(diff, clu, np.mean, n_boot)
        d_lo, d_hi = cluster_bootstrap(diff, clu, np.median, n_boot)
        rows.append({"model_a": a, "model_b": b, "shared": len(both),
                     "median_tm_a": x.median(), "median_tm_b": y.median(),
                     "right_fold_a": int((x >= GOOD_FOLD).sum()), "right_fold_b": int((y >= GOOD_FOLD).sum()),
                     "a_better": int((diff > 0).sum()), "b_better": int((diff < 0).sum()),
                     "wilcoxon_p": p,
                     "mean_diff": diff.mean(), "mean_diff_lo": m_lo, "mean_diff_hi": m_hi,
                     "median_diff": diff.median(), "median_diff_lo": d_lo, "median_diff_hi": d_hi})
    return pd.DataFrame(rows, columns=PAIR_COLUMNS)


def shared_targets(scores: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """TM-score of every model on the targets judged for all of them (one column per model)."""
    cols = {m: judged(s).set_index("target_id")["tm"] for m, s in scores.items()}
    wide = pd.DataFrame(cols).dropna()
    return wide.rename_axis("target_id").reset_index()
