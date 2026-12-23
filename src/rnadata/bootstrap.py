"""Bootstrap confidence intervals that resample whole 90% sequence clusters.

Many targets are near-copies of each other (11 group I intron chains, 6 mascRNA/menRNA, 5 raiA, ...),
so resampling single targets would give intervals that are too narrow. Each resample draws
clusters (stage 6, `clu90`) with replacement and keeps every target of a drawn cluster. A target
without a cluster counts as a cluster of its own. Percentile interval, fixed seed, so the numbers
reproduce.
"""
from __future__ import annotations

import numpy as np

N_BOOT = 5000
SEED = 1


def cluster_bootstrap(values, clusters, stat=np.median, n_boot: int = N_BOOT, seed: int = SEED,
                      alpha: float = 0.05) -> tuple[float, float]:
    """(low, high) percentile interval of stat(values) over cluster resamples."""
    v = np.asarray(values, dtype=float)
    if not len(v):
        return (np.nan, np.nan)
    c = np.asarray([f"_{i}" if x is None or x != x else str(x) for i, x in enumerate(clusters)])
    groups = [v[c == u] for u in np.unique(c)]
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, len(groups), size=(n_boot, len(groups)))
    stats = np.array([stat(np.concatenate([groups[g] for g in row])) for row in draws])
    lo, hi = np.percentile(stats, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(lo), float(hi)
