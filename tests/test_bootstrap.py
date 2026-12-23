import numpy as np

from rnadata.bootstrap import cluster_bootstrap


def test_interval_contains_the_estimate_and_is_reproducible():
    v = np.random.default_rng(0).uniform(0, 1, 60)
    c = [f"s{i // 3}" for i in range(60)]
    lo, hi = cluster_bootstrap(v, c, n_boot=500)
    assert lo < np.median(v) < hi
    assert (lo, hi) == cluster_bootstrap(v, c, n_boot=500)


def test_clusters_widen_the_interval_when_targets_are_copies():
    v = np.repeat(np.random.default_rng(1).uniform(0, 1, 10), 6)       # 10 clusters of 6 copies
    own = cluster_bootstrap(v, [f"t{i}" for i in range(60)], stat=np.mean, n_boot=500)
    clu = cluster_bootstrap(v, [f"c{i // 6}" for i in range(60)], stat=np.mean, n_boot=500)
    assert clu[1] - clu[0] > own[1] - own[0]


def test_missing_cluster_is_its_own_cluster_and_empty_input_gives_nan():
    lo, hi = cluster_bootstrap([0.2, 0.4, 0.6], [None, np.nan, "a"], stat=np.mean, n_boot=200)
    assert 0.2 <= lo <= hi <= 0.6
    assert np.isnan(cluster_bootstrap([], [])[0])
