from datetime import date
from pathlib import Path

from rnadata.config import cache_dir, load_config, primary_cutoff


def test_primary_cutoff_is_latest():
    cfg = load_config()
    assert primary_cutoff(cfg) == date(2023, 6, 1)


def test_cache_dir_env_override(monkeypatch, tmp_path):
    target = tmp_path / "cache"
    monkeypatch.setenv("RNA_CACHE", str(target))
    d = cache_dir(load_config())
    assert d == target
    assert d.is_dir()
