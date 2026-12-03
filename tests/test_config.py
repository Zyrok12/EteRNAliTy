from datetime import date
from pathlib import Path

from rnadata.config import cache_dir, load_config, primary_cutoff


def test_primary_cutoff_is_fixed_at_boltz2_date():
    cfg = load_config()
    assert primary_cutoff(cfg) == date(2023, 6, 1)   # not moved by OpenFold3's later cutoff
    assert cfg["cutoffs"]["openfold3"]["date"] == date(2025, 6, 30)


def test_cache_dir_env_override(monkeypatch, tmp_path):
    target = tmp_path / "cache"
    monkeypatch.setenv("RNA_CACHE", str(target))
    d = cache_dir(load_config())
    assert d == target
    assert d.is_dir()


def test_cache_dir_expands_home(monkeypatch):
    monkeypatch.delenv("RNA_CACHE", raising=False)
    d = cache_dir({"cache_dir": "~/rnadata_test_cache_xyz"})
    try:
        assert d == Path.home() / "rnadata_test_cache_xyz" and d.is_dir()
    finally:
        d.rmdir()


def test_default_cache_dir_is_portable():
    assert load_config()["cache_dir"].startswith("~")
