"""Load the frozen protocol config and resolve the data cache location."""
from __future__ import annotations

import os
from datetime import date
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "config" / "dataset.yaml"


def load_config(path: str | Path = DEFAULT_CONFIG) -> dict:
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def frozen_targets(cfg: dict) -> list[str] | None:
    """Frozen MVP target IDs (PDB_chain) from the file named by `mvp_targets`, or None if unset."""
    p = cfg.get("mvp_targets")
    if not p:
        return None
    path = Path(p) if Path(p).is_absolute() else REPO_ROOT / p
    lines = (line.strip() for line in path.read_text(encoding="utf-8").splitlines())
    return [line for line in lines if line and not line.startswith("#")]


def model_cutoffs(cfg: dict) -> dict[str, date]:
    """Known (non-null) training cutoffs per model."""
    return {m: v["date"] for m, v in cfg["cutoffs"].items() if v.get("date")}


def primary_cutoff(cfg: dict) -> date:
    value = cfg.get("primary_cutoff", "latest")
    if value == "latest":
        return max(model_cutoffs(cfg).values())
    return value if isinstance(value, date) else date.fromisoformat(str(value))


def cache_dir(cfg: dict) -> Path:
    """Data cache outside Dropbox; RNA_CACHE overrides the config. Created if missing."""
    d = Path(os.environ.get("RNA_CACHE") or cfg["cache_dir"]).expanduser()
    d.mkdir(parents=True, exist_ok=True)
    return d
