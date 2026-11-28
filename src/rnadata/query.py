"""Stage 1: broad candidate query (every RNA / NA-hybrid polymer entity) via the RCSB Search API.

The query is deliberately broad, with no resolution, length or date filter, so that every
rule is applied locally and each excluded chain gets a logged reason.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import requests

from .config import cache_dir
from .rcsb import SEARCH_URL

CANDIDATES_NAME = "candidates.json"


def build_entity_query() -> dict:
    return {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "entity_poly.rcsb_entity_polymer_type",
                "operator": "in",
                "value": ["RNA", "NA-hybrid"],
            },
        },
        "return_type": "polymer_entity",
        "request_options": {"return_all_hits": True, "results_verbosity": "compact"},
    }


def search_entity_ids(sess: requests.Session) -> list[str]:
    r = sess.post(SEARCH_URL, json=build_entity_query(), timeout=300)
    r.raise_for_status()
    hits = r.json().get("result_set", [])
    return sorted(h if isinstance(h, str) else h["identifier"] for h in hits)


def entry_ids(entity_ids: list[str]) -> list[str]:
    """'1EHZ_1' -> '1EHZ', deduplicated and sorted."""
    return sorted({e.split("_")[0] for e in entity_ids})


def run_query(cfg: dict, sess: requests.Session) -> Path:
    ids = search_entity_ids(sess)
    out = cache_dir(cfg) / CANDIDATES_NAME
    out.write_text(json.dumps({
        "query": build_entity_query(),
        "timestamp": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "n_entities": len(ids),
        "entity_ids": ids,
    }), encoding="utf-8")
    return out


def load_entry_ids(cfg: dict) -> list[str]:
    data = json.loads((cache_dir(cfg) / CANDIDATES_NAME).read_text(encoding="utf-8"))
    return entry_ids(data["entity_ids"])
