"""Stage 2: batch metadata from RCSB GraphQL, cached as JSONL, flattened to one row per RNA chain."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import requests

from .config import cache_dir
from .rcsb import GRAPHQL_URL

GRAPHQL_QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    struct { title }
    rcsb_accession_info { deposit_date initial_release_date }
    rcsb_entry_info {
      resolution_combined experimental_method polymer_entity_count
      polymer_entity_count_RNA polymer_entity_count_DNA polymer_entity_count_protein
      polymer_entity_count_nucleic_acid_hybrid
    }
    polymer_entities {
      rcsb_polymer_entity_container_identifiers { entity_id }
      entity_poly {
        rcsb_entity_polymer_type rcsb_sample_sequence_length
        pdbx_seq_one_letter_code pdbx_seq_one_letter_code_can rcsb_non_std_monomers
      }
      rcsb_entity_source_organism { scientific_name }
      polymer_entity_instances {
        rcsb_polymer_entity_instance_container_identifiers { asym_id auth_asym_id }
      }
    }
    nonpolymer_entities { nonpolymer_comp { chem_comp { id } } }
  }
}
"""

NA_TYPES = {"RNA", "NA-hybrid"}
RAW_NAME = "raw_metadata.jsonl"


def _done_ids(out: Path) -> set[str]:
    if not out.exists():
        return set()
    with open(out, encoding="utf-8") as fh:
        return {json.loads(line)["rcsb_id"] for line in fh if line.strip()}


def fetch_metadata(entry_ids: list[str], out: Path, sess: requests.Session,
                   batch: int = 100) -> Path:
    """Append GraphQL records for entry_ids to `out`, skipping IDs already present (resumable)."""
    todo = sorted(set(entry_ids) - _done_ids(out))
    for i in range(0, len(todo), batch):
        ids = todo[i:i + batch]
        r = sess.post(GRAPHQL_URL, json={"query": GRAPHQL_QUERY, "variables": {"ids": ids}},
                      timeout=120)
        r.raise_for_status()
        payload = r.json()
        if payload.get("errors") and not payload.get("data"):
            raise RuntimeError(f"GraphQL error: {payload['errors'][:1]}")
        entries = (payload.get("data") or {}).get("entries") or []
        with open(out, "a", encoding="utf-8") as fh:   # one batch = one append, line-atomic
            fh.write("".join(json.dumps(e) + "\n" for e in entries if e))
    return out


def _date(value: str | None) -> str | None:
    return value[:10] if value else None


def flatten_entry(entry: dict) -> list[dict]:
    """One row per RNA / NA-hybrid chain (polymer entity instance)."""
    info = entry.get("rcsb_entry_info") or {}
    acc = entry.get("rcsb_accession_info") or {}
    res = info.get("resolution_combined")
    ligands = sorted({(n.get("nonpolymer_comp") or {}).get("chem_comp", {}).get("id")
                      for n in (entry.get("nonpolymer_entities") or [])} - {None})
    base = {
        "pdb_id": entry["rcsb_id"],
        "deposit_date": _date(acc.get("deposit_date")),
        "release_date": _date(acc.get("initial_release_date")),
        "method": info.get("experimental_method"),
        "resolution": float(res[0]) if res else None,
        "title": (entry.get("struct") or {}).get("title"),
        "n_polymer_entities": info.get("polymer_entity_count") or 0,
        "n_rna_entities": info.get("polymer_entity_count_RNA") or 0,
        "n_protein_entities": info.get("polymer_entity_count_protein") or 0,
        "n_dna_entities": info.get("polymer_entity_count_DNA") or 0,
        "n_hybrid_entities": info.get("polymer_entity_count_nucleic_acid_hybrid") or 0,
        "ligands": ";".join(ligands),
    }
    rows = []
    for ent in entry.get("polymer_entities") or []:
        poly = ent.get("entity_poly") or {}
        ptype = poly.get("rcsb_entity_polymer_type")
        if ptype not in NA_TYPES:
            continue
        can = (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "")
        raw = (poly.get("pdbx_seq_one_letter_code") or "").replace("\n", "")
        orgs = ent.get("rcsb_entity_source_organism") or []
        instances = ent.get("polymer_entity_instances") or []
        for inst in instances:
            ids = inst.get("rcsb_polymer_entity_instance_container_identifiers") or {}
            rows.append({
                **base,
                "entity_id": ent["rcsb_polymer_entity_container_identifiers"]["entity_id"],
                "label_asym_id": ids.get("asym_id"),
                "auth_asym_id": ids.get("auth_asym_id"),
                "polymer_type": ptype,
                "organism": ";".join(sorted({o.get("scientific_name") or "" for o in orgs} - {""})),
                "seqres_seq": can,
                "length": poly.get("rcsb_sample_sequence_length") or len(can),
                "n_unknown": sum(can.count(c) for c in "NX"),
                "n_modified": raw.count("("),
                "modified_list": ";".join(poly.get("rcsb_non_std_monomers") or []),
                "n_chains_entity": len(instances),
            })
    return rows


def load_chains(cfg: dict) -> pd.DataFrame:
    path = cache_dir(cfg) / RAW_NAME
    rows: list[dict] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                rows.extend(flatten_entry(json.loads(line)))
    df = pd.DataFrame(rows)
    return df.drop_duplicates(subset=["pdb_id", "label_asym_id"]).reset_index(drop=True)
