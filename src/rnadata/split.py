"""Stage 3: date split (test / reference / grey) and context tag, from metadata only."""
from __future__ import annotations

from datetime import date

import pandas as pd

from .config import model_cutoffs, primary_cutoff


def assign_split(deposit: str, release: str, cutoff: date) -> str:
    """Primary rule (spec §4.2): test = deposited on/after cutoff; reference = released before;
    grey = deposited before but released on/after (release-rule sensitivity set only)."""
    c = cutoff.isoformat()
    if deposit and deposit >= c:
        return "test"
    if release and release < c:
        return "reference"
    return "grey"


def assign_context(row: dict) -> str:
    if row.get("n_protein_entities", 0) > 0:
        return "protein_rna"
    if row.get("n_dna_entities", 0) > 0 or row.get("n_hybrid_entities", 0) > 0:
        return "with_dna"
    if row.get("n_rna_entities", 0) >= 2:
        return "rna_rna"
    if row.get("n_chains_entity", 1) > 1:
        return "rna_homomer"
    return "rna_monomer"


def annotate(df: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    df = df.copy()
    cut = primary_cutoff(cfg)
    df["split"] = [assign_split(d, r, cut) for d, r in zip(df["deposit_date"], df["release_date"])]
    df["context"] = [assign_context(r) for r in df.to_dict("records")]
    # Informational only, deposition rule (frozen with the stage 8 export). Models are judged by
    # release date since 2026-12-11: see new_to_model in rnadata.targets / scores.tsv.
    for model, mdate in model_cutoffs(cfg).items():
        df[f"post_cutoff_{model}"] = df["deposit_date"].fillna("") >= mdate.isoformat()
    return df
