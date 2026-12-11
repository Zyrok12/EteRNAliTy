"""Similarity of each MVP target to what a given model could have trained on (Option A).

For a model with training cutoff C:
  new to the model = MVP targets released on/after C (the cutoffs are PDB release dates),
                     plus the model's extended targets (src/rnadata/targets.py); only these are
                     scored for that model
  references       = RNA chains released before C, by the reference rules (not NA-hybrid,
                     >= reference.length_min nt), whatever their split in the main dataset
max_seqid (seqident.py, every reference) and max_tm (US-align, one reference per 90 % cluster) are
defined as in stage 7. The primary cutoff (2023-06-01) IS stage 7, so its values are copied.

Reusing stage 7 (the slow part is US-align, so that is what is reused):
  * Representatives. Each 90 % cluster keeps its stage 7 representative whenever that chain is
    released before C; only clusters without one get a new representative. Stage 7 picks the best
    chain of a cluster (resolution, coverage, date), so for an earlier cutoff this is exactly the
    chain stage 7 would have picked; for a later cutoff, old clusters keep their old chain.
  * Chunks. Stage 7 saved, for each target, the best hit in every chunk of 500 references
    (work/similarity/similarity_chunks_*.tsv + lists/<target>.<chunk>.txt). If that best hit is
    still a reference at cutoff C, the chunk's value holds unchanged (the max over a subset that
    contains the max). Only the other chunks, and representatives stage 7 never used, are run.
    Earlier cutoff (AF3, Chai-1, Protenix): most chunks are reused.
    Later cutoff (OpenFold3): every old chunk is reused; only the 2023-2025 chains are new.
    Extended targets were never stage 7 queries: they are searched against every reference.

Output: results/similarity_by_model.tsv, one row per (target, model).
"""
from __future__ import annotations

import csv
import logging
from datetime import date
from pathlib import Path

import pandas as pd

from .config import REPO_ROOT, cache_dir, model_cutoffs, primary_cutoff

log = logging.getLogger(__name__)
COLUMNS = ["target_id", "model", "cutoff", "new_to_model", "max_seqid", "seq_hit", "max_tm",
           "max_tm_ref", "n_references", "n_structure_references", "n_chunks_reused", "n_aligned"]


def _key(df: pd.DataFrame) -> pd.Series:
    return df["pdb_id"].astype(str) + "_" + df["label_asym_id"].astype(str)


def new_to_model(targets: pd.DataFrame, cutoff: date, models: list[str] | None = None) -> pd.Series:
    """Targets evaluated by any of `models` (all with this cutoff); without models, the MVP
    release rule alone."""
    from .targets import in_model_set
    if not models:
        return targets["release_date"].fillna("").astype(str) >= cutoff.isoformat()
    mask = pd.Series(False, index=targets.index)
    for m in models:
        mask |= in_model_set(targets, m, cutoff)
    return mask


def reference_candidates(chains: pd.DataFrame, cutoff: date, cfg: dict) -> pd.DataFrame:
    """Chains a model trained up to `cutoff` could have seen."""
    rel = chains["release_date"].fillna("").astype(str)
    ok = (rel != "") & (rel < cutoff.isoformat())
    ok &= chains["polymer_type"].astype(str) != "NA-hybrid"
    ok &= pd.to_numeric(chains["length"], errors="coerce").fillna(0) >= cfg["reference"]["length_min"]
    return chains[ok]


def stable_representatives(refs: pd.DataFrame, old_reps: set[str], cfg: dict) -> pd.DataFrame:
    """One reference per cluster (refs["clu90"]), keeping stage 7's representative where the
    cluster has one (all of them, if clustering merged two old clusters)."""
    from .similarity import structure_references
    is_old = _key(refs).isin(old_reps)
    has_old = is_old.groupby(refs["clu90"]).transform("any")
    fresh = structure_references(refs[~has_old], cfg)
    return pd.concat([refs[is_old], fresh])


def stage7_chunks(work: Path, done_file: str) -> dict[str, list[tuple[float, str, list[str] | None]]]:
    """Per target: (best TM, best reference, reference files of the chunk) for every stage 7
    chunk. The file list is None if lists/<target>.<chunk>.txt is missing."""
    path = work / done_file
    out: dict[str, list] = {}
    if not path.exists():
        return out
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lst = work / "lists" / f"{r['query']}.{r['chunk']}.txt"
            names = lst.read_text().split() if lst.exists() else ([] if not r["max_tm_ref"] else None)
            out.setdefault(r["query"], []).append((float(r["max_tm"]), r["max_tm_ref"], names))
    return out


def plan_query(allowed: set[str], chunks: list | None) -> tuple[tuple[float, str], list[str], int]:
    """What can be reused for one target and what must still be aligned.

    allowed: reference files (NAME.pdb) the target must be compared with at this cutoff.
    chunks:  its stage 7 chunks (best TM, best reference, files), or None.
    Returns (best reused (TM, reference), files still to align, number of chunks reused)."""
    if not chunks or any(names is None for _, _, names in chunks):
        return (0.0, ""), sorted(allowed), 0
    best, todo, seen, n_reused = (0.0, ""), set(), set(), 0
    for tm, ref, names in chunks:
        seen.update(names)
        if ref and f"{ref}.pdb" in allowed:
            best, n_reused = max(best, (tm, ref)), n_reused + 1
        else:
            todo.update(n for n in names if n in allowed)
    todo.update(allowed - seen)
    return best, sorted(todo), n_reused


def cutoff_similarity(cutoff: date, targets: pd.DataFrame, cfg: dict, workers: int = 8,
                      plan_only: bool = False, models: list[str] | None = None) -> pd.DataFrame:
    """max_seqid / max_tm of the targets new to the models with this cutoff, against its references."""
    from . import extract, similarity
    from .cli import read_table

    root = cache_dir(cfg)
    s7 = root / "work" / "similarity"
    work = s7 / "by_cutoff" / cutoff.isoformat()
    work.mkdir(parents=True, exist_ok=True)
    queries = targets[new_to_model(targets, cutoff, models)]
    if queries.empty:
        return pd.DataFrame(columns=COLUMNS[:1] + COLUMNS[4:])
    if not plan_only:   # structures of the targets (cached: only missing chains are fetched)
        queries, _ = extract.run_extract(queries, cfg, workers=workers)

    # references at this cutoff: chains not yet in the cache are downloaded once (stage 5 code)
    cand = reference_candidates(read_table(root / "chains.tsv"), cutoff, cfg)
    refs, _ = extract.run_extract(cand, cfg, workers=workers)
    refs = refs.reset_index(drop=True)
    refs["clu90"] = _cluster90(refs, cfg, work).values

    # stage 7's representatives, recomputed exactly as stage 7 chose them
    s6 = read_table(root / "stage6.tsv")
    old_reps = set(_key(similarity.structure_references(s6[s6["split"] == "reference"], cfg)))
    struct = stable_representatives(refs, old_reps, cfg)
    log.info("cutoff %s: %d new targets, %d references, %d structure references (%d new)",
             cutoff, len(queries), len(refs), len(struct), int((~_key(struct).isin(old_reps)).sum()))

    min_frac = float(cfg.get("similarity", {}).get("min_length_frac", 0.0))
    lengths = {f"{similarity.chain_name(r)}.pdb": similarity.observed_length(r) for r in struct.itertuples()}
    chunks = stage7_chunks(s7, similarity.done_name(cfg))
    reused, todo, n_reused = {}, {}, {}
    for r in queries.itertuples():
        q = similarity.chain_name(r)
        allowed = set(similarity.reference_list(similarity.observed_length(r), lengths, min_frac))
        reused[q], todo[q], n_reused[q] = plan_query(allowed, chunks.get(q))
    n_todo = sum(len(v) for v in todo.values())
    log.info("cutoff %s: %d stage 7 chunks reused, %d comparisons left to run",
             cutoff, sum(n_reused.values()), n_todo)

    if plan_only:
        found, ident = {}, {}
    else:
        ident = similarity._seq_similarity(cfg, queries, refs, work)
        similarity.make_c3(pd.concat([queries, struct]), root, s7 / "c3", workers)
        found = similarity.search_structures(todo, cfg, work, s7 / "c3",
                                             work / similarity.done_name(cfg), workers,
                                             f"cutoff {cutoff}")
    best = {q: max(reused[q], found[q]) if q in found else (reused[q] if not todo[q] else None)
            for q in reused}
    k = list(reused)
    return pd.DataFrame({"target_id": k,
                         "max_seqid": [ident.get(q, 0.0) if ident else None for q in k],
                         "seq_hit": [q in ident if ident else None for q in k],
                         "max_tm": [best[q][0] if best[q] else None for q in k],
                         "max_tm_ref": [best[q][1] if best[q] else None for q in k],
                         "n_references": len(refs), "n_structure_references": len(struct),
                         "n_chunks_reused": [n_reused[q] for q in k],
                         "n_aligned": [len(todo[q]) for q in k]})


def _cluster90(refs: pd.DataFrame, cfg: dict, work: Path) -> pd.Series:
    """90 % sequence clusters of this cutoff's references (same MMseqs2 settings as stage 6)."""
    from .cluster import mmseqs_clusters
    from .tools import unique_sequences, write_fasta
    useqs = unique_sequences(refs)
    seq2uid = {s: u for u, s in useqs.items()}
    members = mmseqs_clusters(cfg, write_fasta(useqs, work / "references_unique.fasta"), 0.9, work)
    return refs["seqres_seq"].map(seq2uid).map(lambda u: members.get(u, u))


def by_model_table(targets: pd.DataFrame, per_cutoff: dict[date, pd.DataFrame],
                   cutoffs: dict[str, date]) -> pd.DataFrame:
    """One row per (target, model); similarity columns empty where the target is not new to it."""
    out = []
    for model, cut in cutoffs.items():
        base = pd.DataFrame({"target_id": _key(targets).values, "model": model,
                             "cutoff": cut.isoformat(),
                             "new_to_model": new_to_model(targets, cut, [model]).values})
        sim = per_cutoff.get(cut)
        if sim is not None and len(sim):
            base = base.merge(sim, on="target_id", how="left")
        out.append(base.reindex(columns=COLUMNS))
    return pd.concat(out, ignore_index=True)


def _has_rows(old: pd.DataFrame | None, models: list[str], cutoff: date) -> bool:
    """True if these models already have values at this cutoff: re-running them recomputes."""
    return old is not None and bool(((old["cutoff"].astype(str) == cutoff.isoformat())
                                     & old["model"].isin(models) & old["max_tm"].notna()).any())


def reuse_same_cutoff(old: pd.DataFrame | None, cutoff: date, needed: set[str],
                      skip_models: set[str]) -> pd.DataFrame | None:
    """Similarity already in similarity_by_model.tsv for another model with the same cutoff
    (e.g. OpenFold3 and Protenix, both 2025-06-30). Used only if it covers every target needed;
    rows of the models being recomputed now are never reused, and a model that already has
    values at this cutoff is recomputed, not copied (see run_model_similarity)."""
    if old is None or not needed:
        return None
    rows = old[(old["cutoff"].astype(str) == cutoff.isoformat()) & ~old["model"].isin(skip_models)
               & old["new_to_model"].astype(str).str.lower().eq("true") & old["max_tm"].notna()]
    rows = rows.drop_duplicates("target_id")
    if not needed <= set(rows["target_id"]):
        return None
    log.info("cutoff %s: similarity reused from %s", cutoff, ", ".join(sorted(rows["model"].unique())))
    return rows[rows["target_id"].isin(needed)].reindex(columns=["target_id"] + COLUMNS[4:]).reset_index(drop=True)


def run_model_similarity(cfg: dict, models: list[str] | None = None, workers: int = 8,
                         results: Path = REPO_ROOT / "results", plan_only: bool = False) -> pd.DataFrame:
    from .targets import load_targets
    targets = load_targets(results=results)                 # MVP + every extended target
    cutoffs = {m: d for m, d in model_cutoffs(cfg).items() if not models or m in models}
    path = results / "similarity_by_model.tsv"
    old = (pd.read_csv(path, sep="\t", dtype={"target_id": str, "model": str, "cutoff": str})
           if path.exists() else None)
    per_cutoff: dict[date, pd.DataFrame] = {}
    for cut in sorted(set(cutoffs.values())):
        same = [m for m, d in cutoffs.items() if d == cut]
        needed = set(_key(targets[new_to_model(targets, cut, same)]))
        if cut == primary_cutoff(cfg) and "max_tm" in targets.columns:   # = stage 7, copy it
            mvp = targets[targets["target_set"] == "mvp"]
            per_cutoff[cut] = pd.DataFrame({
                "target_id": _key(mvp).values, "max_seqid": mvp["max_seqid"].values,
                "seq_hit": mvp["seq_hit"].values, "max_tm": mvp["max_tm"].values,
                "max_tm_ref": mvp["max_tm_ref"].values})
            log.info("cutoff %s: stage 7 values copied", cut)
            ext = targets[targets["target_set"] == "extended"]
            if len(ext) and new_to_model(ext, cut, same).any():   # e.g. Boltz-2's release-rule targets
                per_cutoff[cut] = pd.concat([per_cutoff[cut], cutoff_similarity(
                    cut, ext, cfg, workers, plan_only, same)], ignore_index=True)
        elif not _has_rows(old, same, cut) and                 (hit := reuse_same_cutoff(old, cut, needed, set(cutoffs))) is not None:
            per_cutoff[cut] = hit
        else:
            per_cutoff[cut] = cutoff_similarity(cut, targets, cfg, workers, plan_only, same)
    table = by_model_table(targets, per_cutoff, cutoffs)
    if plan_only:
        return table
    if old is not None and models:   # update only the models run now
        table = pd.concat([old[~old["model"].isin(table["model"].unique())], table], ignore_index=True)
    table.to_csv(path, sep="\t", index=False, lineterminator="\n")
    return table
