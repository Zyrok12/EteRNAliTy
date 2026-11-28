"""Command line: python -m rnadata run --stages 1-8 [--limit N] [--workers 4]

Every stage reads/writes its intermediate files in the cache (RNA_CACHE), so a stage can be
re-run alone. Final, small tables go to --results (default: results/ in the repo).
"""
from __future__ import annotations

import argparse
import logging
import random
from pathlib import Path

import pandas as pd

from .config import REPO_ROOT, cache_dir, load_config
from .filters import EXCL_COLUMNS

log = logging.getLogger("rnadata")

TEXT_COLS = {"pdb_id", "entity_id", "label_asym_id", "auth_asym_id", "chain", "polymer_type",
             "deposit_date", "release_date", "method", "title", "organism", "seqres_seq",
             "observed_seq", "modified_list", "ligands", "split", "context", "structure_path",
             "clu100", "clu90", "clu80", "rfam_acc", "rfam_id", "max_tm_ref", "rule_code",
             "observed_value", "threshold"}
BOOL_COLS = {"is_rep", "seq_hit"}
RULE_ORDER = ["NA_HYBRID", "NO_RESOLUTION", "RES_GT_4", "LEN_LT_20", "LEN_GT_500",
              "UNKNOWN_RES", "LEN_LT_10", "DOWNLOAD_FAILED", "PARSE_ERROR", "LOW_COVERAGE"]


def read_table(path: Path) -> pd.DataFrame:
    """TSV with IDs kept as text ('1E10', 'NA' stay strings); other columns numeric/bool."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    for c in df.columns:
        if c in TEXT_COLS:
            continue
        if c in BOOL_COLS or c.startswith("post_cutoff_"):
            df[c] = df[c].map({"True": True, "False": False, "": None})
        else:
            df[c] = pd.to_numeric(df[c].replace("", None), errors="coerce")
    return df


def write_table(df: pd.DataFrame, path: Path) -> None:
    tmp = path.with_suffix(".tmp")
    df.to_csv(tmp, sep="\t", index=False)
    tmp.replace(path)


def parse_stages(spec: str) -> list[int]:
    out: list[int] = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        out.extend(range(int(a), int(b or a) + 1))
    return sorted(set(out))


def flow_counts(n_candidates: int, excl: pd.DataFrame) -> list[tuple]:
    flow = [(0, "candidate_chains", n_candidates)]
    n = n_candidates
    counts = excl.groupby(["stage", "rule_code"]).size() if len(excl) else pd.Series(dtype=int)
    for (stage, code), k in sorted(counts.items(), key=lambda kv: (kv[0][0], RULE_ORDER.index(kv[0][1])
                                                                     if kv[0][1] in RULE_ORDER else 99)):
        n -= int(k)
        flow.append((int(stage), code, n))
    return flow


def filter_splits(df: pd.DataFrame, splits: list[str] | None) -> pd.DataFrame:
    return df if not splits else df[df["split"].isin(splits)].reset_index(drop=True)


def add_deferred(flow: list[tuple], n_deferred: int) -> list[tuple]:
    """Chains kept at stage 4 but not extracted here (e.g. reference set left to the cluster).
    Not an exclusion: recorded so the flow counts still add up."""
    if n_deferred <= 0:
        return flow
    return flow + [(5, "DEFERRED_reference_extraction", flow[-1][2] - n_deferred)]


def _paths(root: Path) -> dict[str, Path]:
    return {k: root / f"{k}.tsv" for k in
            ("chains", "stage4_kept", "stage4_excl", "stage5_kept", "stage5_excl", "stage6", "stage7")}


def run(stages: list[int], limit: int | None, workers: int, results: Path, cfg_path: Path,
        splits: list[str] | None = None) -> None:
    from . import cluster, extract, filters, metadata, query, similarity, split
    from .export import write_outputs
    from .rcsb import session

    cfg = load_config(cfg_path)
    root = cache_dir(cfg)
    P = _paths(root)
    sess = session()

    if 1 in stages:
        out = query.run_query(cfg, sess)
        log.info("stage 1: candidates -> %s", out)
    if 2 in stages:
        ids = query.load_entry_ids(cfg)
        if limit:
            ids = sorted(random.Random(0).sample(ids, min(limit, len(ids))))
        metadata.fetch_metadata(ids, root / metadata.RAW_NAME, sess)
        log.info("stage 2: metadata for %d entries", len(ids))
    if 3 in stages or 4 in stages:
        chains = split.annotate(metadata.load_chains(cfg), cfg)
        write_table(chains, P["chains"])
        kept, excl = filters.apply_filters(chains, cfg, stage=4)
        write_table(kept, P["stage4_kept"])
        write_table(excl, P["stage4_excl"])
        log.info("stages 3-4: %d chains, %d kept, %d excluded", len(chains), len(kept), len(excl))
    if 5 in stages:
        todo = filter_splits(read_table(P["stage4_kept"]), splits)
        kept, excl = extract.run_extract(todo, cfg, workers=workers)
        write_table(kept, P["stage5_kept"])
        write_table(excl, P["stage5_excl"])
        log.info("stage 5: %d kept, %d excluded", len(kept), len(excl))
    if 6 in stages:
        df = cluster.run_cluster(read_table(P["stage5_kept"]), cfg)
        write_table(df, P["stage6"])
        log.info("stage 6: %d clusters at 100%%", df["clu100"].nunique())
    if 7 in stages:
        df = similarity.run_similarity(read_table(P["stage6"]), cfg, workers=workers)
        write_table(df, P["stage7"])
        log.info("stage 7: similarity for %d queries", int(df["max_tm"].notna().sum()))
    if 8 in stages:
        latest = next(P[k] for k in ("stage7", "stage6", "stage5_kept") if P[k].exists())
        meta = read_table(latest)
        excl = pd.concat([read_table(P[k]) for k in ("stage4_excl", "stage5_excl") if P[k].exists()],
                         ignore_index=True).reindex(columns=EXCL_COLUMNS)
        n_cand = len(read_table(P["chains"]))
        n5 = len(read_table(P["stage5_kept"])) + len(read_table(P["stage5_excl"]))
        n_deferred = len(read_table(P["stage4_kept"])) - n5
        flow = add_deferred(flow_counts(n_cand, excl), n_deferred)
        write_outputs(meta, excl, flow, cfg, results_dir=results)
        log.info("stage 8: outputs from %s -> %s", latest.name, results)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="rnadata")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run pipeline stages")
    r.add_argument("--stages", default="1-8", help="e.g. 1-5,8")
    r.add_argument("--limit", type=int, default=None, help="random sample of N entries (pilot)")
    r.add_argument("--workers", type=int, default=4)
    r.add_argument("--results", type=Path, default=REPO_ROOT / "results")
    r.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "dataset.yaml")
    r.add_argument("--splits", default=None,
                   help="stage 5 only extracts these splits, e.g. test,grey (laptop); default all")
    c = sub.add_parser("af3-collect", help="build af3_runs.tsv from a run directory")
    c.add_argument("run_dir", type=Path)
    c.add_argument("--condition", required=True, choices=["single_seq", "msa"])
    c.add_argument("--predictions", type=Path, default=None)
    i = sub.add_parser("af3-inputs", help="write AF3 input JSONs from a targets table (no cache needed)")
    i.add_argument("--targets", type=Path, default=REPO_ROOT / "results" / "targets_mvp.tsv")
    i.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "dataset.yaml")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if a.cmd == "af3-inputs":
        from .export import write_af3_inputs
        cfg = load_config(a.config)
        targets = read_table(a.targets)
        write_af3_inputs(targets, cfg, cache_dir(cfg))
        print(f"{len(targets)} targets -> {cache_dir(cfg) / 'af3_inputs'}")
    elif a.cmd == "run":
        run(parse_stages(a.stages), a.limit, a.workers, a.results, a.config,
            splits=a.splits.split(",") if a.splits else None)
    else:
        from .af3_log import collect
        df = collect(a.run_dir, a.condition, a.predictions)
        print(df.groupby("status").size().to_string())
