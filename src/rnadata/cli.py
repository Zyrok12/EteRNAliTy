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
             "observed_value", "threshold", "extended_for", "target_set"}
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


def smoke_targets(targets: pd.DataFrame, lengths=(76, 150, 400)) -> pd.DataFrame:
    """One target closest to each length: a quick check of runtime and memory before a full run."""
    idx = [(targets["length"] - n).abs().idxmin() for n in lengths]
    return targets.loc[sorted(set(idx))]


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
    c.add_argument("--predictions", type=Path, default=None,
                   help="AF3 output folder (default: <run_dir>/../predictions)")
    c.add_argument("--results", type=Path, default=REPO_ROOT / "results")
    i = sub.add_parser("af3-inputs", help="write AF3 input JSONs from a targets table (no cache needed)")
    i.add_argument("--targets", type=Path, default=None,
                   help="default: the MVP plus AF3's extended targets")
    i.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "dataset.yaml")

    from .models import MODELS
    mi = sub.add_parser("model-inputs", help="input files for boltz2 / chai1 / protenix / openfold3")
    mi.add_argument("model", choices=MODELS)
    mi.add_argument("--out", type=Path, required=True, help="folder for the input files")
    mi.add_argument("--smoke", action="store_true", help="only the 3 smoke-test targets (~76/150/400 nt)")
    mi.add_argument("--results", type=Path, default=REPO_ROOT / "results")
    mi.add_argument("--all", action="store_true",
                    help="also the MVP targets the model may have trained on (not judged)")
    mc = sub.add_parser("model-collect", help="top-ranked predictions + run log -> results/<model>/")
    mc.add_argument("model", choices=MODELS)
    mc.add_argument("--pred-dir", type=Path, required=True, help="$PRED_OUT/<model> on the cluster")
    mc.add_argument("--results", type=Path, default=REPO_ROOT / "results")
    sc = sub.add_parser("score", help="TM-score of each top-ranked prediction vs the native")
    sc.add_argument("models", nargs="+", help="af3 and/or " + ", ".join(MODELS))
    sc.add_argument("--rescore", action="store_true",
                    help="run US-align again for every target (default: only targets not scored yet)")
    sc.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "dataset.yaml")

    et = sub.add_parser("extended-targets",
                        help="extra targets for models trained before the primary cutoff")
    et.add_argument("--workers", type=int, default=8)
    et.add_argument("--reselect", action="store_true",
                    help="run the selection again and add what it finds to the frozen list")
    et.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "dataset.yaml")
    ms = sub.add_parser("model-similarity",
                        help="max_seqid / max_tm against each model's own pre-cutoff structures")
    ms.add_argument("--models", default=None, help="comma-separated; default every model with a cutoff")
    ms.add_argument("--workers", type=int, default=8)
    ms.add_argument("--plan", action="store_true",
                    help="only count what stage 7 lets us reuse and what is left to run")
    ms.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "dataset.yaml")

    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if a.cmd == "model-inputs":
        from .models import write_inputs
        from .scoring import new_to_model
        from .targets import load_targets
        targets = load_targets(a.model, a.results)          # MVP + this model's extended targets
        if not a.all:   # only the targets the model is judged on (OpenFold3/Protenix: 17)
            targets = targets[new_to_model(targets, a.model, load_config())].reset_index(drop=True)
        if a.smoke:
            targets = smoke_targets(targets)
        n = write_inputs(a.model, targets, a.out)
        print(f"{n} {a.model} inputs -> {a.out}")
    elif a.cmd == "model-collect":
        import shutil
        from .models import collect_predictions, collect_runs
        from .targets import load_targets, target_key
        out = a.results / a.model
        from .scoring import new_to_model
        targets = load_targets(a.model, a.results)       # every target it may run (also --all)
        tids = target_key(targets).tolist()
        judged_ids = set(target_key(targets[new_to_model(targets, a.model, load_config())]))
        pred = collect_predictions(a.model, a.pred_dir / "raw", tids, out)
        runs = collect_runs(a.pred_dir / "runs", a.model, out / f"{a.model}_runs.tsv")
        if (a.pred_dir / "versions.txt").exists():
            shutil.copyfile(a.pred_dir / "versions.txt", out / "versions.txt")
        n_judged = int(pred["target_id"].isin(judged_ids).sum())
        print(f"{n_judged}/{len(judged_ids)} judged targets with a prediction"
              f"{f', plus {len(pred) - n_judged} not judged (--all)' if len(pred) > n_judged else ''} -> {out}")
        if len(runs):
            print(runs.groupby("status").size().to_string())
    elif a.cmd == "score":
        from .scoring import score_model
        cfg = load_config(a.config)
        from .targets import load_targets
        for m in a.models:
            df = score_model(m, load_targets(m), cfg, rescore=a.rescore)
            new = df[df["new_to_model"]]
            if not len(new):
                print(f"{m}: nothing to score")
                continue
            print(f"{m}: {len(df)} scored, {len(new)} judged (new to the model); median TM "
                  f"{new['tm'].median():.3f}, right fold {int(new['right_fold'].sum())}/{len(new)}, "
                  f"beats the nearest earlier structure {int(new['beats_nearest'].fillna(False).sum())}")
            g = new.groupby("similarity_group").agg(n=("tm", "size"), median_tm=("tm", "median"),
                                                    right_fold=("right_fold", "sum"))
            print(g.round(3).to_string())
            if new["max_tm"].isna().any():
                print(f"  {int(new['max_tm'].isna().sum())} judged targets have no similarity yet "
                      f"(python -m rnadata model-similarity --models {m})")
    elif a.cmd == "extended-targets":
        from .targets import (add_clusters, build_extended, merge_extended, read_frozen_extended,
                              target_key, write_extended, write_frozen_extended)
        cfg = load_config(a.config)
        p = cfg.get("extended_targets")
        frozen_path = (REPO_ROOT / p) if p else None
        frozen = read_frozen_extended(frozen_path) if frozen_path and frozen_path.exists() else None
        chains = read_table(cache_dir(cfg) / "chains.tsv")
        mvp = read_table(REPO_ROOT / "results" / "targets_mvp.tsv")
        if a.reselect and frozen is not None:
            new = build_extended(chains, mvp, cfg, a.workers)
            seq_of = dict(zip(target_key(chains), chains["seqres_seq"]))
            merged = merge_extended(frozen, seq_of, new)
            added = {t: m for t, m in merged.items() if frozen.get(t) != m}
            print(f"reselect: {len(new)} selected now; {len(added)} targets new or with new models")
            for t, m in sorted(added.items()):
                print(f"  {t}\t{frozen.get(t, '-')} -> {m}")
            write_frozen_extended(frozen_path, merged)
            frozen = merged
        ext = build_extended(chains, mvp, cfg, a.workers, frozen)
        ext = add_clusters(ext, read_table(cache_dir(cfg) / "stage6.tsv"))
        write_extended(ext, cfg, frozen_path=frozen_path)
        print(f"{len(ext)} extended targets{' (frozen list)' if frozen else ''} -> results/targets_extended.tsv")
        for m in sorted({m for v in ext["extended_for"] for m in str(v).split(",") if m}):
            print(f"  {m}: {int(ext['extended_for'].str.split(',').map(lambda s: m in s).sum())}")
    elif a.cmd == "model-similarity":
        from .model_similarity import run_model_similarity
        cfg = load_config(a.config)
        table = run_model_similarity(cfg, a.models.split(",") if a.models else None, a.workers,
                                     plan_only=a.plan)
        new = table[table["new_to_model"].astype(bool)]
        cols = ["n_chunks_reused", "n_aligned", "max_tm"]
        print(new.groupby("model").agg(targets=("target_id", "size"),
                                       **{c: (c, "sum" if c != "max_tm" else "count") for c in cols}).to_string())
    elif a.cmd == "af3-inputs":
        from .export import write_af3_inputs
        from .targets import load_targets
        cfg = load_config(a.config)
        targets = read_table(a.targets) if a.targets else load_targets("af3")
        write_af3_inputs(targets, cfg, cache_dir(cfg))
        print(f"{len(targets)} targets -> {cache_dir(cfg) / 'af3_inputs'}")
    elif a.cmd == "run":
        run(parse_stages(a.stages), a.limit, a.workers, a.results, a.config,
            splits=a.splits.split(",") if a.splits else None)
    else:
        import shutil
        from .af3_log import collect, copy_top_models
        pred = a.predictions or a.run_dir.parent / "predictions"
        df = collect(a.run_dir, a.condition, pred)
        print(df.groupby("status").size().to_string())
        out = a.results / "af3"          # the shared copies, in git
        out.mkdir(parents=True, exist_ok=True)
        name = "af3_runs.tsv" if a.condition == "single_seq" else f"af3_runs_{a.condition}.tsv"
        df.to_csv(out / name, sep="\t", index=False, lineterminator="\n")
        if (a.run_dir / "versions.txt").exists():
            shutil.copyfile(a.run_dir / "versions.txt", out / "versions.txt")
        n = copy_top_models(df, pred, out / a.condition)
        print(f"{df['target_id'].nunique()} targets -> {out / name}; "
              f"{n} new top-ranked models -> {out / a.condition}")
