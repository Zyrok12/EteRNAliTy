"""Which targets each model is evaluated on: the frozen MVP plus the extended sets.

MVP (results/targets_mvp.tsv): 118 targets selected at the primary cutoff (2023-06-01). A model
is evaluated on the MVP targets deposited on/after its own cutoff.

Extended sets (results/targets_extended.tsv, added 2026-12-03, docs/protocol_changelog.md):
models trained before the primary cutoff (Chai-1, AF3, Protenix) have also never seen RNAs
deposited between their own cutoff and 2023-06-01. For each such cutoff the MVP selection is run
again with that cutoff (same rules: RNA monomer/homomer, stage 4 filters, stage 5 extraction and
coverage, one chain per identical SEQRES sequence). Targets whose sequence is not already in the
MVP are the model's extended set. Column `extended_for` lists the models a target belongs to.
The list is frozen in config/extended_targets.txt (target, models), like the MVP.
"""
from __future__ import annotations

from datetime import date
from pathlib import Path

import pandas as pd

from .config import REPO_ROOT, model_cutoffs, primary_cutoff

RESULTS = REPO_ROOT / "results"


def target_key(df: pd.DataFrame) -> pd.Series:
    return df["pdb_id"].astype(str) + "_" + df["label_asym_id"].astype(str)


def extended_models(targets: pd.DataFrame) -> pd.Series:
    """Per row, the set of models the target is an extended target for (empty for MVP rows)."""
    col = targets["extended_for"] if "extended_for" in targets.columns else pd.Series("", index=targets.index)
    return col.fillna("").astype(str).map(lambda s: {m for m in s.split(",") if m})


def in_model_set(targets: pd.DataFrame, model: str, cutoff: date) -> pd.Series:
    """True for the targets the model is evaluated on: MVP targets deposited on/after its
    cutoff, and its own extended targets."""
    ext = extended_models(targets)
    is_ext = ext.map(bool)
    deposited_after = targets["deposit_date"].fillna("").astype(str) >= cutoff.isoformat()
    return (~is_ext & deposited_after) | ext.map(lambda s: model in s)


def load_targets(model: str | None = None, results: Path = RESULTS) -> pd.DataFrame:
    """MVP targets plus extended targets (all of them, or only `model`'s), one row per target.
    Column target_set = "mvp" or "extended"."""
    from .cli import read_table
    mvp = read_table(results / "targets_mvp.tsv").assign(target_set="mvp", extended_for="")
    path = results / "targets_extended.tsv"
    if not path.exists():
        return mvp
    ext = read_table(path).assign(target_set="extended")
    ext["extended_for"] = ext["extended_for"].fillna("").astype(str)
    if model is not None:
        ext = ext[extended_models(ext).map(lambda s: model in s)]
    return pd.concat([mvp, ext], ignore_index=True)


def read_frozen_extended(path: Path) -> dict[str, str]:
    """{target_id: "model1,model2"} from config/extended_targets.txt."""
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            tid, models = line.split()
            out[tid] = models
    return out


def select_at_cutoff(chains: pd.DataFrame, cutoff: date, cfg: dict, workers: int = 8) -> pd.DataFrame:
    """The MVP selection rerun with another cutoff (deposition rule)."""
    from . import extract, filters
    from .export import MVP_CONTEXTS, select_mvp
    pool = chains[(chains["deposit_date"].fillna("").astype(str) >= cutoff.isoformat())
                  & chains["context"].isin(MVP_CONTEXTS)]
    # "test" at this cutoff for the filters and the selection; the table keeps the main split
    pool = pool.assign(main_split=pool["split"], split="test")
    kept, _ = filters.apply_filters(pool, cfg)
    ext, _ = extract.run_extract(kept, cfg, workers=workers)
    sel = select_mvp(ext) if len(ext) else ext
    return sel.assign(split=sel["main_split"]).drop(columns="main_split") if len(sel) else sel


def build_extended(chains: pd.DataFrame, mvp: pd.DataFrame, cfg: dict, workers: int = 8,
                   frozen: dict[str, str] | None = None) -> pd.DataFrame:
    """Extended targets with their metadata and `extended_for`. With a frozen list, exactly
    those targets (re-extracted from the cache); otherwise selected from the data."""
    from . import extract
    if frozen is not None:
        rows = chains[target_key(chains).isin(frozen)].drop_duplicates(["pdb_id", "label_asym_id"])
        missing = sorted(set(frozen) - set(target_key(rows)))
        if missing:
            raise ValueError(f"{len(missing)} frozen extended targets are not in chains.tsv: {missing[:10]}")
        rows, _ = extract.run_extract(rows, cfg, workers=workers)
        rows["extended_for"] = target_key(rows).map(frozen).values
        return rows.sort_values(["length", "pdb_id"]).reset_index(drop=True)

    mvp_seqs = set(mvp["seqres_seq"])
    early = {m: d for m, d in model_cutoffs(cfg).items() if d < primary_cutoff(cfg)}
    picked: dict[str, dict] = {}
    for cut in sorted(set(early.values())):
        sel = select_at_cutoff(chains, cut, cfg, workers)
        sel = sel[~sel["seqres_seq"].isin(mvp_seqs)]
        for r, tid in zip(sel.to_dict("records"), target_key(sel)):
            entry = picked.setdefault(tid, {**r, "_models": set()})
            entry["_models"].update(m for m, d in early.items() if d == cut)
    rows = [{**{k: v for k, v in r.items() if k != "_models"},
             "extended_for": ",".join(sorted(r["_models"]))} for r in picked.values()]
    if not rows:
        return pd.DataFrame(columns=list(chains.columns) + ["extended_for"])
    return pd.DataFrame(rows).sort_values(["length", "pdb_id"]).reset_index(drop=True)


CLUSTER_COLS = ["clu100", "clu90", "clu80"]


def add_clusters(ext: pd.DataFrame, stage6: pd.DataFrame) -> pd.DataFrame:
    """The stage 6 sequence clusters (clu100/90/80) of each extended target, looked up by its
    SEQRES sequence: stage 6 clustered every unique sequence once, MVP and references together,
    so these are the same clusters as the MVP's."""
    by_seq = stage6.drop_duplicates("seqres_seq").set_index("seqres_seq")[CLUSTER_COLS]
    missing = sorted(target_key(ext[~ext["seqres_seq"].isin(by_seq.index)]))
    if missing:
        raise ValueError(f"{len(missing)} extended targets have no stage 6 cluster: {missing[:10]}")
    return ext.drop(columns=CLUSTER_COLS, errors="ignore").join(by_seq, on="seqres_seq")


def write_extended(ext: pd.DataFrame, cfg: dict, results: Path = RESULTS,
                   frozen_path: Path | None = None) -> None:
    """results/targets_extended.tsv (+ .fasta), natives in results/natives/, and the frozen list
    if it does not exist yet."""
    import shutil
    from .config import cache_dir
    from .export import _same_content
    results.mkdir(parents=True, exist_ok=True)
    ext = ext.drop(columns=[c for c in ("observed_idx",) if c in ext.columns])
    ext.to_csv(results / "targets_extended.tsv", sep="\t", index=False, lineterminator="\n")
    tids = target_key(ext)
    with open(results / "targets_extended.fasta", "w", encoding="utf-8", newline="\n") as fh:
        for tid, seq in zip(tids, ext["seqres_seq"]):
            fh.write(f">{tid}\n{seq}\n")
    nat = results / "natives"
    nat.mkdir(exist_ok=True)
    root = cache_dir(cfg)
    for tid, sp in zip(tids, ext["structure_path"]):
        src, dst = root / str(sp), nat / f"{tid}.pdb.gz"
        if sp and src.is_file() and not _same_content(src, dst):
            shutil.copyfile(src, dst)
    if frozen_path is not None and not frozen_path.exists():
        lines = ["# Extended targets (frozen 2026-12-03): RNAs new to models trained before 2023-06-01,",
                 "# selected with the MVP rules at each model's own cutoff, sequences not already in",
                 "# the MVP. Column 2: the models evaluated on the target. See src/rnadata/targets.py",
                 "# and docs/protocol_changelog.md. Change only with the team's agreement."]
        lines += [f"{t}\t{m}" for t, m in zip(tids, ext["extended_for"])]
        frozen_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
