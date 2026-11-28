"""Stage 6: MMseqs2 sequence clusters (100/90/80 %), Rfam families (Infernal), representatives."""
from __future__ import annotations

import logging
import os
import shutil
from pathlib import Path

import pandas as pd

from .config import cache_dir
from .tools import run_tool, tool_available, unique_sequences, write_fasta

log = logging.getLogger(__name__)
LEVELS = {"clu100": 1.0, "clu90": 0.9, "clu80": 0.8}


def parse_cluster_tsv(path: Path) -> dict[str, str]:
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.strip():
            rep, member = line.split("\t")[:2]
            out[member] = rep
    return out


def parse_cmscan_tblout(path: Path) -> dict[str, tuple[str, str]]:
    """Best hit (lowest E-value) per query from `cmscan --fmt 2 --tblout`; '=' overlaps skipped."""
    best: dict[str, tuple[float, str, str]] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split(maxsplit=26)
        name, acc, query, evalue, olp = f[1], f[2], f[3], float(f[17]), f[19]
        if olp == "=":
            continue
        if query not in best or evalue < best[query][0]:
            best[query] = (evalue, acc, name)
    return {q: (acc, name) for q, (_, acc, name) in best.items()}


def choose_representatives(df: pd.DataFrame) -> pd.Series:
    """One row per clu100: best resolution, then highest coverage, then earliest deposit."""
    res = pd.to_numeric(df["resolution"], errors="coerce").fillna(99.0)
    cov = pd.to_numeric(df["coverage"], errors="coerce").fillna(0.0)
    order = df.assign(_res=res, _cov=-cov) \
              .sort_values(["_res", "_cov", "deposit_date"], kind="stable")
    first = order.drop_duplicates("clu100").index
    return pd.Series(df.index.isin(first), index=df.index)


def rfam_sequences(df: pd.DataFrame, useqs: dict[str, str]) -> dict[str, str]:
    """Rfam labels are needed for the targets only (test, grey); scanning ~16k reference chains,
    many of them 1.5-3 kb rRNA, would take hours for nothing."""
    wanted = set(df.loc[df["split"].isin(["test", "grey"]), "seqres_seq"])
    return {u: s for u, s in useqs.items() if s in wanted}


def mmseqs_clusters(cfg: dict, fasta: Path, min_id: float, work: Path) -> dict[str, str]:
    prefix = work / f"clu_{int(min_id * 100)}"
    tmp = work / "tmp"
    run_tool(cfg, "mmseqs", ["easy-cluster", fasta, prefix, tmp, "--min-seq-id", min_id,
                             "-c", 0.8, "--cov-mode", 0, "-v", 1])
    return parse_cluster_tsv(Path(f"{prefix}_cluster.tsv"))


def cmscan_rfam(cfg: dict, fasta: Path, work: Path) -> dict[str, tuple[str, str]]:
    root = cache_dir(cfg)
    cm, clanin = root / cfg["tools"]["rfam_cm"], root / cfg["tools"]["rfam_clanin"]
    if not (cm.exists() and Path(f"{cm}.i1m").exists() and clanin.exists()):
        log.warning("Rfam CM not found/pressed at %s; Rfam columns left empty", cm)
        return {}
    out = work / "cmscan.tblout"
    run_tool(cfg, "cmscan", ["--cut_ga", "--rfam", "--nohmmonly", "--fmt", 2, "--cpu", os.cpu_count() or 4,
                             "--tblout", out, "--clanin", clanin, "-o", "/dev/null", cm, fasta])
    return parse_cmscan_tblout(out)


def run_cluster(df: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    if not tool_available(cfg, "mmseqs"):
        raise RuntimeError("mmseqs not available (see README: tools setup)")
    work = cache_dir(cfg) / "work" / "cluster"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    useqs = unique_sequences(df)
    seq2uid = {s: u for u, s in useqs.items()}
    fasta = write_fasta(useqs, work / "unique.fasta")
    df = df.copy()
    uid = df["seqres_seq"].map(seq2uid)
    for col, level in LEVELS.items():
        members = mmseqs_clusters(cfg, fasta, level, work)
        df[col] = uid.map(lambda u: members.get(u, u))
    rfam = {}
    if tool_available(cfg, "cmscan"):
        rfasta = write_fasta(rfam_sequences(df, useqs), work / "rfam_queries.fasta")
        rfam = cmscan_rfam(cfg, rfasta, work)
    df["rfam_acc"] = uid.map(lambda u: rfam.get(u, ("none", "none"))[0] if rfam else None)
    df["rfam_id"] = uid.map(lambda u: rfam.get(u, ("none", "none"))[1] if rfam else None)
    df["is_rep"] = False
    for _, idx in df.groupby("split").groups.items():
        df.loc[idx, "is_rep"] = choose_representatives(df.loc[idx]).values
    return df
