"""Stage 7: max sequence identity (MMseqs2) and max TM-score (US-align) to the pre-cutoff set."""
from __future__ import annotations

import csv
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

from .config import cache_dir
from .tools import run_tool, tool_path, unique_sequences, write_fasta

log = logging.getLogger(__name__)
DONE_NAME = "similarity_done.tsv"


def parse_m8_max_identity(path: Path, qlens: dict[str, int]) -> dict[str, float]:
    """max over hits of nident / query length (coverage-aware identity)."""
    best: dict[str, float] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        q, _t, nident = line.split("\t")[:3]
        ident = int(float(nident)) / qlens[q]
        best[q] = max(best.get(q, 0.0), ident)
    return best


def _chain_name(field: str) -> str:
    name = field.rsplit(":", 1)[0].replace("\\", "/").rsplit("/", 1)[-1]
    for ext in (".pdb.gz", ".pdb", ".cif.gz", ".cif"):
        if name.endswith(ext):
            return name[: -len(ext)]
    return name


def parse_usalign_outfmt2(text: str) -> list[tuple[str, str, float]]:
    rows = []
    for line in text.splitlines():
        f = line.split("\t")
        if not line.strip() or line.startswith("#") or len(f) < 3:
            continue
        try:
            rows.append((_chain_name(f[0]), _chain_name(f[1]), float(f[2])))
        except ValueError:
            continue
    return rows


def usalign_max_tm(cfg: dict, query_file: Path, ref_dir: Path, ref_list: Path) -> tuple[float, str]:
    """TM-score normalised by the query (test) chain, maximised over the reference list."""
    proc = run_tool(cfg, "usalign", [query_file, "-dir2", tool_path(cfg, ref_dir) + "/",
                                      ref_list, "-mol", "RNA", "-outfmt", "2"])
    rows = parse_usalign_outfmt2(proc.stdout)
    if not rows:
        return 0.0, ""
    _, ref, tm = max(rows, key=lambda r: r[2])
    return tm, ref


def _seq_similarity(cfg: dict, queries: pd.DataFrame, refs: pd.DataFrame, work: Path) -> dict:
    qrec = {f"{r.pdb_id}_{r.label_asym_id}": r.seqres_seq for r in queries.itertuples()}
    qfa = write_fasta(qrec, work / "queries.fasta")
    rfa = write_fasta(unique_sequences(refs), work / "reference.fasta")
    m8 = work / "search.m8"
    run_tool(cfg, "mmseqs", ["easy-search", qfa, rfa, m8, work / "tmp", "--search-type", 3,
                             "-s", 7.5, "--strand", 1, "-e", 10, "-v", 1,
                             "--format-output", "query,target,nident,alnlen,qlen"])
    return parse_m8_max_identity(m8, {k: len(v) for k, v in qrec.items()})


def similarity_queries(df: pd.DataFrame, cfg: dict) -> pd.Series:
    """Targets that get a max_seqid / max_tm: representatives of test/grey in the configured contexts."""
    contexts = cfg.get("similarity", {}).get("contexts", ["rna_monomer", "rna_homomer"])
    return (df["is_rep"].astype(bool) & df["split"].isin(["test", "grey"])
            & df["context"].isin(contexts))


def run_similarity(df: pd.DataFrame, cfg: dict, workers: int = 8) -> pd.DataFrame:
    root = cache_dir(cfg)
    work = root / "work" / "similarity"
    work.mkdir(parents=True, exist_ok=True)
    is_q = similarity_queries(df, cfg)
    queries, refs = df[is_q], df[df["split"] == "reference"]
    ident = _seq_similarity(cfg, queries, refs, work)

    ref_list = work / "ref_list.txt"
    ref_list.write_text("\n".join(Path(p).name for p in refs["structure_path"]) + "\n",
                        newline="\n")
    chains_dir = root / "chains"
    done_path = work / DONE_NAME
    done = {}
    if done_path.exists():
        with open(done_path, encoding="utf-8", newline="") as fh:
            done = {r["query"]: r for r in csv.DictReader(fh, delimiter="\t")}
    todo = [r for r in queries.itertuples() if f"{r.pdb_id}_{r.label_asym_id}" not in done]
    new = not done_path.exists()
    with open(done_path, "a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["query", "max_tm", "max_tm_ref"], delimiter="\t")
        if new:
            w.writeheader()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(usalign_max_tm, cfg, root / r.structure_path, chains_dir,
                                ref_list): f"{r.pdb_id}_{r.label_asym_id}" for r in todo}
            for fut in as_completed(futs):
                q = futs[fut]
                try:
                    tm, ref = fut.result()
                except Exception as exc:  # noqa: BLE001 - logged, query left without max_tm
                    log.warning("US-align failed for %s: %s", q, exc)
                    continue
                rec = {"query": q, "max_tm": tm, "max_tm_ref": ref}
                w.writerow(rec)
                fh.flush()
                done[q] = rec

    df = df.copy()
    key = df["pdb_id"] + "_" + df["label_asym_id"]
    df["max_seqid"] = key.map(lambda k: ident.get(k, 0.0)).where(is_q)
    df["seq_hit"] = key.map(lambda k: k in ident).where(is_q)
    df["max_tm"] = key.map(lambda k: float(done[k]["max_tm"]) if k in done else None).where(is_q)
    df["max_tm_ref"] = key.map(lambda k: done[k]["max_tm_ref"] if k in done else None).where(is_q)
    return df
