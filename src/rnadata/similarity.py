"""Stage 7: max sequence identity (MMseqs2) and max TM-score (US-align) to the pre-cutoff set."""
from __future__ import annotations

import csv
import gzip
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

from .config import cache_dir, frozen_targets
from .tools import run_tool, tool_path, unique_sequences, write_fasta

log = logging.getLogger(__name__)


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


def _fast(cfg: dict) -> bool:
    return bool(cfg.get("similarity", {}).get("usalign_fast", False))


def _ref_level(cfg: dict) -> str | None:
    return cfg.get("similarity", {}).get("reference_cluster") or None


def done_name(cfg: dict) -> str:
    """Progress file per method and reference set, so different settings are never mixed."""
    level = _ref_level(cfg)
    return f"similarity_chunks_{'fast' if _fast(cfg) else 'exact'}{'_' + level if level else ''}.tsv"


def structure_references(refs: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """One reference chain per sequence cluster (best resolution, then coverage, then earliest)
    for the US-align step. Chains >= 90% identical have near-identical structures, and the PDB
    holds hundreds of copies of the same ribosomes, which dominate the alignment time."""
    level = _ref_level(cfg)
    if not level or level not in refs.columns:
        return refs
    from .cluster import choose_representatives
    return refs[choose_representatives(refs.assign(clu100=refs[level])).values]


def chunk_units(query_refs: dict[str, list[str]], size: int) -> list[tuple[str, int, list[str]]]:
    """(target, chunk index, reference names) work units of at most `size` references."""
    units = []
    for q, names in query_refs.items():
        if not names:
            units.append((q, 0, []))
        for i in range(0, len(names), size):
            units.append((q, i // size, names[i:i + size]))
    return units


def combine_chunks(rows: list[dict], n_chunks: dict[str, int]) -> dict[str, tuple[float, str]]:
    """Best (max TM, reference) per target, only for targets whose chunks are all done."""
    by_q: dict[str, dict[str, tuple[float, str]]] = {}
    for r in rows:
        by_q.setdefault(r["query"], {})[str(r["chunk"])] = (float(r["max_tm"]), r["max_tm_ref"])
    return {q: max(chunks.values()) for q, chunks in by_q.items()
            if len(chunks) >= n_chunks.get(q, 1)}


def slim_c3(src: Path, dst: Path) -> int:
    """Uncompressed copy with only the C3' atoms, the one atom per nucleotide that
    US-align -mol RNA reads: ~20x smaller and no gunzip per comparison. Returns atom count."""
    opener = gzip.open if str(src).endswith(".gz") else open
    with opener(src, "rt") as fh:
        lines = [line.rstrip("\n") for line in fh
                 if line.startswith(("ATOM", "HETATM")) and line[12:16] == " C3'"]
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(".tmp")
    tmp.write_text("\n".join(lines + ["TER", "END"]) + "\n", newline="\n")
    tmp.replace(dst)
    return len(lines)


def reference_list(query_len: int, ref_lengths: dict[str, int], min_frac: float) -> list[str]:
    """References that can reach a TM-score above min_frac against this query: the score is
    normalised by the query length, so a chain with fewer than min_frac * query_len residues
    cannot exceed min_frac."""
    return sorted(n for n, length in ref_lengths.items() if length >= min_frac * query_len)


def usalign_args(cfg: dict, query_file: Path, ref_dir: Path, ref_list: Path) -> list:
    args = [query_file, "-dir2", tool_path(cfg, ref_dir) + "/", ref_list,
            "-mol", "RNA", "-outfmt", "2"]
    return args + (["-fast"] if _fast(cfg) else [])


def usalign_max_tm(cfg: dict, query_file: Path, ref_dir: Path, ref_list: Path) -> tuple[float, str]:
    """TM-score normalised by the query (test) chain, maximised over the reference list."""
    proc = run_tool(cfg, "usalign", usalign_args(cfg, query_file, ref_dir, ref_list))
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
    """Targets that get a max_seqid / max_tm: representatives of test/grey in the configured
    contexts, plus every frozen MVP target (a cluster representative may be another chain)."""
    contexts = cfg.get("similarity", {}).get("contexts", ["rna_monomer", "rna_homomer"])
    q = (df["is_rep"].astype(str).str.lower() == "true") & df["split"].isin(["test", "grey"]) \
        & df["context"].isin(contexts)
    frozen = frozen_targets(cfg)
    if frozen and {"pdb_id", "label_asym_id"} <= set(df.columns):
        q = q | (df["pdb_id"].astype(str) + "_" + df["label_asym_id"].astype(str)).isin(frozen)
    return q


def run_similarity(df: pd.DataFrame, cfg: dict, workers: int = 8) -> pd.DataFrame:
    root = cache_dir(cfg)
    work = root / "work" / "similarity"
    work.mkdir(parents=True, exist_ok=True)
    is_q = similarity_queries(df, cfg)
    queries, refs = df[is_q], df[df["split"] == "reference"]
    ident = _seq_similarity(cfg, queries, refs, work)   # sequence search: every reference chain
    all_refs = len(refs)
    refs = structure_references(refs, cfg)              # structure search: one per cluster
    log.info("stage 7: %d of %d reference chains used for US-align (%s)",
             len(refs), all_refs, _ref_level(cfg) or "all chains")

    # slim C3'-only copies of every chain involved (made once, reused by later sessions)
    c3 = work / "c3"

    def name(r) -> str:
        return f"{r.pdb_id}_{r.label_asym_id}"

    def obs(r) -> int:
        return int(r.n_observed) if pd.notna(r.n_observed) else int(r.length)

    pending = [r for r in pd.concat([queries, refs]).itertuples()
               if not (c3 / f"{name(r)}.pdb").exists()]
    if pending:
        log.info("stage 7: making %d slim C3' copies", len(pending))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(lambda r: slim_c3(root / r.structure_path, c3 / f"{name(r)}.pdb"),
                          pending))

    sim = cfg.get("similarity", {})
    min_frac = float(sim.get("min_length_frac", 0.0))
    size = int(sim.get("chunk_size", 500))
    ref_lengths = {f"{name(r)}.pdb": obs(r) for r in refs.itertuples()}
    query_refs = {name(r): reference_list(obs(r), ref_lengths, min_frac)
                  for r in queries.itertuples()}
    units = chunk_units(query_refs, size)
    n_chunks = {q: max(1, -(-len(v) // size)) for q, v in query_refs.items()}

    # work is saved per chunk, so a session that ends mid-target loses minutes, not hours
    lists = work / "lists"
    lists.mkdir(exist_ok=True)
    done_path = work / done_name(cfg)
    rows: list[dict] = []
    if done_path.exists():
        with open(done_path, encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
    finished = {(r["query"], r["chunk"]) for r in rows}
    todo = [u for u in units if (u[0], str(u[1])) not in finished]
    log.info("stage 7: %d/%d chunks done, %d to go (%d targets, US-align %s)",
             len(units) - len(todo), len(units), len(todo), len(query_refs),
             "-fast" if _fast(cfg) else "exact")

    def run_unit(unit) -> dict:
        q, i, names = unit
        if not names:
            return {"query": q, "chunk": str(i), "max_tm": 0.0, "max_tm_ref": ""}
        lst = lists / f"{q}.{i}.txt"
        lst.write_text("\n".join(names) + "\n", newline="\n")
        tm, ref = usalign_max_tm(cfg, c3 / f"{q}.pdb", c3, lst)
        return {"query": q, "chunk": str(i), "max_tm": tm, "max_tm_ref": ref}

    new = not done_path.exists()
    with open(done_path, "a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["query", "chunk", "max_tm", "max_tm_ref"], delimiter="\t")
        if new:
            w.writeheader()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(run_unit, u): u for u in todo}
            for k, fut in enumerate(as_completed(futs), start=1):
                try:
                    rec = fut.result()
                except Exception as exc:  # noqa: BLE001 - logged; the chunk is redone next run
                    log.warning("US-align failed for %s chunk %d: %s", futs[fut][0], futs[fut][1], exc)
                    continue
                w.writerow(rec)
                fh.flush()
                rows.append(rec)
                if k % 50 == 0 or k == len(todo):
                    log.info("stage 7: %d/%d chunks done", len(units) - len(todo) + k, len(units))
    done = combine_chunks(rows, n_chunks)
    log.info("stage 7: %d/%d targets complete", len(done), len(query_refs))

    df = df.copy()
    key = df["pdb_id"] + "_" + df["label_asym_id"]
    df["max_seqid"] = key.map(lambda k: ident.get(k, 0.0)).where(is_q)
    df["seq_hit"] = key.map(lambda k: k in ident).where(is_q)
    df["max_tm"] = key.map(lambda k: done[k][0] if k in done else None).where(is_q)
    df["max_tm_ref"] = key.map(lambda k: done[k][1] if k in done else None).where(is_q)
    return df
