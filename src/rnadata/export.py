"""Stage 8: the output contract for the team (spec §4.6) and AlphaFold 3 input JSONs."""
from __future__ import annotations

import gzip
import json
import platform
import shutil
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from . import __version__
from .config import REPO_ROOT, cache_dir, frozen_targets, model_cutoffs, primary_cutoff
from .query import CANDIDATES_NAME

MVP_CONTEXTS = {"rna_monomer", "rna_homomer"}
TSV = dict(sep="\t", index=False)


def target_id(row) -> str:
    return f"{row['pdb_id']}_{row['label_asym_id']}"


def af3_input(row, seeds: list[int], msa: bool = False) -> dict:
    """AF3 input. Single-sequence: unpairedMsa "" (no MSA search). msa=True: key omitted so
    AF3 runs its documented RNA MSA search. Non-ACGU letters are sent as N."""
    seq = "".join(c if c in "ACGU" else "N" for c in row["seqres_seq"].upper())
    rna = {"id": "A", "sequence": seq}
    if not msa:
        rna["unpairedMsa"] = ""
    return {"name": target_id(row), "modelSeeds": list(seeds),
            "sequences": [{"rna": rna}], "dialect": "alphafold3", "version": 2}


def select_mvp(meta: pd.DataFrame, frozen: list[str] | None = None) -> pd.DataFrame:
    """MVP targets. With a frozen ID list, exactly those (clustering changes cannot add or drop
    any); without one, one test chain per identical sequence in the RNA-only contexts."""
    if frozen is not None:
        key = meta["pdb_id"].astype(str) + "_" + meta["label_asym_id"].astype(str)
        missing = sorted(set(frozen) - set(key))
        if missing:
            raise ValueError(f"{len(missing)} frozen MVP targets are not in the table: {missing[:10]}")
        return meta[key.isin(frozen)].drop_duplicates(["pdb_id", "label_asym_id"]) \
            .sort_values(["length", "pdb_id"]).reset_index(drop=True)
    m = meta[(meta["split"] == "test") & meta["context"].isin(MVP_CONTEXTS)]
    if "is_rep" in m.columns:
        m = m[m["is_rep"].astype(bool)]
    else:  # before stage 6: one chain per identical SEQRES sequence, same tie-break as clu100
        from .cluster import choose_representatives
        m = m.assign(clu100=m["seqres_seq"])
        m = m[choose_representatives(m)].drop(columns="clu100")
    return m.sort_values(["length", "pdb_id"]).reset_index(drop=True)


def write_af3_inputs(mvp: pd.DataFrame, cfg: dict, root: Path) -> None:
    """AF3 JSONs for both conditions plus a length-sorted order.txt, in <root>/af3_inputs/."""
    if "length" in mvp.columns:
        mvp = mvp.sort_values(["length", "pdb_id"])
    for cond, msa in (("single_seq", False), ("msa", True)):
        d = root / "af3_inputs" / cond
        d.mkdir(parents=True, exist_ok=True)
        for old in d.glob("*.json"):   # targets dropped since the last export must not be run
            old.unlink()
        for r in mvp.to_dict("records"):
            (d / f"{target_id(r)}.json").write_text(json.dumps(af3_input(r, cfg["seeds"], msa)))
        (d / "order.txt").write_text("".join(f"{target_id(r)}.json\n" for r in mvp.to_dict("records")),
                                     newline="\n")


def _versions() -> dict:
    import gemmi, requests  # noqa: E401
    return {"rnadata": __version__, "python": platform.python_version(), "gemmi": gemmi.__version__,
            "pandas": pd.__version__, "requests": requests.__version__}


def _same_content(a: Path, b: Path) -> bool:
    """True if b exists with the same (decompressed) content as a: a re-extracted chain differs
    only in its gzip timestamp, and rewriting it would show as a change in git."""
    if not b.exists():
        return False
    try:
        return gzip.decompress(a.read_bytes()) == gzip.decompress(b.read_bytes())
    except OSError:
        return a.read_bytes() == b.read_bytes()


def write_outputs(meta: pd.DataFrame, excl: pd.DataFrame, flow: list[tuple], cfg: dict,
                  results_dir: str | Path = "results", tool_versions: dict | None = None) -> None:
    res = Path(results_dir)
    res.mkdir(parents=True, exist_ok=True)
    meta = meta.drop(columns=[c for c in ("observed_idx",) if c in meta.columns])
    meta.to_csv(res / "metadata.tsv", **TSV)
    excl.to_csv(res / "exclusions.tsv", **TSV)
    pd.DataFrame(flow, columns=["stage", "rule", "n_remaining"]).to_csv(res / "flow_counts.tsv", **TSV)
    meta[meta["split"].isin(["test", "grey"])].to_csv(res / "targets_all.tsv", **TSV)
    meta[meta["split"] == "reference"].to_csv(res / "reference.tsv", **TSV)
    mvp = select_mvp(meta, frozen_targets(cfg))
    mvp.to_csv(res / "targets_mvp.tsv", **TSV)
    with open(res / "targets_mvp.fasta", "w", encoding="utf-8", newline="\n") as fh:
        for r in mvp.to_dict("records"):
            fh.write(f">{target_id(r)}\n{r['seqres_seq']}\n")

    root = cache_dir(cfg)
    # native structures of the MVP targets, small enough to share through git (results/natives)
    nat = res / "natives"
    nat.mkdir(exist_ok=True)
    wanted = {f"{target_id(r)}.pdb.gz" for r in mvp.to_dict("records")}
    ext_list = cfg.get("extended_targets")   # natives of the extended targets are kept too
    if ext_list and (Path(ext_list) if Path(ext_list).is_absolute() else REPO_ROOT / ext_list).exists():
        from .targets import read_frozen_extended
        p = Path(ext_list) if Path(ext_list).is_absolute() else REPO_ROOT / ext_list
        wanted |= {f"{t}.pdb.gz" for t in read_frozen_extended(p)}
    for old in nat.glob("*.pdb.gz"):
        if old.name not in wanted:
            old.unlink()
    if "structure_path" in mvp.columns:
        for r in mvp.to_dict("records"):
            src, dst = root / str(r["structure_path"]), nat / f"{target_id(r)}.pdb.gz"
            if r["structure_path"] and src.is_file() and not _same_content(src, dst):
                shutil.copyfile(src, dst)

    write_af3_inputs(mvp, cfg, root)

    cand = root / CANDIDATES_NAME
    query_info = {}
    if cand.exists():
        c = json.loads(cand.read_text(encoding="utf-8"))
        query_info = {"query": c["query"], "query_timestamp": c["timestamp"],
                      "n_candidate_entities": c["n_entities"]}
    prov = {
        "exported": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "primary_cutoff": primary_cutoff(cfg).isoformat(),
        "cutoffs": {m: d.isoformat() for m, d in model_cutoffs(cfg).items()},
        "filters": cfg["filters"], "reference": cfg["reference"], "seeds": cfg["seeds"],
        "rfam_release": cfg.get("rfam_release"),
        "counts": {"metadata_rows": len(meta), "exclusions": len(excl), "mvp_targets": len(mvp)},
        "versions": {**_versions(), **(tool_versions or {})},
        **query_info,
    }
    (res / "provenance.json").write_text(json.dumps(prov, indent=2, default=str), encoding="utf-8")
