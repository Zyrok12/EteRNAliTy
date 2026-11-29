"""Stage 5: stream each entry's mmCIF into memory and write only the cleaned RNA chain.

Cleaned chain file: model 1, no hydrogens / waters / ligands, altloc A, chain renamed "A",
residues renumbered to label_seq_id (1-based SEQRES index), modified residues as ATOM.
"""
from __future__ import annotations

import csv
import gzip
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import gemmi
import pandas as pd

from .config import cache_dir
from .filters import EXCL_COLUMNS, exclusion
from .rcsb import FILE_URL, session

DONE_NAME = "extract_done.tsv"
DONE_COLS = ["pdb_id", "label_asym_id", "status", "rule_code", "observed_value",
             "n_observed", "coverage", "observed_seq", "n_models_in_file", "structure_path"]


def fetch_cif(pdb_id: str, sess) -> str:
    r = sess.get(FILE_URL.format(pdb_id=pdb_id), timeout=300)
    r.raise_for_status()
    return gzip.decompress(r.content).decode("utf-8")


def _one_letter(name: str) -> str:
    info = gemmi.find_tabulated_residue(name)
    code = info.one_letter_code.upper() if info is not None else " "
    return code if code in "ACGU" else "N"


def read_structure(cif_text: str) -> gemmi.Structure:
    st = gemmi.make_structure_from_block(gemmi.cif.read_string(cif_text).sole_block())
    st.setup_entities()
    return st


def extract_chain(cif_text: str | gemmi.Structure, label_asym_id: str,
                  seqres_len: int) -> tuple[gemmi.Structure | None, dict]:
    st = cif_text if isinstance(cif_text, gemmi.Structure) else read_structure(cif_text)
    n_models = len(st)
    model = st[0]
    picked = [res for ch in model for res in ch
              if res.subchain == label_asym_id and res.label_seq is not None]
    out = gemmi.Structure()
    out.name = st.name
    out.add_model(gemmi.Model(1))
    chain = gemmi.Chain("A")
    for res in picked:
        r = gemmi.Residue()
        r.name, r.het_flag, r.subchain = res.name, "A", "A"
        r.entity_type = gemmi.EntityType.Polymer
        r.seqid = gemmi.SeqId(res.label_seq, " ")
        r.label_seq = res.label_seq
        seen = set()
        for atom in res:
            if atom.is_hydrogen() or atom.name in seen:   # keep first altloc only
                continue
            if atom.altloc not in ("\0", "A"):
                continue
            seen.add(atom.name)
            a = gemmi.Atom()
            a.name, a.element, a.pos = atom.name, atom.element, atom.pos
            a.occ, a.b_iso = atom.occ, atom.b_iso
            a.serial = atom.serial
            r.add_atom(a)
        if len(r):
            chain.add_residue(r)
    observed = [r for r in chain if r.find_atom("C4'", "*") is not None]
    stats = {
        "n_observed": len(observed),
        "coverage": round(len(observed) / seqres_len, 4) if seqres_len else 0.0,
        "observed_idx": [r.seqid.num for r in observed],
        "observed_seq": "".join(_one_letter(r.name) for r in observed),
        "n_models_in_file": n_models,
    }
    if not len(chain):
        return None, stats
    out[0].add_chain(chain)
    out.setup_entities()
    return out, stats


def write_chain(st: gemmi.Structure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with gzip.open(tmp, "wt", newline="\n") as fh:   # same bytes on Windows and Linux
        fh.write(st.make_pdb_string())
    tmp.replace(path)


def _load_done(path: Path) -> dict[tuple[str, str], dict]:
    if not path.exists():
        return {}
    with open(path, encoding="utf-8", newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        # a run killed mid-write can leave a truncated last line: ignore it, it is redone
        return {(r["pdb_id"], r["label_asym_id"]): r for r in rows
                if r.get("status") in ("kept", "excluded") and r.get(DONE_COLS[-1]) is not None}


def _process_entry(pdb_id: str, rows: list[dict], cfg: dict, root: Path, fetch, sess) -> list[dict]:
    """Return one DONE record per chain of this entry; never raises."""
    def rec(row, status, code=None, obs=None, **kw):
        base = {c: "" for c in DONE_COLS}
        base.update(pdb_id=pdb_id, label_asym_id=row["label_asym_id"], status=status,
                    rule_code=code or "", observed_value="" if obs is None else obs, **kw)
        return base
    try:
        text = fetch(pdb_id, sess)
    except Exception as exc:  # noqa: BLE001 - every failure becomes a logged exclusion
        return [rec(r, "excluded", "DOWNLOAD_FAILED", type(exc).__name__) for r in rows]
    try:
        st = read_structure(text)
    except Exception as exc:  # noqa: BLE001
        return [rec(r, "excluded", "PARSE_ERROR", type(exc).__name__) for r in rows]
    out = []
    cov_min = cfg["filters"]["coverage_min"]
    for r in rows:
        try:
            chain_st, s = extract_chain(st, r["label_asym_id"], int(r["length"]))
        except Exception as exc:  # noqa: BLE001
            out.append(rec(r, "excluded", "PARSE_ERROR", type(exc).__name__))
            continue
        seqres = r.get("seqres_seq")
        if isinstance(seqres, str) and seqres:   # parent-mapped one-letter codes from SEQRES
            s["observed_seq"] = "".join(seqres[i - 1] if 0 < i <= len(seqres) else "N"
                                        for i in s["observed_idx"])
        fields = dict(n_observed=s["n_observed"], coverage=s["coverage"],
                      observed_seq=s["observed_seq"], n_models_in_file=s["n_models_in_file"])
        if chain_st is None or s["coverage"] < cov_min:
            out.append(rec(r, "excluded", "LOW_COVERAGE", s["coverage"], **fields))
            continue
        rel = f"chains/{pdb_id}_{r['label_asym_id']}.pdb.gz"
        write_chain(chain_st, root / rel)
        out.append(rec(r, "kept", structure_path=rel, **fields))
    return out


def run_extract(df: pd.DataFrame, cfg: dict, workers: int = 4,
                fetch=fetch_cif) -> tuple[pd.DataFrame, pd.DataFrame]:
    root = cache_dir(cfg)
    done_path = root / DONE_NAME
    done = _load_done(done_path)
    todo: dict[str, list[dict]] = {}
    for r in df.to_dict("records"):
        if (r["pdb_id"], r["label_asym_id"]) not in done:
            todo.setdefault(r["pdb_id"], []).append(r)
    new_file = not done_path.exists()
    with open(done_path, "a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=DONE_COLS, delimiter="\t")
        if new_file:
            w.writeheader()
        sess = session()
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = [pool.submit(_process_entry, pid, rows, cfg, root, fetch, sess)
                    for pid, rows in todo.items()]
            for fut in as_completed(futs):
                for rec in fut.result():
                    w.writerow(rec)
                    done[(rec["pdb_id"], rec["label_asym_id"])] = rec
                fh.flush()
    kept, excl = [], []
    for r in df.to_dict("records"):
        d = done[(r["pdb_id"], r["label_asym_id"])]
        if d["status"] == "kept":
            kept.append({**r, "n_observed": int(d["n_observed"]), "coverage": float(d["coverage"]),
                         "observed_seq": d["observed_seq"],
                         "n_models_in_file": int(d["n_models_in_file"]),
                         "structure_path": d["structure_path"]})
        else:
            excl.append(exclusion(r, 5, d["rule_code"], d["observed_value"] or None,
                                  cfg["filters"]["coverage_min"] if d["rule_code"] == "LOW_COVERAGE" else None))
    return pd.DataFrame(kept), pd.DataFrame(excl, columns=EXCL_COLUMNS)
