"""Inputs and outputs of the co-folding models run on the MVP targets.

Every model gets the same thing AF3 got: the target's SEQRES sequence as one RNA chain, no MSA,
no templates, seeds from config/dataset.yaml (5 samples per seed). Non-ACGU letters are sent as N.

    write_inputs(model, targets, out_dir)        one input file per target + order.txt
    collect_predictions(model, raw_dir, ...)     top-ranked prediction per target -> results/<model>/
    collect_runs(run_root, model)                runtime, GPU memory and errors -> <model>_runs.tsv

Raw output layout written by models/<model>/run.sh (under $PRED_OUT/<model>/raw/<target>/):
    boltz2     seed_<s>/boltz_results_<t>/predictions/<t>/<t>_model_<k>.cif + confidence_<t>_model_<k>.json
    chai1      seed_<s>/pred.model_idx_<k>.cif + scores.model_idx_<k>.npz
    protenix   <t>/seed_<s>/predictions/<t>_sample_<k>.cif + <t>_summary_confidence_sample_<k>.json
    openfold3  <t>/seed_<s>/<t>_seed_<s>_sample_<k>_model.cif + ..._confidences_aggregated.json
"""
from __future__ import annotations

import gzip
import json
import re
import shutil
from pathlib import Path

import pandas as pd

from .af3_log import RE_OOM, _read_mem

MODELS = ("boltz2", "chai1", "protenix", "openfold3")
SUFFIX = {"boltz2": ".yaml", "chai1": ".fasta", "protenix": ".json", "openfold3": ".json"}
PRED_COLUMNS = ["target_id", "model", "seed", "sample", "ranking_score", "ptm", "plddt",
                "n_predictions", "source"]
RUN_COLUMNS = ["target_id", "model", "unit", "status", "exit_code", "attempt", "wall_s",
               "first_in_job", "peak_gpu_mem_mib", "gpu_model", "job", "stderr_tail"]


def rna_sequence(seq: str) -> str:
    return "".join(c if c in "ACGU" else "N" for c in str(seq).upper())


def target_id(row) -> str:
    return f"{row['pdb_id']}_{row['label_asym_id']}"


def input_text(model: str, tid: str, seq: str) -> str:
    """The input file for one target, in the model's own format (single RNA chain "A")."""
    seq = rna_sequence(seq)
    if model == "boltz2":   # no msa field: Boltz-2 uses MSAs for proteins only
        return f"version: 1\nsequences:\n  - rna:\n      id: A\n      sequence: {seq}\n"
    if model == "chai1":
        return f">rna|name={tid}\n{seq}\n"
    if model == "protenix":
        return json.dumps([{"name": tid, "sequences": [{"rnaSequence": {"sequence": seq, "count": 1}}]}])
    if model == "openfold3":
        # Chain fields are validated strictly (0.5.1 forbids extra keys). No MSA paths and the MSA
        # server off (models/openfold3/model.sh) -> OpenFold3 uses a query-only MSA, like AF3.
        return json.dumps({"queries": {tid: {"chains": [
            {"molecule_type": "rna", "chain_ids": "A", "sequence": seq}]}}})
    raise ValueError(f"unknown model {model!r}; expected one of {MODELS}")


def write_inputs(model: str, targets: pd.DataFrame, out_dir: str | Path) -> int:
    """<out_dir>/<target><suffix> for every target, plus a length-sorted order.txt."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob(f"*{SUFFIX[model]}"):   # targets dropped since the last export must not run
        old.unlink()
    t = targets.sort_values(["length", "pdb_id"]) if "length" in targets.columns else targets
    names = []
    for r in t.to_dict("records"):
        tid = target_id(r)
        (out / f"{tid}{SUFFIX[model]}").write_text(input_text(model, tid, r["seqres_seq"]),
                                                    encoding="utf-8", newline="\n")
        names.append(tid)
    (out / "order.txt").write_text("".join(f"{n}\n" for n in names), newline="\n")
    return len(names)


# ---- reading predictions ---------------------------------------------------------------------

def _plddt_0_100(x) -> float | None:
    if x is None:
        return None
    x = float(x)
    return round(x * 100 if x <= 1.0 else x, 2)


def _mean_bfactor(cif: Path) -> float | None:
    try:
        import gemmi
        st = gemmi.read_structure(str(cif))
        b = [a.b_iso for ch in st[0] for r in ch for a in r]
        return sum(b) / len(b) if b else None
    except Exception:  # noqa: BLE001 - confidence is optional, the structure is what matters
        return None


def _seed_from_path(p: Path) -> int | None:
    for part in reversed(p.parts):
        m = re.fullmatch(r"seed_(\d+)", part)
        if m:
            return int(m.group(1))
    return None


def find_predictions(model: str, target_dir: str | Path, tid: str) -> list[dict]:
    """Every sample written for one target: seed, sample, cif path and the model's own scores."""
    d = Path(target_dir)
    rows: list[dict] = []
    if not d.is_dir():
        return rows
    if model == "boltz2":
        for f in d.rglob(f"confidence_{tid}_model_*.json"):
            k = int(re.search(r"_model_(\d+)\.json$", f.name).group(1))
            c = json.loads(f.read_text())
            rows.append(dict(seed=_seed_from_path(f), sample=k, cif=f.parent / f"{tid}_model_{k}.cif",
                             ranking_score=c.get("confidence_score"), ptm=c.get("ptm"),
                             plddt=_plddt_0_100(c.get("complex_plddt"))))
    elif model == "chai1":
        import numpy as np
        for f in d.rglob("scores.model_idx_*.npz"):
            k = int(re.search(r"model_idx_(\d+)\.npz$", f.name).group(1))
            s = np.load(f)
            cif = f.parent / f"pred.model_idx_{k}.cif"
            rows.append(dict(seed=_seed_from_path(f), sample=k, cif=cif,
                             ranking_score=float(np.ravel(s["aggregate_score"])[0]),
                             ptm=float(np.ravel(s["ptm"])[0]) if "ptm" in s else None,
                             plddt=_plddt_0_100(_mean_bfactor(cif))))
    elif model == "protenix":
        # protenix 2.0: .../<t>/seed_<s>/predictions/<t>_summary_confidence_sample_<rank>.json
        # (older releases also put the seed in the file name: <t>_<s>_summary_confidence_...)
        for f in d.rglob("*_summary_confidence_sample_*.json"):
            m = re.search(r"_summary_confidence_sample_(\d+)\.json$", f.name)
            if not m:
                continue
            k, seed = int(m.group(1)), _seed_from_path(f)
            if seed is None:
                s = re.search(r"_(\d+)_summary_confidence_sample_", f.name)
                seed = int(s.group(1)) if s else None
            c = json.loads(f.read_text())
            cif = f.with_name(f.name.replace("_summary_confidence_sample_", "_sample_")
                              .replace(".json", ".cif"))
            rows.append(dict(seed=seed, sample=k, cif=cif, ranking_score=c.get("ranking_score"),
                             ptm=c.get("ptm"), plddt=_plddt_0_100(c.get("plddt"))))
    elif model == "openfold3":
        for f in d.rglob("*_confidences_aggregated.json"):
            m = re.search(r"_seed_(\d+)_sample_(\d+)_confidences_aggregated\.json$", f.name)
            if not m:
                continue
            c = json.loads(f.read_text())
            cif = f.with_name(f.name.replace("_confidences_aggregated.json", "_model.cif"))
            rows.append(dict(seed=int(m.group(1)), sample=int(m.group(2)), cif=cif,
                             ranking_score=c.get("sample_ranking_score", c.get("ranking_score")),
                             ptm=c.get("ptm"),
                             plddt=_plddt_0_100(c.get("avg_plddt"))))
    else:
        raise ValueError(f"unknown model {model!r}")
    return [r for r in rows if Path(r["cif"]).exists()]


def best_prediction(rows: list[dict]) -> dict | None:
    """The sample the model itself ranks first (never chosen by comparing with the native).
    Ranked by the model's ranking score; pTM, then pLDDT, only if a model wrote no ranking score."""
    for key in ("ranking_score", "ptm", "plddt"):
        ranked = [r for r in rows if r.get(key) is not None]
        if ranked:
            return max(ranked, key=lambda r: (float(r[key]), -(r["seed"] or 0), -r["sample"]))
    return None


def collect_predictions(model: str, raw_dir: str | Path, targets: list[str],
                        out_dir: str | Path) -> pd.DataFrame:
    """Copy each target's top-ranked model to <out_dir>/models/<target>.cif.gz and write
    <out_dir>/predictions.tsv (one row per target; targets without output have no row)."""
    out = Path(out_dir)
    (out / "models").mkdir(parents=True, exist_ok=True)
    rows = []
    for tid in targets:
        found = find_predictions(model, Path(raw_dir) / tid, tid)
        best = best_prediction(found)
        if best is None:
            continue
        dst = out / "models" / f"{tid}.cif.gz"
        with open(best["cif"], "rb") as src, gzip.GzipFile(dst, "wb", mtime=0) as gz:
            shutil.copyfileobj(src, gz)
        rows.append({"target_id": tid, "model": model, "seed": best["seed"], "sample": best["sample"],
                     "ranking_score": best["ranking_score"], "ptm": best["ptm"],
                     "plddt": best["plddt"], "n_predictions": len(found),
                     "source": str(Path(best["cif"]).relative_to(raw_dir)).replace("\\", "/")})
    df = pd.DataFrame(rows, columns=PRED_COLUMNS)
    df.to_csv(out / "predictions.tsv", sep="\t", index=False)
    return df


# ---- runtime, GPU memory, errors -------------------------------------------------------------

def _status(exit_code: int, log_text: str) -> str:
    if exit_code == 0:
        return "ok"
    if RE_OOM.search(log_text):
        return "oom"
    if exit_code == 124:
        return "timeout"
    return "error"


def collect_runs(run_root: str | Path, model: str, out_path: str | Path | None = None) -> pd.DataFrame:
    """One row per work unit (a target, or a target and seed) from the job folders written by
    models/common.sh: timing.tsv, mem.log, logs/. A unit run in several jobs keeps its first
    successful job; a unit that never succeeded keeps its latest one."""
    run_root = Path(run_root)
    rows = []
    for job in sorted(run_root.glob("job_*")):
        timing_path = job / "timing.tsv"
        if not timing_path.exists():
            continue
        timing = pd.read_csv(timing_path, sep="\t", dtype={"target": str, "unit": str, "log": str})
        mem = _read_mem(job / "mem.log")
        first = timing.iloc[0][["target", "unit"]].tolist() if len(timing) else None
        last = timing.sort_values("attempt").drop_duplicates(["target", "unit"], keep="last")
        for t in last.itertuples():
            log_path = job / "logs" / str(t.log)
            text = log_path.read_text(errors="replace") if log_path.exists() else ""
            window = mem[(mem["t"] >= t.start) & (mem["t"] <= t.end)]["mib"]
            status = _status(int(t.exit_code), text)
            rows.append({"target_id": t.target, "model": model, "unit": t.unit, "status": status,
                         "exit_code": int(t.exit_code), "attempt": int(t.attempt),
                         "wall_s": round(t.end - t.start, 2),
                         "first_in_job": [t.target, t.unit] == first,
                         "peak_gpu_mem_mib": int(window.max()) if len(window) else None,
                         "gpu_model": t.gpu_model, "job": job.name,
                         "stderr_tail": "" if status == "ok" else "\n".join(text.strip().splitlines()[-20:])})
    df = pd.DataFrame(rows, columns=RUN_COLUMNS)
    keep = []
    for _, g in df.groupby(["target_id", "unit"], sort=False):
        ok = sorted(g.loc[g["status"] == "ok", "job"].unique())
        keep.append(g[g["job"] == (ok[0] if ok else sorted(g["job"].unique())[-1])])
    df = pd.concat(keep, ignore_index=True) if keep else df
    df["peak_gpu_mem_mib"] = df["peak_gpu_mem_mib"].astype("Int64")
    if out_path is not None:
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_path, sep="\t", index=False)
    return df
