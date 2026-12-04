"""Turn AF3 job directories (written by models/af3/run_af3.sbatch) into af3_runs.tsv.

Job dir layout: timing.tsv (target, start, end, exit_code, gpu_model, attempt),
mem.log ("<epoch>, <MiB used>" every 500 ms), logs/<target>.log (AF3 stdout+stderr),
optional ../versions.txt (key=value: af3_version, weights_sha256).
The timing regexes follow run_alphafold.py's "... took X seconds" lines; re-check them
against the real smoke-test log.
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

RE_FEAT = re.compile(r"Featurising data .*? took ([\d.]+) seconds")
RE_INFER = re.compile(r"Running model inference with seed (\d+) took ([\d.]+) seconds")
RE_MSA_CHAIN = re.compile(r"Running data pipeline for chain \S+ took ([\d.]+) seconds")
RE_MSA_ANY = re.compile(r"data pipeline[^\n]*? took ([\d.]+) seconds")
RE_OOM = re.compile(r"RESOURCE_EXHAUSTED|out of memory|\bOOM\b", re.IGNORECASE)

COLUMNS = ["target_id", "condition", "seed", "status", "exit_code", "attempt", "t_msa_s",
           "t_featurise_s", "t_inference_s", "wall_s", "first_in_job", "peak_gpu_mem_mib",
           "gpu_model", "output_mb", "af3_version", "weights_sha256", "job", "stderr_tail"]


def parse_af3_log(text: str) -> dict:
    msa = RE_MSA_CHAIN.findall(text) or RE_MSA_ANY.findall(text)
    return {
        "t_featurise_s": sum(float(x) for x in RE_FEAT.findall(text)),
        "t_inference_s": {int(s): float(t) for s, t in RE_INFER.findall(text)},
        "t_msa_s": sum(float(x) for x in msa),
        "oom": bool(RE_OOM.search(text)),
        "stderr_tail": "\n".join(text.strip().splitlines()[-20:]),
    }


def _read_mem(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame(columns=["t", "mib"])
    rows = []
    for line in path.read_text().splitlines():
        try:
            t, mib = line.split(",")[:2]
            rows.append((float(t), float(mib)))
        except ValueError:
            continue
    return pd.DataFrame(rows, columns=["t", "mib"])


def _versions(run_root: Path) -> dict:
    p = run_root / "versions.txt"
    if not p.exists():
        return {}
    return dict(line.split("=", 1) for line in p.read_text().splitlines() if "=" in line)


def _dir_mb(path: Path) -> float | None:
    if not path.exists():
        return None
    return round(sum(f.stat().st_size for f in path.rglob("*") if f.is_file()) / 2**20, 2)


def _one_run_per_target(df: pd.DataFrame) -> pd.DataFrame:
    """A target predicted in several jobs keeps the rows of its first successful job (job names
    sort chronologically); a target that never succeeded keeps its latest job."""
    if df.empty:
        return df
    keep = []
    for _, g in df.groupby("target_id", sort=False):
        ok_jobs = sorted(g.loc[g["status"] == "ok", "job"].unique())
        job = ok_jobs[0] if ok_jobs else sorted(g["job"].unique())[-1]
        keep.append(g[g["job"] == job])
    return pd.concat(keep, ignore_index=True)


def collect(run_root: str | Path, condition: str, predictions_dir: str | Path | None = None,
            out_name: str = "af3_runs.tsv") -> pd.DataFrame:
    run_root = Path(run_root)
    vers = _versions(run_root)
    rows = []
    for job in sorted(run_root.glob("job_*")):
        timing = pd.read_csv(job / "timing.tsv", sep="\t")
        if "attempt" not in timing.columns:
            timing["attempt"] = 1
        mem = _read_mem(job / "mem.log")
        first_target = timing.iloc[0]["target"] if len(timing) else None
        last = timing.sort_values("attempt").drop_duplicates("target", keep="last")
        for t in last.itertuples():
            suffix = "" if t.attempt == 1 else f".attempt{t.attempt}"
            log_path = job / "logs" / f"{t.target}{suffix}.log"
            p = parse_af3_log(log_path.read_text(errors="replace") if log_path.exists() else "")
            window = mem[(mem["t"] >= t.start) & (mem["t"] <= t.end)]["mib"]
            peak = int(window.max()) if len(window) else None
            if t.exit_code == 0 and p["t_inference_s"]:
                status = "ok"
            elif p["oom"]:
                status = "oom"
            elif t.exit_code == 124:
                status = "timeout"
            else:
                status = "error"
            out_mb = None
            if predictions_dir:   # AF3 v3.0.5 keeps the name's case; older versions lowercase it
                for name in (str(t.target), str(t.target).lower()):
                    out_mb = _dir_mb(Path(predictions_dir) / name)
                    if out_mb is not None:
                        break
            seeds = p["t_inference_s"] or {None: None}
            first_seed = min((k for k in seeds if k is not None), default=None)
            for seed, t_inf in seeds.items():
                rows.append({
                    "target_id": t.target, "condition": condition, "seed": seed, "status": status,
                    "exit_code": t.exit_code, "attempt": t.attempt, "t_msa_s": p["t_msa_s"],
                    "t_featurise_s": p["t_featurise_s"], "t_inference_s": t_inf,
                    "wall_s": round(t.end - t.start, 2),
                    # JIT compilation is included in the first seed of the first target of a job
                    "first_in_job": t.target == first_target and seed == first_seed,
                    "peak_gpu_mem_mib": peak, "gpu_model": t.gpu_model, "output_mb": out_mb,
                    "af3_version": vers.get("af3_version"), "weights_sha256": vers.get("weights_sha256"),
                    "job": job.name, "stderr_tail": p["stderr_tail"] if status != "ok" else "",
                })
    df = _one_run_per_target(pd.DataFrame(rows, columns=COLUMNS))
    for col in ("seed", "peak_gpu_mem_mib", "exit_code", "attempt"):
        df[col] = df[col].astype("Int64")
    df.to_csv(run_root / out_name, sep="\t", index=False)
    return df


def find_prediction_dir(predictions_dir: str | Path, target: str) -> Path | None:
    """AF3's output folder for a target, in the order run_af3.sbatch looks: the name with its case
    kept (v3.0.5), lowercased (older versions), then with a timestamp (folder already existed)."""
    predictions_dir = Path(predictions_dir)
    for name in (target, target.lower()):
        for d in [predictions_dir / name, *sorted(predictions_dir.glob(f"{name}_2*"))]:
            if d.is_dir() and any(d.glob("*_model.cif")):
                return d
    return None


def copy_top_models(runs: pd.DataFrame, predictions_dir: str | Path, out_dir: str | Path) -> int:
    """For every target that ran ok: AF3's top-ranked model (gzipped), summary confidences and
    ranking scores -> out_dir/<target>/<target>_*. Targets already copied are left as they are.
    Returns the number of targets copied now."""
    import gzip
    import shutil
    n = 0
    for tid in runs.loc[runs["status"] == "ok", "target_id"].astype(str).unique():
        dst = Path(out_dir) / tid
        if (dst / f"{tid}_model.cif.gz").exists():
            continue
        src = find_prediction_dir(predictions_dir, tid)
        if src is None:
            continue
        dst.mkdir(parents=True, exist_ok=True)
        tmp = dst / f"{tid}_model.cif.gz.tmp"
        with open(next(src.glob("*_model.cif")), "rb") as fi, \
                gzip.GzipFile(tmp, "wb", mtime=0) as fo:
            shutil.copyfileobj(fi, fo)
        for suffix in ("_summary_confidences.json", "_ranking_scores.csv"):
            f = next(src.glob(f"*{suffix}"), None)
            if f is not None:
                shutil.copyfile(f, dst / f"{tid}{suffix}")
        tmp.replace(dst / f"{tid}_model.cif.gz")
        n += 1
    return n
