"""Accuracy of each model's top-ranked prediction against the native chain (US-align TM-score).

US-align -mol RNA -TMscore 1: residues are paired by position (prediction and native share the
SEQRES numbering), the prediction is superposed on the native, and the TM-score is normalised by
the native's length. TM > 0.45 = same RNA fold (strictly greater: a TM of exactly 0.45 is not a right fold).

Option A: each model is judged only on the targets new to it (column new_to_model): the MVP targets
released on/after its own training cutoff, plus its extended targets (src/rnadata/targets.py).

results/<model>/scores.tsv is the complete per-model table, one row per target with a prediction:
accuracy (tm, rmsd, right_fold), the model's own confidence for that prediction (ranking_score,
ptm, plddt), the target's similarity to what the model could have trained on (cutoff, max_seqid,
max_tm, max_tm_ref, similarity_group, from results/similarity_by_model.tsv) and whether the model
beats copying the most similar earlier structure (beats_nearest: tm > max_tm).
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from .config import REPO_ROOT, model_cutoffs
from .tools import run_tool

RESULTS = REPO_ROOT / "results"
GOOD_FOLD = 0.45
# similarity groups by max_tm: no earlier structure with the same fold / related fold / near-copy.
# No target has a max_tm of exactly 0.45 or 0.70, so the boundary side does not matter (a fold is the
# same when TM > 0.45, so strictly "novel" is max_tm <= 0.45).
GROUPS = [(0.0, 0.45, "novel"), (0.45, 0.70, "related"), (0.70, float("inf"), "seen")]
COLUMNS = ["target_id", "model", "target_set", "length", "context", "clu90", "new_to_model",
           "tm", "rmsd", "right_fold", "beats_nearest", "ranking_score", "ptm", "plddt",
           "cutoff", "max_seqid", "max_tm", "max_tm_ref", "similarity_group"]


def prediction_path(model: str, tid: str, results: Path = RESULTS) -> Path:
    if model == "af3":   # AF3 keeps its own layout (results/af3/single_seq/<target>/)
        return results / "af3" / "single_seq" / tid / f"{tid}_model.cif.gz"
    return results / model / "models" / f"{tid}.cif.gz"


def parse_tm_rmsd(outfmt2: str) -> tuple[float, float]:
    """(TM-score normalised by the second structure = the native, RMSD) from -outfmt 2."""
    for line in outfmt2.splitlines():
        if line.strip() and not line.startswith("#"):
            f = line.split("\t")
            return float(f[3]), float(f[4])
    raise ValueError("no result line in US-align output")


def similarity_group(max_tm) -> str | None:
    if max_tm is None or pd.isna(max_tm):
        return None
    return next(name for lo, hi, name in GROUPS if lo <= float(max_tm) < hi)


def new_to_model(targets: pd.DataFrame, model: str, cfg: dict) -> pd.Series:
    """True for the targets the model is evaluated on (see targets.in_model_set)."""
    from .targets import in_model_set
    return in_model_set(targets, model, model_cutoffs(cfg)[model])


def confidences(model: str, tids: list[str], results: Path = RESULTS) -> pd.DataFrame:
    """The model's own confidence in its top-ranked prediction: ranking_score, ptm, plddt (0-100).
    AF3: its summary_confidences.json and the mean B-factor (= pLDDT) of the model.
    Other models: results/<model>/predictions.tsv (written by rnadata model-collect)."""
    cols = ["target_id", "ranking_score", "ptm", "plddt"]
    if model != "af3":
        p = results / model / "predictions.tsv"
        if not p.exists():
            return pd.DataFrame(columns=cols)
        return pd.read_csv(p, sep="\t", dtype={"target_id": str}).reindex(columns=cols)
    from .models import _mean_bfactor
    rows = []
    for tid in tids:
        d = results / "af3" / "single_seq" / tid
        conf = next(d.glob("*summary_confidences.json"), None)
        c = json.loads(conf.read_text()) if conf else {}
        plddt = _mean_bfactor(d / f"{tid}_model.cif.gz")
        rows.append({"target_id": tid, "ranking_score": c.get("ranking_score"), "ptm": c.get("ptm"),
                     "plddt": round(plddt, 2) if plddt is not None else None})
    return pd.DataFrame(rows, columns=cols)


def model_similarity(model: str, results: Path = RESULTS) -> pd.DataFrame:
    """The model's rows of results/similarity_by_model.tsv (its own cutoff)."""
    cols = ["target_id", "cutoff", "max_seqid", "max_tm", "max_tm_ref"]
    p = results / "similarity_by_model.tsv"
    if not p.exists():
        return pd.DataFrame(columns=cols)
    s = pd.read_csv(p, sep="\t", dtype={"target_id": str, "cutoff": str})
    return s.loc[s["model"] == model].reindex(columns=cols)


def score_model(model: str, targets: pd.DataFrame, cfg: dict, results: Path = RESULTS,
                rescore: bool = False) -> pd.DataFrame:
    """results/<model>/scores.tsv: one row per target with a prediction (columns: COLUMNS).
    US-align runs only for targets not in the previous scores.tsv, unless rescore."""
    targets = targets.reset_index(drop=True)
    tids = (targets["pdb_id"].astype(str) + "_" + targets["label_asym_id"].astype(str)).tolist()
    new = dict(zip(tids, new_to_model(targets, model, cfg)))
    path = results / model / "scores.tsv"
    old = {}
    if path.exists() and not rescore:
        prev = pd.read_csv(path, sep="\t", dtype={"target_id": str})
        old = {r.target_id: (r.tm, r.rmsd) for r in prev.itertuples() if pd.notna(r.tm)}
    rows = []
    for i, tid in enumerate(tids):
        pred, native = prediction_path(model, tid, results), results / "natives" / f"{tid}.pdb.gz"
        if not (pred.exists() and native.exists()):
            continue
        if tid in old:
            tm, rmsd = old[tid]
        else:
            out = run_tool(cfg, "usalign", [pred, native, "-mol", "RNA", "-TMscore", 1, "-outfmt", 2]).stdout
            tm, rmsd = parse_tm_rmsd(out)
        t = targets.iloc[i]
        rows.append({"target_id": tid, "model": model, "target_set": t.get("target_set", "mvp"),
                     "length": t.get("length"), "context": t.get("context"), "clu90": t.get("clu90"),
                     "new_to_model": bool(new[tid]), "tm": tm, "rmsd": rmsd,
                     "right_fold": tm > GOOD_FOLD})
    df = pd.DataFrame(rows, columns=COLUMNS[:10])
    df = df.merge(confidences(model, df["target_id"].tolist(), results), on="target_id", how="left")
    df = df.merge(model_similarity(model, results), on="target_id", how="left")
    df["similarity_group"] = df["max_tm"].map(similarity_group)
    df["beats_nearest"] = (df["tm"] > df["max_tm"]).where(df["max_tm"].notna())
    df = df[COLUMNS]
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n")
    return df
