"""Accuracy of each model's top-ranked prediction against the native chain (US-align TM-score).

US-align -mol RNA -TMscore 1: residues are paired by position (prediction and native share the
SEQRES numbering), the prediction is superposed on the native, and the TM-score is normalised by
the native's length. TM >= 0.45 = same RNA fold.

Option A: each model is judged only on the targets new to it (deposited on/after its own training
cutoff, column new_to_model). Its similarity values are in results/similarity_by_model.tsv.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from .config import REPO_ROOT, model_cutoffs
from .tools import run_tool

RESULTS = REPO_ROOT / "results"
GOOD_FOLD = 0.45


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


def new_to_model(targets: pd.DataFrame, model: str, cfg: dict) -> pd.Series:
    """True where the target was deposited on/after the model's training cutoff."""
    cut = model_cutoffs(cfg)[model].isoformat()
    return targets["deposit_date"].fillna("").astype(str) >= cut


def score_model(model: str, targets: pd.DataFrame, cfg: dict, results: Path = RESULTS) -> pd.DataFrame:
    """results/<model>/scores.tsv: one row per target with a prediction."""
    tids = targets["pdb_id"].astype(str) + "_" + targets["label_asym_id"].astype(str)
    new = dict(zip(tids, new_to_model(targets, model, cfg)))
    rows = []
    for tid in tids:
        pred, native = prediction_path(model, tid, results), results / "natives" / f"{tid}.pdb.gz"
        if not (pred.exists() and native.exists()):
            continue
        out = run_tool(cfg, "usalign", [pred, native, "-mol", "RNA", "-TMscore", 1, "-outfmt", 2]).stdout
        tm, rmsd = parse_tm_rmsd(out)
        rows.append({"target_id": tid, "model": model, "tm": tm, "rmsd": rmsd,
                     "right_fold": tm >= GOOD_FOLD, "new_to_model": bool(new[tid])})
    df = pd.DataFrame(rows, columns=["target_id", "model", "tm", "rmsd", "right_fold", "new_to_model"])
    (results / model).mkdir(parents=True, exist_ok=True)
    df.to_csv(results / model / "scores.tsv", sep="\t", index=False)
    return df
