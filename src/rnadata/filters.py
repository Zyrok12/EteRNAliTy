"""Stage 4: ordered inclusion rules; the first failing rule is logged with its observed value."""
from __future__ import annotations

import pandas as pd

EXCL_COLUMNS = ["pdb_id", "entity_id", "chain", "stage", "rule_code", "observed_value", "threshold"]


def first_failure(row: dict, cfg: dict) -> tuple[str, object, object] | None:
    f, ref = cfg["filters"], cfg["reference"]
    if row.get("polymer_type") == "NA-hybrid":
        return ("NA_HYBRID", row.get("polymer_type"), "RNA")
    length = row.get("length") or 0
    if row.get("split") == "reference" and not ref.get("apply_quality_filters", False):
        if length < ref["length_min"]:
            return (f"LEN_LT_{ref['length_min']}", length, ref["length_min"])
        return None
    res = row.get("resolution")
    if res is None or pd.isna(res):
        return ("NO_RESOLUTION", None, f["resolution_max"])
    if res > f["resolution_max"]:
        return ("RES_GT_4", res, f["resolution_max"])
    if length < f["length_min"]:
        return ("LEN_LT_20", length, f["length_min"])
    if length > f["length_max"]:
        return ("LEN_GT_500", length, f["length_max"])
    frac = (row.get("n_unknown") or 0) / length
    if frac > f["unknown_res_max_frac"]:
        return ("UNKNOWN_RES", round(frac, 3), f["unknown_res_max_frac"])
    return None


def exclusion(row: dict, stage: int, code: str, observed, threshold) -> dict:
    return {"pdb_id": row["pdb_id"], "entity_id": row.get("entity_id"),
            "chain": row.get("label_asym_id"), "stage": stage, "rule_code": code,
            "observed_value": observed, "threshold": threshold}


def apply_filters(df: pd.DataFrame, cfg: dict, stage: int = 4) -> tuple[pd.DataFrame, pd.DataFrame]:
    keep, excl = [], []
    for r in df.to_dict("records"):
        fail = first_failure(r, cfg)
        keep.append(fail is None)
        if fail:
            excl.append(exclusion(r, stage, *fail))
    return df[keep].reset_index(drop=True), pd.DataFrame(excl, columns=EXCL_COLUMNS)
