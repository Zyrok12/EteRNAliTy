#!/usr/bin/env bash
# Write a 3-target list (closest to 76, 150 and 400 nt) for the AF3 smoke test.
# Usage (from the repo):  bash models/af3/smoke_list.sh > "$AF3_OUT/smoke.txt"
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
python3 - <<'EOF'
import pandas as pd
t = pd.read_csv("results/targets_mvp.tsv", sep="\t", dtype={"pdb_id": str, "label_asym_id": str})
for goal in (76, 150, 400):
    r = t.iloc[(t["length"] - goal).abs().argsort().iloc[0]]
    print(f"{r.pdb_id}_{r.label_asym_id}.json")
EOF
