#!/usr/bin/env bash
# Finish the data part in MyDocker: full extraction (adds the ~16k reference chains), then
# clustering + Rfam + similarity, then export to results/. Resumable: just re-run it.
# Usage (from the repo):  source scripts/mydocker_env.sh && bash scripts/run_data.sh
set -euo pipefail
: "${BASE:?source scripts/mydocker_env.sh first}"
cd "$(dirname "${BASH_SOURCE[0]}")/.."
mkdir -p "$BASE/logs"
LOG="$BASE/logs/run_data_$(date +%Y%m%d_%H%M%S).log"
W=$(nproc)
echo "Logging to $LOG ($W workers)"
{
  python -m rnadata run --stages 1-5 --workers "$W"
  python -m rnadata run --stages 6-8 --workers "$W"
} 2>&1 | tee "$LOG"
echo
echo "Done. Updated tables are in results/. To share them:"
echo "  git add results && git commit -m 'Add reference set and similarity values' && git push"
