#!/usr/bin/env bash
# Run ONE model on the MVP targets, in the background (keeps going if the terminal closes).
# Usage:  bash models/run.sh <boltz2 | chai1 | protenix | openfold3> [--smoke]
#   --smoke   only 3 targets (~76, 150, 400 nt): checks runtime and memory before the full run
# Re-run the same command to resume: finished targets are skipped.
# Progress:  bash models/status.sh <model>
MODELS="boltz2 chai1 protenix openfold3"
MODEL=${1:-}
if [[ " $MODELS " != *" $MODEL "* ]] || [ -z "$MODEL" ]; then
  echo "usage: bash models/run.sh <model> [--smoke]   (model: ${MODELS// / | })"; exit 1
fi
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/common.sh"
source "$HERE/$MODEL/model.sh"

if [ "${2:-}" = "--worker" ]; then          # the background process itself
  echo $$ > "$OUT/run.pid"
  run_all "${3:-}"
  rm -f "$OUT/run.pid"
  exit 0
fi

SMOKE=""
[ "${2:-}" = "--smoke" ] && SMOKE="--smoke"
[ -x "$VENV/bin/python" ] || die "$MODEL is not installed: bash models/setup.sh $MODEL"
if [ -f "$OUT/run.pid" ] && kill -0 "$(cat "$OUT/run.pid")" 2> /dev/null; then
  die "$MODEL is already running (pid $(cat "$OUT/run.pid")). Progress: bash models/status.sh $MODEL"
fi
mkdir -p "$OUT"
echo "===== $(date '+%F %T') start ${SMOKE:-full run}" >> "$OUT/run.log"
nohup bash "$HERE/run.sh" "$MODEL" --worker $SMOKE >> "$OUT/run.log" 2>&1 < /dev/null &
echo "$MODEL started in the background (${SMOKE:-full run}). Log: $OUT/run.log"
echo "Progress: bash models/status.sh $MODEL"
