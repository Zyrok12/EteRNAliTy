#!/usr/bin/env bash
# Run ONE model in the background (keeps going if the terminal closes), on the targets it is
# judged on: the MVP targets released on/after its cutoff plus its extended targets
# (MVP part: 118 for Boltz-2 and Chai-1, 63 for OpenFold3 and Protenix).
# Usage:  bash models/run.sh <boltz2 | chai1 | protenix | openfold3> [--smoke] [--all]
#   --smoke   only 3 targets (~76, 150, 400 nt): checks runtime and memory before the full run
#   --all     also the MVP targets the model may have trained on (OpenFold3/Protenix: all 118).
#             Not needed for the benchmark; finished targets are kept, so it can be added later.
# Re-run the same command to resume: finished targets are skipped.
# Progress:  bash models/status.sh <model>
MODELS="boltz2 chai1 protenix openfold3"
MODEL=${1:-}
if [[ " $MODELS " != *" $MODEL "* ]] || [ -z "$MODEL" ]; then
  echo "usage: bash models/run.sh <model> [--smoke] [--all]   (model: ${MODELS// / | })"; exit 1
fi
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/common.sh"
source "$HERE/$MODEL/model.sh"

if [ "${2:-}" = "--worker" ]; then          # the background process itself
  echo $$ > "$OUT/run.pid"
  run_all "${@:3}"
  rm -f "$OUT/run.pid"
  exit 0
fi

FLAGS=()
for a in "${@:2}"; do
  case "$a" in
    --smoke|--all) FLAGS+=("$a") ;;
    *) die "unknown option $a (expected --smoke or --all)" ;;
  esac
done
WHAT="${FLAGS[*]:-judged targets}"
[ -x "$VENV/bin/python" ] || die "$MODEL is not installed: bash models/setup.sh $MODEL"
if [ -f "$OUT/run.pid" ] && kill -0 "$(cat "$OUT/run.pid")" 2> /dev/null; then
  die "$MODEL is already running (pid $(cat "$OUT/run.pid")). Progress: bash models/status.sh $MODEL"
fi
need_space 3 "running $MODEL (weights on first run, predictions)"
mkdir -p "$OUT"
echo "===== $(date '+%F %T') start ($WHAT)" >> "$OUT/run.log"
nohup bash "$HERE/run.sh" "$MODEL" --worker "${FLAGS[@]}" >> "$OUT/run.log" 2>&1 < /dev/null &
echo "$MODEL started in the background ($WHAT). Log: $OUT/run.log"
echo "Progress: bash models/status.sh $MODEL"
