#!/usr/bin/env bash
# How far ONE model has got: running or not, targets done, failures, GPU memory, last log lines.
# Usage:  bash models/status.sh <boltz2 | chai1 | protenix | openfold3>
MODELS="boltz2 chai1 protenix openfold3"
MODEL=${1:-}
if [[ " $MODELS " != *" $MODEL "* ]] || [ -z "$MODEL" ]; then
  echo "usage: bash models/status.sh <model>   (model: ${MODELS// / | })"; exit 1
fi
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/common.sh"
source "$HERE/$MODEL/model.sh"

echo "== $MODEL"
if [ -f "$OUT/run.pid" ] && kill -0 "$(cat "$OUT/run.pid")" 2> /dev/null; then
  echo "state:    RUNNING (pid $(cat "$OUT/run.pid"))"
else
  echo "state:    not running"
fi

if [ -f "$OUT/inputs/order.txt" ]; then          # MVP + this model's extended targets
  n_targets=$(grep -c . "$OUT/inputs/order.txt")
else
  n_targets=$(rnadata_py -c "from rnadata.targets import load_targets; print(len(load_targets('$MODEL')))")
fi
n_units=$(wc -w <<< "$UNITS")
n_done=$(find "$RAW" -name ".done_*" 2> /dev/null | wc -l)
n_targets_done=0
for d in "$RAW"/*/; do
  [ -d "$d" ] || continue
  [ "$(find "$d" -maxdepth 1 -name ".done_*" | wc -l)" -ge "$n_units" ] && n_targets_done=$((n_targets_done + 1))
done
echo "progress: $n_targets_done / $n_targets targets finished ($n_done / $((n_targets * n_units)) runs)"

job=$(ls -d "$OUT"/runs/job_* 2> /dev/null | tail -1)
if [ -n "$job" ]; then
  awk -F'\t' -v job="$(basename "$job")" 'NR > 1 && $5 != 0 {f++} NR > 1 {n++}
    END {printf "this job: %d runs, %d failed  (%s)\n", n, f, job}' "$job/timing.tsv"
  awk -F'\t' 'NR > 1 && $5 != 0 {print "  failed: " $1 " " $2 " (exit " $5 ")  log: " $8}' "$job/timing.tsv" | tail -5
  [ -s "$job/mem.log" ] && echo "GPU mem:  peak $(cut -d, -f2 "$job/mem.log" | sort -n | tail -1 | tr -d ' ') MiB this job"
fi
command -v nvidia-smi > /dev/null && echo "GPU now:  $(nvidia-smi --query-gpu=utilization.gpu,memory.used,memory.total --format=csv,noheader | head -1)"

if [ -f "$OUT/run.log" ]; then
  echo "-- last lines of $OUT/run.log"
  tail -n 8 "$OUT/run.log"
fi
[ -f "$REPO/results/$MODEL/predictions.tsv" ] && \
  echo "-- collected: $(($(wc -l < "$REPO/results/$MODEL/predictions.tsv") - 1)) predictions in results/$MODEL/"
