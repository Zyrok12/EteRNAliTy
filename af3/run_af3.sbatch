#!/usr/bin/env bash
# AlphaFold 3 runner for one chunk of input JSONs (spec §5).
# Partition / account names differ per cluster: pass them on the command line, e.g.
#   sbatch -p <gpu_partition> -A <account> af3/run_af3.sbatch chunks/chunk_aa
#SBATCH --job-name=af3
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=af3_%j.out
#
# Required environment (export before sbatch, or source af3/env.sh):
#   AF3_SIF      Apptainer image built by af3/build_image.sh
#   AF3_WEIGHTS  directory holding af3.bin (your own copy; never shared)
#   AF3_INPUTS   directory with the input JSONs (rna_cache/af3_inputs/<condition>)
#   AF3_OUT      output root (cluster scratch)
# Optional:
#   MODE         single_seq (default) | data (CPU, MSA search only) | infer (GPU, after data)
#   AF3_DB       AF3 genetic databases (MODE=data only; never downloaded by us)
#   AF3_TIMEOUT  per-target timeout (default 3h)
set -uo pipefail

CHUNK=${1:?usage: sbatch run_af3.sbatch <chunk file listing JSON names>}
MODE=${MODE:-single_seq}
: "${AF3_SIF:?}" "${AF3_WEIGHTS:?}" "${AF3_INPUTS:?}" "${AF3_OUT:?}"
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[ -n "${SLURM_SUBMIT_DIR:-}" ] && HERE="${SLURM_SUBMIT_DIR}/af3"

case "$MODE" in
  single_seq) COND=single_seq; FLAGS=(--norun_data_pipeline) ;;
  data)       COND=msa;        FLAGS=(--norun_inference --db_dir="${AF3_DB:?MODE=data needs AF3_DB}") ;;
  infer)      COND=msa;        FLAGS=(--norun_data_pipeline) ;;
  *) echo "unknown MODE=$MODE" >&2; exit 2 ;;
esac

RUN_DIR="$AF3_OUT/$COND/runs/job_${SLURM_JOB_ID:-local}_${MODE}"
PRED_DIR="$AF3_OUT/$COND/predictions"
mkdir -p "$RUN_DIR/logs" "$PRED_DIR"

# versions, once per condition
VERS="$AF3_OUT/$COND/runs/versions.txt"
if [ ! -f "$VERS" ]; then
  {
    echo "af3_version=$(apptainer exec "$AF3_SIF" bash -c 'cd /app/alphafold 2>/dev/null && git rev-parse --short HEAD 2>/dev/null || pip show alphafold3 2>/dev/null | grep ^Version | cut -d" " -f2')"
    echo "weights_sha256=$(sha256sum "$AF3_WEIGHTS/af3.bin" | cut -d' ' -f1)"
  } > "$VERS"
fi

GPU="none"
MON=""
if [ "$MODE" != data ]; then
  GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1)
  bash "$HERE/gpu_monitor.sh" "$RUN_DIR/mem.log" &
  MON=$!
fi
printf "target\tstart\tend\texit_code\tgpu_model\tattempt\n" > "$RUN_DIR/timing.tsv"

run_one() {  # $1 = json path, $2 = target, $3 = attempt
  local suffix=""; [ "$3" -gt 1 ] && suffix=".attempt$3"
  local start end rc
  start=$(date +%s.%N)
  timeout "${AF3_TIMEOUT:-3h}" apptainer exec --nv \
      --bind "$AF3_INPUTS,$AF3_OUT,$AF3_WEIGHTS${AF3_DB:+,$AF3_DB}" "$AF3_SIF" \
      python /app/alphafold/run_alphafold.py \
        --json_path="$1" --model_dir="$AF3_WEIGHTS" --output_dir="$PRED_DIR" "${FLAGS[@]}" \
      > "$RUN_DIR/logs/$2$suffix.log" 2>&1
  rc=$?
  end=$(date +%s.%N)
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$2" "$start" "$end" "$rc" "$GPU" "$3" >> "$RUN_DIR/timing.tsv"
  return $rc
}

while read -r name; do
  [ -z "$name" ] && continue
  target=${name%.json}
  if [ "$MODE" = infer ]; then   # input = data-pipeline output of MODE=data
    lower=$(echo "$target" | tr '[:upper:]' '[:lower:]')
    json="$PRED_DIR/$lower/${lower}_data.json"
  else
    json="$AF3_INPUTS/$name"
  fi
  run_one "$json" "$target" 1
  rc=$?
  if [ $rc -ne 0 ] && [ $rc -ne 124 ]; then   # one retry, not after a timeout (spec §6)
    run_one "$json" "$target" 2
  fi
done < "$CHUNK"

[ -n "$MON" ] && kill "$MON" 2>/dev/null
exit 0
