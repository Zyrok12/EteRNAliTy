#!/usr/bin/env bash
# AlphaFold 3 runner for a list of input JSONs. Works as a plain bash script (MyDocker)
# or as a SLURM job (sbatch -p <gpu_partition> models/af3/run_af3.sbatch <list>).
#SBATCH --job-name=af3
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=af3_%j.out
#
# Usage: bash models/af3/run_af3.sbatch <file listing JSON names, one per line (e.g. order.txt)>
# Environment (scripts/mydocker_env.sh sets all of these):
#   AF3_WEIGHTS  directory holding af3.bin (your own copy; never shared)
#   AF3_INPUTS   directory with the input JSONs (rna_cache/af3_inputs/<condition>)
#   AF3_OUT      output root
#   either AF3_DIR (AlphaFold 3 source checkout with its .venv)  -> direct mode
#   or     AF3_SIF (Apptainer image)                              -> container mode
# Optional:
#   MODE         single_seq (default) | data (CPU, MSA search only) | infer (GPU, after data)
#   AF3_DB       AF3 genetic databases (MODE=data only)
#   AF3_TIMEOUT  per-target timeout (default 3h)
# Targets that already have a model (or, for MODE=data, a *_data.json) are skipped, so the
# script can simply be re-run after an interruption.
set -uo pipefail

LIST=${1:?usage: run_af3.sbatch <file listing JSON names>}
MODE=${MODE:-single_seq}
: "${AF3_WEIGHTS:?}" "${AF3_INPUTS:?}" "${AF3_OUT:?}"
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[ -n "${SLURM_SUBMIT_DIR:-}" ] && HERE="${SLURM_SUBMIT_DIR}/models/af3"

if [ -n "${AF3_SIF:-}" ]; then
  RUNNER=(apptainer exec --nv --bind "$AF3_INPUTS,$AF3_OUT,$AF3_WEIGHTS${AF3_DB:+,$AF3_DB}" "$AF3_SIF"
          python /app/alphafold/run_alphafold.py)
  AF3_VERSION_CMD=(apptainer exec "$AF3_SIF" bash -c 'cd /app/alphafold && git describe --tags --always 2>/dev/null')
else
  : "${AF3_DIR:?set AF3_DIR (AlphaFold 3 checkout) or AF3_SIF (image)}"
  RUNNER=("${AF3_PYTHON:-$AF3_DIR/.venv/bin/python}" "$AF3_DIR/run_alphafold.py")
  AF3_VERSION_CMD=(git -C "$AF3_DIR" describe --tags --always)
fi

case "$MODE" in
  single_seq) COND=single_seq; FLAGS=(--norun_data_pipeline) ;;
  data)       COND=msa;        FLAGS=(--norun_inference --db_dir="${AF3_DB:?MODE=data needs AF3_DB}") ;;
  infer)      COND=msa;        FLAGS=(--norun_data_pipeline) ;;
  *) echo "unknown MODE=$MODE" >&2; exit 2 ;;
esac

RUN_DIR="$AF3_OUT/$COND/runs/job_${SLURM_JOB_ID:-$(date +%Y%m%d_%H%M%S)}_${MODE}"
PRED_DIR="$AF3_OUT/$COND/predictions"
mkdir -p "$RUN_DIR/logs" "$PRED_DIR" "$AF3_OUT/jax_cache"
FLAGS+=(--jax_compilation_cache_dir="$AF3_OUT/jax_cache")

VERS="$AF3_OUT/$COND/runs/versions.txt"
if [ ! -f "$VERS" ]; then
  {
    echo "af3_version=$("${AF3_VERSION_CMD[@]}" 2>/dev/null || echo unknown)"
    echo "weights_sha256=$(sha256sum "$AF3_WEIGHTS/af3.bin" | cut -d' ' -f1)"
  } > "$VERS"
fi

GPU="none"
MON=""
if [ "$MODE" != data ]; then
  GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1)
  CAP=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -1)
  MEM_MIB=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader,nounits | head -1)
  # AF3 performance docs: CUDA capability 7.x needs this pass disabled (numerical issues);
  # newer GPUs use the Dockerfile default.
  if [[ "$CAP" == 7.* ]]; then
    export XLA_FLAGS="${XLA_FLAGS:---xla_disable_hlo_passes=custom-kernel-fusion-rewriter}"
    # run_alphafold.py refuses Triton flash attention on 7.x GPUs (V100, RTX 20xx)
    FLAGS+=(--flash_attention_implementation=xla)
  else
    export XLA_FLAGS="${XLA_FLAGS:---xla_gpu_enable_triton_gemm=false}"
  fi
  # Below 40 GB, let JAX spill to host memory instead of running out of GPU memory.
  if [ "${MEM_MIB:-0}" -lt 40000 ]; then
    export XLA_PYTHON_CLIENT_PREALLOCATE=false TF_FORCE_UNIFIED_MEMORY=true XLA_CLIENT_MEM_FRACTION=3.2
  else
    export XLA_PYTHON_CLIENT_PREALLOCATE=true XLA_CLIENT_MEM_FRACTION=0.95
  fi
  echo "GPU: $GPU (compute capability $CAP, ${MEM_MIB} MiB) XLA_FLAGS=$XLA_FLAGS"
  bash "$HERE/../../scripts/gpu_monitor.sh" "$RUN_DIR/mem.log" &
  MON=$!
fi
printf "target\tstart\tend\texit_code\tgpu_model\tattempt\n" > "$RUN_DIR/timing.tsv"

run_one() {  # $1 = json path, $2 = target, $3 = attempt
  local suffix=""; [ "$3" -gt 1 ] && suffix=".attempt$3"
  local start end rc
  start=$(date +%s.%N)
  timeout "${AF3_TIMEOUT:-3h}" "${RUNNER[@]}" \
      --json_path="$1" --model_dir="$AF3_WEIGHTS" --output_dir="$PRED_DIR" "${FLAGS[@]}" \
      > "$RUN_DIR/logs/$2$suffix.log" 2>&1
  rc=$?
  end=$(date +%s.%N)
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$2" "$start" "$end" "$rc" "$GPU" "$3" >> "$RUN_DIR/timing.tsv"
  return $rc
}

# AF3 v3.0.5 names the output folder after the job name with its case kept (older versions
# lowercase it), and adds a timestamp when the folder already exists: accept all of these.
find_output() {  # $1 = target, $2 = file suffix; prints the first matching file
  local lower f
  lower=$(echo "$1" | tr '[:upper:]' '[:lower:]')
  for f in "$PRED_DIR/$1/$1$2" "$PRED_DIR/$lower/$lower$2" "$PRED_DIR/$1"_2*/*"$2" "$PRED_DIR/$lower"_2*/*"$2"; do
    [ -f "$f" ] && { echo "$f"; return 0; }
  done
  return 1
}

n_done=0; n_run=0
while read -r name; do
  [ -z "$name" ] && continue
  target=${name%.json}
  if [ "$MODE" = data ]; then
    find_output "$target" _data.json > /dev/null && { n_done=$((n_done+1)); continue; }
  elif find_output "$target" _model.cif > /dev/null; then
    n_done=$((n_done+1)); continue
  fi
  if [ "$MODE" = infer ]; then   # input = data-pipeline output of MODE=data
    json=$(find_output "$target" _data.json) || { echo "no data json for $target, run MODE=data first"; continue; }
  else
    json="$AF3_INPUTS/$name"
  fi
  echo "$(date +%H:%M:%S) running $target"
  n_run=$((n_run+1))
  run_one "$json" "$target" 1
  rc=$?
  if [ $rc -ne 0 ] && [ $rc -ne 124 ]; then   # one retry, not after a timeout
    run_one "$json" "$target" 2
  fi
done < "$LIST"

[ -n "$MON" ] && kill "$MON" 2>/dev/null
echo "done: $n_run run, $n_done already finished (skipped). Logs: $RUN_DIR"
exit 0
