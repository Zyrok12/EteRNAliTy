# Shared by models/setup.sh, run.sh, status.sh and models/<model>/setup.sh. Not run directly.
#
# Before sourcing, a script sets MODEL (boltz2 | chai1 | protenix | openfold3).
# models/<model>/model.sh then defines:
#   UNITS                 work units per target: "seed_1 seed_2 seed_3" (one call per seed)
#                         or "all" (one call runs every seed)
#   unit_command T U      fills the array CMD with the command that predicts target T, unit U
#   has_output T U        returns 0 if the predictions of target T, unit U are on disk
# and models/run.sh calls `run_all [--smoke] [--all]`.
#
# Locations (override with environment variables; scripts/mydocker_env.sh sets BASE):
#   PRED_OUT/<model>/inputs/   input files + order.txt     PRED_OUT/<model>/raw/<target>/   outputs
#   PRED_OUT/<model>/runs/     timing, GPU memory, logs    VENVS/<model>/   WEIGHTS/<model>/
set -uo pipefail

: "${MODEL:?set MODEL before sourcing models/common.sh}"
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
BASE=${BASE:-$HOME}
PRED_OUT=${PRED_OUT:-$BASE/predictions}
VENVS=${VENVS:-$BASE/venvs}
WEIGHTS=${WEIGHTS:-$BASE/weights}
OUT="$PRED_OUT/$MODEL"
RAW="$OUT/raw"
VENV="$VENVS/$MODEL"
SAMPLES=${SAMPLES:-5}                 # diffusion samples per seed (AF3 default, used for every model)
MODEL_TIMEOUT=${MODEL_TIMEOUT:-3h}    # per work unit

die() { echo "ERROR: $*" >&2; exit 1; }

# Download caches off BASE (see scripts/mydocker_env.sh): /home is small, /tmp is not.
export UV_CACHE_DIR="${UV_CACHE_DIR:-/tmp/uv-cache}" UV_LINK_MODE=copy
export PIP_CACHE_DIR="${PIP_CACHE_DIR:-/tmp/pip-cache}"

# Stops with a clear message when BASE has less than $1 GB free.
need_space() {
  local free
  free=$(df -Pk "$BASE" | awk 'NR == 2 { print int($4 / 1048576) }')
  [ "${free:-0}" -ge "$1" ] || die "only ${free} GB free in $BASE, $2 needs about $1 GB.
  See what uses the space: du -sh $BASE/* | sort -h   (models/README.md: freeing space)"
}

# The project's own Python (pandas, gemmi): its venv from scripts/setup_mydocker.sh, or python3.
rnadata_py() {
  if [ -x "$VENVS/rnadata/bin/python" ]; then
    PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}" "$VENVS/rnadata/bin/python" "$@"
  else
    PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}" python3 "$@"
  fi
}
rnadata() { rnadata_py -m rnadata "$@"; }

# Seeds come from config/dataset.yaml, shared by every model.
SEEDS=$(rnadata_py -c 'from rnadata.config import load_config; print(" ".join(map(str, load_config()["seeds"])))') \
  || die "cannot read seeds from config/dataset.yaml (is pandas/pyyaml installed? run scripts/setup_mydocker.sh)"
SEEDS_CSV=${SEEDS// /,}
N_SEEDS=$(wc -w <<< "$SEEDS")

gpu_info() {
  command -v nvidia-smi > /dev/null || die "nvidia-smi not found: run this on a GPU machine"
  GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1)
  CAP=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -1)
  MEM_MIB=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader,nounits | head -1)
  OLD_GPU=0                           # compute capability < 8 (V100, T4, RTX 20xx): no bfloat16,
  [ "${CAP%%.*}" -lt 8 ] && OLD_GPU=1 # no cuEquivariance kernels
  echo "GPU: $GPU (compute capability $CAP, $MEM_MIB MiB)"
}

# ---- setup helpers ---------------------------------------------------------------------------

ensure_uv() {
  if command -v uv > /dev/null; then UV=uv
  elif [ -x "$VENVS/rnadata/bin/uv" ]; then UV="$VENVS/rnadata/bin/uv"
  else
    python3 -m pip install --quiet --user uv || die "could not install uv"
    UV="$HOME/.local/bin/uv"
  fi
}

make_venv() {  # $1 = Python version, e.g. 3.11
  [ -x "$VENV/bin/python" ] || need_space 12 "installing $MODEL (venv + weights)"
  ensure_uv
  [ -x "$VENV/bin/python" ] || "$UV" venv --quiet --python "$1" "$VENV" || die "could not create $VENV"
}

pip_install() { "$UV" pip install --quiet --python "$VENV/bin/python" "$@" || die "pip install $* failed"; }

# Resumable download with a progress bar. The file grows as DEST.part, across interruptions,
# and becomes DEST only once its size matches what the server announces, so a download that
# was cut off is never taken for a complete file. Re-running resumes where it stopped.
download() {  # $1 URL, $2 destination
  local url=$1 dst=$2 want have
  want=$(curl -sIL --retry 3 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" { n = $2 } END { print n }')
  if [ -s "$dst" ]; then
    have=$(stat -c %s "$dst")
    [ -z "$want" ] || [ "$have" = "$want" ] && return 0   # complete (or server unreachable)
    echo "   $(basename "$dst") is incomplete ($have of $want bytes): resuming"
    mv "$dst" "$dst.part"
  fi
  mkdir -p "$(dirname "$dst")"
  echo "   $(basename "$dst") ($(( ${want:-0} / 1048576 )) MiB)"
  have=$(stat -c %s "$dst.part" 2> /dev/null || echo 0)
  if [ -z "$want" ] || [ "$have" != "$want" ]; then
    curl -fL --retry 5 --retry-delay 10 -C - --progress-bar -o "$dst.part" "$url" \
      || die "download of $url stopped: run the same setup again to resume"
  fi
  have=$(stat -c %s "$dst.part")
  [ -z "$want" ] || [ "$have" = "$want" ] \
    || die "$(basename "$dst"): $have of $want bytes: run the same setup again to resume"
  mv "$dst.part" "$dst"
}

# PyTorch wheels built for CUDA >= 12.8 have no kernels for GPUs older than compute capability 7.5
# (V100 = 7.0): torch sees the GPU, but every operation fails with "CUDA error: no kernel image is
# available for execution on the device". The same torch version built for CUDA 12.6 still has them,
# so it is reinstalled from there (override with TORCH_CUDA_FALLBACK, e.g. cu118).
TORCH_CUDA_FALLBACK=${TORCH_CUDA_FALLBACK:-cu126}

torch_runs_on_gpu() {   # a real kernel, not just torch.cuda.is_available()
  "$VENV/bin/python" -c "import torch; x = torch.ones(8, device='cuda'); assert float((x * 2).sum()) == 16" \
    > /dev/null 2>&1
}

check_torch_gpu() {
  "$VENV/bin/python" -c "import torch; assert torch.cuda.is_available(), 'no CUDA'" || die "PyTorch cannot see the GPU"
  if ! torch_runs_on_gpu; then
    local pkgs
    pkgs=$("$VENV/bin/python" -c "
from importlib.metadata import version, PackageNotFoundError
out = []
for p in ('torch', 'torchvision', 'torchaudio'):
    try:
        out.append(p + '==' + version(p).split('+')[0])
    except PackageNotFoundError:
        pass
print(' '.join(out))")
    local torch_ver=${pkgs%% *} reinstall=() others=() p
    torch_ver=${torch_ver#torch==}
    for p in $pkgs; do
      reinstall+=(--reinstall-package "${p%%==*}")
      [ "${p%%==*}" = torch ] || others+=("${p%%==*}")   # torchvision/torchaudio: the matching build
    done
    ensure_uv
    torch_install() {  # $@ = requirements; the PyTorch index comes first, so torch comes from there
      "$UV" pip install --quiet --python "$VENV/bin/python" "${reinstall[@]}" \
        --extra-index-url "https://download.pytorch.org/whl/$TORCH_CUDA_FALLBACK" "$@"
    }
    echo "PyTorch $torch_ver has no kernels for this GPU: reinstalling it built for $TORCH_CUDA_FALLBACK"
    # shellcheck disable=SC2086
    if ! torch_install $pkgs 2> /dev/null; then
      # Newer torch releases are no longer built for $TORCH_CUDA_FALLBACK: take the newest one that is.
      echo "  torch $torch_ver is not built for $TORCH_CUDA_FALLBACK: installing the newest torch that is"
      torch_install "torch<=$torch_ver" ${others[@]+"${others[@]}"} \
        || die "could not install torch for $TORCH_CUDA_FALLBACK (try TORCH_CUDA_FALLBACK=cu118)"
      "$UV" pip check --python "$VENV/bin/python" \
        || echo "  WARNING: some packages ask for a newer torch; the smoke test shows whether $MODEL still runs"
    fi
    torch_runs_on_gpu || die "PyTorch still cannot run on this GPU after reinstalling for $TORCH_CUDA_FALLBACK"
  fi
  "$VENV/bin/python" -c "import torch; c = torch.cuda.get_device_capability(0)
print('torch', torch.__version__, '| GPU:', torch.cuda.get_device_name(0), 'sm_%d%d' % c,
      '| kernels for:', ' '.join(torch.cuda.get_arch_list()))"
}

write_versions() {  # key=value lines; copied into results/<model>/ by `rnadata model-collect`
  mkdir -p "$OUT"
  # The PyTorch actually installed: check_torch_gpu may have replaced the one the package chose.
  local torch
  torch=$("$VENV/bin/python" -c "import torch; print(torch.__version__, '(CUDA', torch.version.cuda + ')')" 2> /dev/null)
  printf "%s\n" "$@" ${torch:+"torch=$torch"} > "$OUT/versions.txt"
  echo "versions -> $OUT/versions.txt"; cat "$OUT/versions.txt"
}

# ---- the run loop ----------------------------------------------------------------------------

# Writes the input files and sets IN_DIR and LIST. By default only the targets the model is
# judged on (MVP deposited on/after its cutoff, plus its extended targets).
#   --smoke  only 3 of them (~76, 150, 400 nt)
#   --all    also the MVP targets it may have trained on (OpenFold3/Protenix: 118 instead of 17)
prepare_inputs() {
  local flags=() a
  IN_DIR="$OUT/inputs"
  for a in "$@"; do
    case "$a" in
      --smoke) IN_DIR="$OUT/inputs_smoke"; flags+=(--smoke) ;;
      --all) flags+=(--all) ;;
      "") ;;
      *) die "unknown option $a (expected --smoke or --all)" ;;
    esac
  done
  rnadata model-inputs "$MODEL" --out "$IN_DIR" "${flags[@]}" || die "could not write inputs"
  LIST="$IN_DIR/order.txt"
}

run_all() {  # [--smoke] [--all]
  [ -x "$VENV/bin/python" ] || die "$VENV missing: run bash models/setup.sh $MODEL first"
  prepare_inputs "$@"
  gpu_info
  local run_dir="$OUT/runs/job_$(date +%Y%m%d_%H%M%S)"
  mkdir -p "$run_dir/logs" "$RAW"
  printf "target\tunit\tstart\tend\texit_code\tgpu_model\tattempt\tlog\n" > "$run_dir/timing.tsv"
  bash "$REPO/scripts/gpu_monitor.sh" "$run_dir/mem.log" &
  local mon=$!
  trap 'kill '"$mon"' 2> /dev/null' EXIT
  local n_done=0 n_run=0 n_fail=0 tid unit attempt log start end rc
  while read -r tid; do
    [ -z "$tid" ] && continue
    for unit in $UNITS; do
      if [ -f "$RAW/$tid/.done_$unit" ]; then n_done=$((n_done + 1)); continue; fi
      n_run=$((n_run + 1))
      for attempt in 1 2; do                       # one retry, but not after a timeout
        log="$tid.$unit.attempt$attempt.log"
        echo "$(date +%H:%M:%S) $MODEL $tid $unit (attempt $attempt)"
        mkdir -p "$RAW/$tid"
        unit_command "$tid" "$unit"
        start=$(date +%s.%N)
        timeout "$MODEL_TIMEOUT" "${CMD[@]}" < /dev/null > "$run_dir/logs/$log" 2>&1
        rc=$?
        end=$(date +%s.%N)
        if [ $rc -eq 0 ] && ! has_output "$tid" "$unit"; then
          rc=3; echo "exited 0 but wrote no prediction" >> "$run_dir/logs/$log"
        fi
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$tid" "$unit" "$start" "$end" "$rc" "$GPU" \
          "$attempt" "$log" >> "$run_dir/timing.tsv"
        if [ $rc -eq 0 ]; then touch "$RAW/$tid/.done_$unit"; break; fi
        echo "  failed (exit $rc), log: $run_dir/logs/$log"
        [ $rc -eq 124 ] && break
      done
      [ -f "$RAW/$tid/.done_$unit" ] || n_fail=$((n_fail + 1))
    done
  done < "$LIST"
  kill "$mon" 2> /dev/null
  echo "done: $n_run run ($n_fail failed), $n_done already finished. Logs: $run_dir"
  echo "collecting results into results/$MODEL/ ..."
  rnadata model-collect "$MODEL" --pred-dir "$OUT"
}
