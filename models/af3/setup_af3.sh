#!/usr/bin/env bash
# One-time AlphaFold 3 setup in MyDocker (no Docker/Apptainer needed). Safe to re-run.
# Usage (from the repo):  source scripts/mydocker_env.sh && bash models/af3/setup_af3.sh
# Weights: download YOUR OWN copy first (terms of use: not shareable):
#   mkdir -p "$AF3_WEIGHTS" && curl -L -o "$AF3_WEIGHTS/af3.bin.zst" https://storage.googleapis.com/alphafold3/af3.bin.zst
set -euo pipefail
: "${AF3_DIR:?source scripts/mydocker_env.sh first}"
AF3_TAG=${AF3_TAG:-v3.0.5}

echo "== 1/4 AlphaFold 3 source ($AF3_TAG)"
[ -d "$AF3_DIR/.git" ] || git clone -q https://github.com/google-deepmind/alphafold3.git "$AF3_DIR"
git -C "$AF3_DIR" fetch -q --tags && git -C "$AF3_DIR" checkout -q "$AF3_TAG"

echo "== 2/4 Python environment (uv; downloads JAX with CUDA, a few GB)"
export UV_CACHE_DIR="${UV_CACHE_DIR:-/tmp/uv-cache}" UV_LINK_MODE=copy   # cache off /home
command -v uv > /dev/null || "$BASE/venvs/rnadata/bin/pip" install --quiet uv
cd "$AF3_DIR"
[ -x .venv/bin/python ] || uv venv -q --python 3.12
uv sync -q --frozen --all-groups
uv run -q build_data

echo "== 3/4 Weights"
if [ -f "$AF3_WEIGHTS/af3.bin" ]; then
  echo "found $AF3_WEIGHTS/af3.bin"
elif [ -f "$AF3_WEIGHTS/af3.bin.zst" ]; then
  if command -v zstd > /dev/null; then
    zstd -q -d "$AF3_WEIGHTS/af3.bin.zst" -o "$AF3_WEIGHTS/af3.bin"
  else
    uv pip install -q zstandard
    .venv/bin/python -c "import sys, zstandard; zstandard.ZstdDecompressor().copy_stream(open(sys.argv[1], 'rb'), open(sys.argv[2], 'wb'))" \
      "$AF3_WEIGHTS/af3.bin.zst" "$AF3_WEIGHTS/af3.bin"
  fi
  rm "$AF3_WEIGHTS/af3.bin.zst"
  echo "decompressed to $AF3_WEIGHTS/af3.bin"
else
  echo "MISSING: put your af3.bin.zst in $AF3_WEIGHTS (see the curl line at the top of this script)"; exit 1
fi

echo "== 4/4 GPU check"
nvidia-smi --query-gpu=name,compute_cap,memory.total --format=csv,noheader
.venv/bin/python -c "import jax; print('JAX', jax.__version__, 'devices:', jax.devices())"
echo "AF3 setup OK."
