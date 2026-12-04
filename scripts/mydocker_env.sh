# Source this in every new MyDocker terminal:   source scripts/mydocker_env.sh
# BASE must be a folder that survives restarts (your persistent personal folder).
# Default: your home. Override before sourcing, e.g.  export BASE=~/work
export BASE="${BASE:-$HOME}"

export REPO="$BASE/rnadata-repo"                # the git clone of the project
export RNA_CACHE="$BASE/rna_cache"              # data cache (reference set ~4-5 GB)
export MAMBA_ROOT_PREFIX="$BASE/micromamba"     # MMseqs2 / Infernal / US-align live here

# AlphaFold 3
export AF3_DIR="$BASE/alphafold3"               # AF3 source + its .venv
export AF3_WEIGHTS="$BASE/af3_weights"          # your own af3.bin (never in the repo)
export AF3_INPUTS="$RNA_CACHE/af3_inputs/single_seq"
export AF3_OUT="$BASE/af3_out"

# Boltz-2 / Chai-1 / Protenix / OpenFold3 (models/<model>/setup.sh and run.sh)
export PRED_OUT="$BASE/predictions"             # inputs, raw outputs and run logs per model
export VENVS="$BASE/venvs"                      # one Python environment per model
export WEIGHTS="$BASE/weights"                  # model weights
mkdir -p "$BASE/logs"

export PATH="$BASE/venvs/rnadata/bin:$MAMBA_ROOT_PREFIX/envs/tools/bin:$MAMBA_ROOT_PREFIX/bin:$PATH"
# Download caches go to the container's own disk (/tmp, large, wiped at restart), not to BASE:
# on /home they took 22 GB and filled it. uv then copies packages into the venvs.
export UV_CACHE_DIR="${UV_CACHE_DIR:-/tmp/uv-cache}" UV_LINK_MODE=copy
export PIP_CACHE_DIR="${PIP_CACHE_DIR:-/tmp/pip-cache}"

echo "BASE=$BASE  REPO=$REPO  RNA_CACHE=$RNA_CACHE"
