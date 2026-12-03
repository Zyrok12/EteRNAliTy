# Chai-1 on the MVP targets: single RNA chain, no MSA, no templates, 5 samples for each seed.
# Loaded by models/run.sh and models/status.sh: defines UNITS, unit_command and has_output.
export CHAI_DOWNLOADS_DIR="$WEIGHTS/chai1"   # weights live here, not inside the venv
UNITS=$(printf "seed_%s " $SEEDS)            # one Chai call per seed

unit_command() {  # $1 target, $2 unit (seed_N)
  local seed=${2#seed_} dir="$RAW/$1/$2"
  rm -rf "$dir" && mkdir -p "$dir"           # Chai-1 refuses a non-empty output folder
  # ESM embeddings are protein-only: switching them off changes nothing for RNA and avoids a
  # multi-GB download.
  CMD=("$VENV/bin/chai-lab" fold "$IN_DIR/$1.fasta" "$dir" --seed "$seed"
       --num-diffn-samples "$SAMPLES" --num-trunk-recycles 3 --num-diffn-timesteps 200
       --no-use-esm-embeddings --device cuda:0)
}

has_output() { [ -f "$RAW/$1/$2/pred.model_idx_0.cif" ]; }

