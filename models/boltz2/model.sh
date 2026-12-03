# Boltz-2 on the MVP targets: single RNA chain, no MSA, 5 samples for each seed in the config.
# Loaded by models/run.sh and models/status.sh: defines UNITS, unit_command and has_output.
UNITS=$(printf "seed_%s " $SEEDS)            # one Boltz call per seed (--seed takes one value)

unit_command() {  # $1 target, $2 unit (seed_N)
  local seed=${2#seed_}
  CMD=("$VENV/bin/boltz" predict "$IN_DIR/$1.yaml" --out_dir "$RAW/$1/$2" --cache "$WEIGHTS/boltz2"
       --seed "$seed" --diffusion_samples "$SAMPLES" --recycling_steps 3 --sampling_steps 200
       --output_format mmcif --override)
  # trifast / cuEquivariance kernels need compute capability >= 8 (not on V100)
  [ "$OLD_GPU" = 1 ] && CMD+=(--no_kernels)
}

has_output() { compgen -G "$RAW/$1/$2/boltz_results_*/predictions/$1/$1_model_0.cif" > /dev/null; }

