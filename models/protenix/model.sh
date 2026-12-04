# Protenix (protenix_base_20250630_v1.0.0: open weights trained on the most data, training cutoff
# 2025-06-30) on the MVP targets: single RNA chain, no protein/RNA MSA, no templates, 5 samples for
# each seed. It is judged only on the targets deposited on/after 2025-06-30, like OpenFold3.
# (protenix-v2 weights are proprietary; protenix_base_default_v1.0.0 stops at 2021-09-30.)
# Loaded by models/run.sh and models/status.sh: defines UNITS, unit_command and has_output.
export PROTENIX_ROOT_DIR="$WEIGHTS/protenix" # checkpoints and data cache live here
# Plain PyTorch layer norm. The default (fast_layernorm) compiles a CUDA extension at start-up,
# which fails on MyDocker (RuntimeError: Error building extension 'fast_layer_norm_cuda_v2').
# Any other value selects the PyTorch version (protenix/model/triangular/layers.py, v2.0.0).
export LAYERNORM_TYPE=torch
UNITS=all                                    # one call runs every seed

unit_command() {  # $1 target
  CMD=("$VENV/bin/protenix" pred -i "$IN_DIR/$1.json" -o "$RAW/$1" -s "$SEEDS_CSV" -e "$SAMPLES"
       -n protenix_base_20250630_v1.0.0 --use_default_params true --use_msa false --use_rna_msa false
       --use_template false --trimul_kernel torch --triatt_kernel torch)
  # V100 and older: no bfloat16
  [ "$OLD_GPU" = 1 ] && CMD+=(-d fp32)
}

has_output() {
  [ "$(find "$RAW/$1" -name "*_summary_confidence_sample_*.json" 2> /dev/null | wc -l)" -ge "$N_SEEDS" ]
}

