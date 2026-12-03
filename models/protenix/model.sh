# Protenix (protenix_base_default_v1.0.0: newest OPEN weights, training cutoff 2021-09-30) on the
# MVP targets. protenix-v2 is newer but its weights are proprietary (not downloadable).
# single RNA chain, no protein/RNA MSA, no templates, 5 samples for each seed.
# Do NOT switch to protenix_base_20250630_v1.0.0: trained to 2025-06-30, it has seen targets.
# Loaded by models/run.sh and models/status.sh: defines UNITS, unit_command and has_output.
export PROTENIX_ROOT_DIR="$WEIGHTS/protenix" # checkpoints and data cache live here
UNITS=all                                    # one call runs every seed

unit_command() {  # $1 target
  CMD=("$VENV/bin/protenix" pred -i "$IN_DIR/$1.json" -o "$RAW/$1" -s "$SEEDS_CSV" -e "$SAMPLES"
       -n protenix_base_default_v1.0.0 --use_default_params true --use_msa false --use_rna_msa false
       --use_template false --trimul_kernel torch --triatt_kernel torch)
  # V100 and older: no bfloat16
  [ "$OLD_GPU" = 1 ] && CMD+=(-d fp32)
}

has_output() {
  [ "$(find "$RAW/$1" -name "*_summary_confidence_sample_*.json" 2> /dev/null | wc -l)" -ge "$N_SEEDS" ]
}

