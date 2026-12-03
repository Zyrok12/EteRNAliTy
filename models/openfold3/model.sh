# OpenFold3 (OpenBind-0 weights, training cutoff 2025-06-30) on the MVP targets: single RNA
# chain, no MSA server, no templates, 5 samples for each seed. It is judged only on the
# targets deposited on/after 2025-06-30 (new_to_model in results/openfold3/scores.tsv).
# Loaded by models/run.sh and models/status.sh: defines UNITS, unit_command and has_output.
export OPENFOLD_CACHE="$WEIGHTS/openfold3"
UNITS=all                                    # one call runs every seed (seeds in runner.yml)

write_runner_yaml() {  # seeds from the config; memory and kernel settings for this GPU
  local presets="    - predict" kernels=""
  [ "$MEM_MIB" -lt 40000 ] && presets+=$'\n'"    - low_mem"
  # Triton triangle kernels are the default; switched off on GPUs older than compute capability 8
  [ "$OLD_GPU" = 1 ] && kernels=$'  custom:\n    settings:\n      memory:\n        eval:\n          use_triton_triangle_kernels: false'
  cat > "$OUT/runner.yml" <<YAML
experiment_settings:
  seeds: [$SEEDS_CSV]
  use_msa_server: false
  use_templates: false
model_update:
  presets:
$presets
$kernels
output_writer_settings:
  write_full_confidence_scores: false
YAML
}

unit_command() {  # $1 target
  [ -n "${RUNNER_WRITTEN:-}" ] || { write_runner_yaml; RUNNER_WRITTEN=1; }   # once per session (this GPU)
  CMD=("$VENV/bin/run_openfold" predict --query-json "$IN_DIR/$1.json" --output-dir "$RAW/$1"
       --num-diffusion-samples "$SAMPLES" --use-msa-server=False --use-templates=False
       --runner-yaml "$OUT/runner.yml")
}

has_output() {
  [ "$(find "$RAW/$1" -name "*_confidences_aggregated.json" 2> /dev/null | wc -l)" -ge "$N_SEEDS" ]
}

