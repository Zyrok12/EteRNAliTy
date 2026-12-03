#!/usr/bin/env bash
# One-time OpenFold3 setup: Python env + OpenBind-0 weights (the default and newest weights of
# OpenFold3 0.5.x; training cutoff 2025-06-30). Safe to re-run.
# Usage (from the repo, on the GPU machine):  bash models/setup.sh openfold3
MODEL=openfold3
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
VERSION=0.5.1

echo "== 1/3 Python environment ($VENV)"
make_venv 3.12                               # openfold3 needs Python >= 3.12
pip_install "openfold3==$VERSION"

echo "== 2/3 Weights -> $WEIGHTS/openfold3"
mkdir -p "$WEIGHTS/openfold3"
cat > "$WEIGHTS/openfold3/setup_config.json" <<JSON
{"openfold_cache": "$WEIGHTS/openfold3", "param_directory": "$WEIGHTS/openfold3",
 "selected_parameters": "default", "run_integration_tests": false}
JSON
OPENFOLD_CACHE="$WEIGHTS/openfold3" "$VENV/bin/setup_openfold" --config "$WEIGHTS/openfold3/setup_config.json" \
  || die "setup_openfold failed"

echo "== 3/3 GPU check"
check_torch_gpu
CKPT=$(ls "$WEIGHTS/openfold3"/*.pt 2> /dev/null | head -1)
write_versions "package=openfold3 $VERSION" "weights=$(basename "${CKPT:-unknown}") (OpenBind-0, training cutoff 2025-06-30)"
echo "OpenFold3 ready. Next: bash models/run.sh openfold3 --smoke"
