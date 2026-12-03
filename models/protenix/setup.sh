#!/usr/bin/env bash
# One-time Protenix setup: Python env. The weights download on the first prediction (smoke run).
# Usage (from the repo, on the GPU machine):  bash models/setup.sh protenix
MODEL=protenix
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
VERSION=2.0.0

echo "== 1/2 Python environment ($VENV)"
make_venv 3.11
pip_install "protenix==$VERSION"
mkdir -p "$WEIGHTS/protenix"

echo "== 2/2 GPU check"
check_torch_gpu
write_versions "package=protenix $VERSION" "weights=protenix_base_20250630_v1.0.0 (training cutoff 2025-06-30)"
echo "Protenix ready. Next: bash models/run.sh protenix --smoke   (downloads the weights first)"
