#!/usr/bin/env bash
# One-time Chai-1 setup: Python env. The weights download on the first prediction (smoke run).
# Usage (from the repo, on the GPU machine):  bash models/setup.sh chai1
MODEL=chai1
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
VERSION=0.6.1

echo "== 1/2 Python environment ($VENV)"
make_venv 3.11
pip_install "chai_lab==$VERSION"
mkdir -p "$WEIGHTS/chai1"

echo "== 2/2 GPU check"
check_torch_gpu
write_versions "package=chai_lab $VERSION" "weights=chai-1 (training cutoff 2021-01-12)"
echo "Chai-1 ready. Next: bash models/run.sh chai1 --smoke   (downloads the weights first)"
