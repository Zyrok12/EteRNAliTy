#!/usr/bin/env bash
# One-time Boltz-2 setup: Python env + weights. Safe to re-run.
# Usage (from the repo, on the GPU machine):  bash models/setup.sh boltz2
MODEL=boltz2
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
VERSION=2.2.1

echo "== 1/3 Python environment ($VENV)"
make_venv 3.11
pip_install "boltz[cuda]==$VERSION"

echo "== 2/3 Weights (Boltz-2, training cutoff 2023-06-01) -> $WEIGHTS/boltz2"
mkdir -p "$WEIGHTS/boltz2"
"$VENV/bin/python" -c "from pathlib import Path; from boltz.main import download_boltz2; download_boltz2(Path('$WEIGHTS/boltz2'))" \
  || die "weight download failed"

echo "== 3/3 GPU check"
check_torch_gpu
write_versions "package=boltz $VERSION" "weights=boltz2 (training cutoff 2023-06-01)"
echo "Boltz-2 ready. Next: bash models/run.sh boltz2 --smoke"
