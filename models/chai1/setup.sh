#!/usr/bin/env bash
# One-time Chai-1 setup: Python env + weights. Safe to re-run.
# Usage (from the repo, on the GPU machine):  bash models/setup.sh chai1
MODEL=chai1
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
VERSION=0.6.1

echo "== 1/3 Python environment ($VENV)"
make_venv 3.11
pip_install "chai_lab==$VERSION"

# Downloaded here so the first prediction times only the model: the six model components every
# fold loads and the conformer cache (chai_lab/utils/paths.py and chai1.py, v0.6.1). Files
# already there are skipped. ESM embeddings (protein only) are not used, so not downloaded.
echo "== 2/3 Weights -> $WEIGHTS/chai1"
mkdir -p "$WEIGHTS/chai1"
CHAI_DOWNLOADS_DIR="$WEIGHTS/chai1" "$VENV/bin/python" - <<'PY' || die "weight download failed"
from chai_lab.utils import paths
for name in ("feature_embedding.pt", "bond_loss_input_proj.pt", "token_embedder.pt",
             "trunk.pt", "diffusion_module.pt", "confidence_head.pt"):
    print("  ", paths.chai1_component(name))
conformers = getattr(paths, "cached_conformers", None)
if conformers is not None:
    print("  ", conformers.get_path())
PY

echo "== 3/3 GPU check"
check_torch_gpu
write_versions "package=chai_lab $VERSION" "weights=chai-1 (training cutoff 2021-01-12)"
echo "Chai-1 ready. Next: bash models/run.sh chai1 --smoke"
