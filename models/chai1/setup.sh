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
# fold loads and the conformer cache, about 1.3 GB, at the URLs and paths chai_lab uses
# (chai_lab/utils/paths.py and chai1.py, v0.6.1). chai_lab skips any file already at its path.
# Its own downloader shows no progress, cannot resume, and leaves a temporary copy behind each
# time a download fails. ESM embeddings (protein only) are not used, so not downloaded.
echo "== 2/3 Weights -> $WEIGHTS/chai1"
W="$WEIGHTS/chai1"
URL=https://chaiassets.com/chai1-inference-depencencies
for f in feature_embedding.pt bond_loss_input_proj.pt token_embedder.pt trunk.pt \
         diffusion_module.pt confidence_head.pt; do
  download "$URL/models_v2/$f" "$W/models_v2/$f"
done
download "$URL/conformers_v1.apkl" "$W/conformers_v1.apkl"
# Leftovers of chai_lab's own downloader (failed attempts), which can be hundreds of MB each.
find "$W" -name "*.download_tmp_*" -delete 2> /dev/null

echo "== 3/3 GPU check"
check_torch_gpu
write_versions "package=chai_lab $VERSION" "weights=chai-1 (training cutoff 2021-01-12)"
echo "Chai-1 ready. Next: bash models/run.sh chai1 --smoke"
