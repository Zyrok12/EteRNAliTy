#!/usr/bin/env bash
# One-time Protenix setup: Python env + weights and data files. Safe to re-run.
# Usage (from the repo, on the GPU machine):  bash models/setup.sh protenix
MODEL=protenix
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
VERSION=2.0.0
NAME=protenix_base_20250630_v1.0.0

echo "== 1/3 Python environment ($VENV)"
make_venv 3.11
pip_install "protenix==$VERSION"

# Downloaded here so the first prediction times only the model. Same files and folders as
# protenix's own download_inference_cache (runner/inference.py, protenix/web_service/
# dependency_url.py, v2.0.0), which skips files that already exist. Templates are not used.
echo "== 2/3 Weights and data -> $WEIGHTS/protenix"
URL=https://protenix.tos-cn-beijing.volces.com
for f in "checkpoint/$NAME.pt" common/components.cif common/components.cif.rdkit_mol.pkl \
         common/clusters-by-entity-40.txt common/obsolete_release_date.csv; do
  dst="$WEIGHTS/protenix/$f"
  [ -s "$dst" ] && continue
  echo "   $f"
  mkdir -p "$(dirname "$dst")"
  curl -fL --retry 3 -o "$dst.part" "$URL/$f" && mv "$dst.part" "$dst" || die "download failed: $URL/$f"
done

echo "== 3/3 GPU check"
check_torch_gpu
write_versions "package=protenix $VERSION" "weights=$NAME (training cutoff 2025-06-30)"
echo "Protenix ready. Next: bash models/run.sh protenix --smoke"
