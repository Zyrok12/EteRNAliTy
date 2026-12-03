#!/usr/bin/env bash
# Build an Apptainer image of AlphaFold 3 on the cluster (no Docker needed).
# Check first whether the cluster already provides AF3 (module avail alphafold / ask admins):
# if so, use that image and skip this script.
#
# Route: convert the official Dockerfile to an Apptainer definition with spython,
# then build with --fakeroot. Needs internet on the build node and ~20 GB of scratch.
# Usage: AF3_TAG=v3.0.1 bash models/af3/build_image.sh /scratch/$USER/af3
set -euo pipefail
DEST=${1:?usage: build_image.sh <dest_dir>}
TAG=${AF3_TAG:?set AF3_TAG to the AF3 release tag you will report in the methods}
mkdir -p "$DEST" && cd "$DEST"

[ -d alphafold3 ] || git clone https://github.com/google-deepmind/alphafold3.git
git -C alphafold3 fetch --tags && git -C alphafold3 checkout "$TAG"

python3 -m pip install --user --quiet spython
python3 -m spython recipe alphafold3/docker/Dockerfile > af3.def
# The Dockerfile COPYs the repo into /app/alphafold: make that path absolute for Apptainer.
sed -i "s#^\(\s*\)\. /app/alphafold#\1$DEST/alphafold3 /app/alphafold#" af3.def

apptainer build --fakeroot af3.sif af3.def
echo "Built $DEST/af3.sif from AF3 $TAG"
