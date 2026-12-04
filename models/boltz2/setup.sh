#!/usr/bin/env bash
# One-time Boltz-2 setup: Python env + weights. Safe to re-run.
# Usage (from the repo, on the GPU machine):  bash models/setup.sh boltz2
MODEL=boltz2
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
VERSION=2.2.1

echo "== 1/3 Python environment ($VENV)"
make_venv 3.11
pip_install "boltz[cuda]==$VERSION"

# The files boltz's own download_boltz2 fetches (boltz/main.py, v2.2.1), about 6.2 GB. Its
# downloader shows no progress, cannot resume, and takes a cut-off file for a complete one;
# `boltz predict` calls it too, and skips every file that is already here. The affinity model
# is not used for RNA, but boltz predict downloads it anyway if it is missing. (Boltz's first
# URL, model-gateway.boltz.bio, redirects to these same Hugging Face files.)
echo "== 2/3 Weights (Boltz-2, training cutoff 2023-06-01) -> $WEIGHTS/boltz2"
W="$WEIGHTS/boltz2"
URL=https://huggingface.co/boltz-community/boltz-2/resolve/main
for f in mols.tar boltz2_conf.ckpt boltz2_aff.ckpt; do download "$URL/$f" "$W/$f"; done
# Molecule library: unpacked once, and again if an earlier unpacking did not finish.
if [ ! -f "$W/mols/.unpacked" ]; then
  echo "   unpacking mols.tar (many small files: takes a while)"
  rm -rf "$W/mols"
  tar -xf "$W/mols.tar" -C "$W" && touch "$W/mols/.unpacked" || die "could not unpack $W/mols.tar"
fi

echo "== 3/3 GPU check"
check_torch_gpu
write_versions "package=boltz $VERSION" "weights=boltz2 (training cutoff 2023-06-01)"
echo "Boltz-2 ready. Next: bash models/run.sh boltz2 --smoke"
