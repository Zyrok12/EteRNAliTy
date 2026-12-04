#!/usr/bin/env bash
# One-time setup of the data pipeline in MyDocker. Safe to re-run: finished steps are skipped.
# Usage (from the repo):  source scripts/mydocker_env.sh && bash scripts/setup_mydocker.sh
set -euo pipefail
: "${BASE:?source scripts/mydocker_env.sh first}"
REPO_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

echo "== 1/4 Python environment for the pipeline ($BASE/venvs/rnadata)"
if [ ! -x "$BASE/venvs/rnadata/bin/python" ]; then
  python3 -m venv "$BASE/venvs/rnadata"
fi
"$BASE/venvs/rnadata/bin/pip" install --quiet --upgrade pip
"$BASE/venvs/rnadata/bin/pip" install --quiet -e "$REPO_DIR[test,analysis]"

echo "== 2/4 MMseqs2, Infernal, US-align (micromamba, bioconda)"
if [ ! -x "$MAMBA_ROOT_PREFIX/bin/micromamba" ]; then
  mkdir -p "$MAMBA_ROOT_PREFIX"
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C "$MAMBA_ROOT_PREFIX" bin/micromamba
fi
if [ ! -x "$MAMBA_ROOT_PREFIX/envs/tools/bin/USalign" ]; then
  "$MAMBA_ROOT_PREFIX/bin/micromamba" create -y -q -n tools -c conda-forge -c bioconda \
      mmseqs2 infernal usalign
fi

echo "== 3/4 Rfam 15.1 covariance models (~45 MB download)"
RF="$RNA_CACHE/rfam"
mkdir -p "$RF"
[ -f "$RF/Rfam.clanin" ] || curl -sS -o "$RF/Rfam.clanin" https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/Rfam.clanin
if [ ! -f "$RF/Rfam.cm" ]; then
  curl -sS https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/Rfam.cm.gz | gunzip > "$RF/Rfam.cm.tmp"
  mv "$RF/Rfam.cm.tmp" "$RF/Rfam.cm"
fi
[ -f "$RF/Rfam.cm.i1m" ] || cmpress -F "$RF/Rfam.cm" > /dev/null

echo "== 4/4 Self-test"
mmseqs version
cmscan -h | sed -n 2p
# US-align must read the gzipped native files directly
NAT=$(ls "$REPO_DIR"/results/natives/*.pdb.gz | head -2)
USalign $NAT -mol RNA -outfmt 2 | tail -1
(cd "$REPO_DIR" && "$BASE/venvs/rnadata/bin/python" -m pytest -q 2>&1 | tail -1)
echo "Setup OK."
