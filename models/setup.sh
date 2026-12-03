#!/usr/bin/env bash
# Install ONE model: its Python environment and weights. Safe to re-run.
# Usage:  bash models/setup.sh <boltz2 | chai1 | protenix | openfold3>
MODELS="boltz2 chai1 protenix openfold3"
MODEL=${1:-}
if [[ " $MODELS " != *" $MODEL "* ]] || [ -z "$MODEL" ]; then
  echo "usage: bash models/setup.sh <model>   (model: ${MODELS// / | })"; exit 1
fi
exec bash "$(dirname "${BASH_SOURCE[0]}")/$MODEL/setup.sh"
