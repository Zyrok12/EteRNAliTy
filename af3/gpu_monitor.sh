#!/usr/bin/env bash
# Sample GPU memory every 500 ms as "<epoch seconds>, <MiB used>" lines (read by rnadata af3-collect).
# Usage: gpu_monitor.sh <out_file> &   (kill it when the job ends)
out=${1:?usage: gpu_monitor.sh out_file}
nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -lms 500 |
  while read -r mib; do
    echo "$(date +%s.%N), ${mib}"
  done > "$out"
