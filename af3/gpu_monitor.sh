#!/usr/bin/env bash
# Sample GPU memory every 0.5 s as "<epoch seconds>, <MiB used>" lines (read by rnadata af3-collect).
# Usage: gpu_monitor.sh <out_file> &    then: kill <pid>
# One short nvidia-smi call per sample (not `nvidia-smi -lms`), so killing this script
# leaves no nvidia-smi process behind.
out=${1:?usage: gpu_monitor.sh out_file}
trap 'exit 0' TERM INT
while true; do
  mib=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits | head -1)
  echo "$(date +%s.%N), ${mib}" >> "$out"
  sleep 0.5
done
