#!/bin/bash
# run_a30.sh <log> <args...> -- runs qrbench_cuda under the GPU lock of the R&D night (mkdir lock, 30 s retries, <= 60 min).
LOCK=~/rd-night-2026-12-06/gpu.lock
LOG=$1; shift
for i in $(seq 1 120); do
  if mkdir "$LOCK" 2>/dev/null; then break; fi
  [ $i = 120 ] && { echo "lock not obtained after 60 min" >&2; exit 3; }
  sleep 30
done
trap 'rmdir "$LOCK"' EXIT
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1   # host zpotrf of the host-Cholesky variant (b=64 took 7.8 ms with the default threads)
{ date; hostname; nvidia-smi --query-gpu=name,driver_version,clocks.sm,clocks.max.sm --format=csv,noheader
  echo "commit: $(cat COMMIT 2>/dev/null)"; echo "cmd: ./qrbench_cuda $*"
  ./qrbench_cuda "$@"; echo "rc=$?"; date; } > "$LOG" 2>&1
