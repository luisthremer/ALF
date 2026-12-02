#!/bin/bash
# P2.16b tuning on one Max 1550 tile.  Usage: sweep_pvc_c.sh TILE L...
TILE=$1; shift
export ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=$TILE RUN_TIMEOUT=${RUN_TIMEOUT:-240}
s=$(( TILE / 4 )); c0=$(( s * 56 + (TILE % 4) * 14 )); c1=$(( c0 + 13 ))
PIN="numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s"
ccs() { export ZEX_NUMBER_OF_CCS=$(for t in 0 1 2 3 4 5 6 7; do printf '%s:%s,' $t $1; done | sed 's/,$//'); }
BIN="$PIN ./tvb_sycl"
for L in "$@"; do
  case $L in 16) NP=16;; 24) NP=8;; 32) NP=4;; *) NP=2;; esac
  ccs 1; export OMP_NUM_THREADS=4
  for W in 64 128; do echo "1P W=$W -kmax 0: $(timeout $RUN_TIMEOUT $BIN -L $L -W $W -npass $NP -warm 1 -kmax 0 | grep RESULT | cut -c1-150)"; done
  ccs 4; export OMP_NUM_THREADS=1
  for WP in 8 16; do
    for v in "-kmax 0" "-kmax 120" "-kmax 160" "-kmax 160 -fact 1" "-kmax 240 -fact 1"; do
      echo "4P x$WP $v: $(./run_mp.sh "$BIN $v" $L 4 $WP 1 1 $NP 30 | grep AGG)"
    done
  done
  echo "4P x1 unbatched (production): $(./run_mp.sh "$BIN" $L 4 1 0 1 $NP 30 | grep AGG)"
done
