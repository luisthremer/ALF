#!/bin/bash
# P2.16b variants on one Max 1550 tile.  Usage: sweep_pvc_b.sh TILE L...
TILE=$1; shift
export ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=$TILE OMP_NUM_THREADS=4 RUN_TIMEOUT=${RUN_TIMEOUT:-240}
s=$(( TILE / 4 )); c0=$(( s * 56 + (TILE % 4) * 14 )); c1=$(( c0 + 13 ))
PIN="numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s"
ccs() { export ZEX_NUMBER_OF_CCS=$(for t in 0 1 2 3 4 5 6 7; do printf '%s:%s,' $t $1; done | sed 's/,$//'); }
BIN="$PIN ./tvb_sycl"
for L in "$@"; do
  case $L in 16) NP=16;; 24) NP=8;; 32) NP=4;; *) NP=2;; esac
  ccs 1
  for v in "-kmax 0" "-kmax 160" "-kmax 160 -fact 1" "-kmax 320 -fact 1" "-kmax 640 -fact 1"; do
    for W in 32 64; do
      echo "1P W=$W $v: $(timeout $RUN_TIMEOUT $BIN -L $L -W $W -npass $NP -warm 1 $v | grep RESULT | cut -c1-150)"
    done
  done
  echo "1P W=32 -kmax 160 -fact 1 -sync 0: $(timeout $RUN_TIMEOUT $BIN -L $L -W 32 -npass $NP -warm 1 -kmax 160 -fact 1 -sync 0 | grep RESULT | cut -c1-150)"
  ccs 4
  export OMP_NUM_THREADS=1
  for v in "-kmax 0" "-kmax 160" "-kmax 160 -fact 1"; do
    echo "4P x8 $v: $(./run_mp.sh "$BIN $v" $L 4 8 1 1 $NP 30 | grep AGG)"
  done
  export OMP_NUM_THREADS=4
done
