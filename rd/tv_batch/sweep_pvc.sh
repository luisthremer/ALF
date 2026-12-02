#!/bin/bash
# P2.16 sweep on one Max 1550 tile (flat hierarchy).  Usage: sweep_pvc.sh TILE L...
# 1 process runs: one CCS (whole tile); 4 process runs: 4 CCS per tile, as production w4 (ZEX_NUMBER_OF_CCS=t:4).
TILE=$1; shift
export ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=$TILE
s=$(( TILE / 4 )); c0=$(( s * 56 + (TILE % 4) * 14 )); c1=$(( c0 + 13 ))
PIN="numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s"
ccs() { export ZEX_NUMBER_OF_CCS=$(for t in 0 1 2 3 4 5 6 7; do printf '%s:%s,' $t $1; done | sed 's/,$//'); }
BIN="$PIN ./tvb_sycl"
for L in "$@"; do
  case $L in 16) NP=16;; 24) NP=8;; 32) NP=4;; *) NP=2;; esac
  ccs 1
  for W in 1 2 4 8 16; do $BIN -L $L -W $W -batched 1 -npass $NP -warm 1 | grep RESULT; done
  $BIN -L $L -W 4 -batched 0 -npass $NP -warm 1 | grep RESULT
  $BIN -L $L -W 4 -batched 0 -sync 0 -npass $NP -warm 1 | grep RESULT
  $BIN -L $L -W 16 -batched 1 -sync 0 -npass $NP -warm 1 | grep RESULT
  echo "ccs=1:"; ./run_mp.sh "$BIN" $L 4 1 0 1 $NP | grep AGG
  ccs 4
  echo "ccs=4:"
  for WP in 1 2; do ./run_mp.sh "$BIN" $L 4 $WP 0 1 $NP | grep AGG; done
  for WP in 2 4; do ./run_mp.sh "$BIN" $L 4 $WP 1 1 $NP | grep AGG; done
  $BIN -L $L -W 4 -batched 1 -npass $NP -warm 1 | sed 's/^/ccs4-1proc /' | grep RESULT
done
