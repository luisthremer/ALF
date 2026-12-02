#!/bin/bash
# P2.16b final A30 sweep (one GPU, one process): BIN L...
BIN=$1; shift
export OMP_NUM_THREADS=4
for L in "$@"; do
  case $L in 16) NP=16;; 24) NP=8;; 32) NP=4;; *) NP=2;; esac
  $BIN -L $L -W 4 -batched 0 -npass $NP -warm 1 | grep RESULT | sed 's/^/unbatched W=4: /'
  for W in 32 64 128; do
    for v in "-kmax 0" "-kmax 160" "-kmax 160 -fact 1"; do
      $BIN -L $L -W $W -npass $NP -warm 1 $v | grep RESULT | sed "s/^/W=$W $v: /"
    done
  done
done
