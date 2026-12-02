#!/bin/bash
# P2.16 sweep on one GPU (tile): BIN, list of L. Configurations per L:
#   1 process unbatched (ALF today with N_walkers = W, sync after each launch as ALF), 1 process batched W = 1..16,
#   4 processes unbatched (production layout w4: 1 walker each; = ALF w4t3), 4 processes batched (W/4 each), unbatched without syncs.
BIN=$1; shift
for L in "$@"; do
  case $L in 16) NP=16;; 24) NP=8;; 32) NP=4;; *) NP=2;; esac
  for W in 1 2 4 8 16 32; do
    $BIN -L $L -W $W -batched 1 -npass $NP -warm 1 | grep RESULT
  done
  $BIN -L $L -W 4 -batched 0 -npass $NP -warm 1 | grep RESULT
  $BIN -L $L -W 4 -batched 0 -sync 0 -npass $NP -warm 1 | grep RESULT
  $BIN -L $L -W 16 -batched 1 -sync 0 -npass $NP -warm 1 | grep RESULT
  for WP in 1 2; do ./run_mp.sh $BIN $L 4 $WP 0 1 $NP | grep AGG; done
  for WP in 2 4; do ./run_mp.sh $BIN $L 4 $WP 1 1 $NP | grep AGG; done
done
