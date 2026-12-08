#!/bin/bash
# #42: two more repetitions for the A30 cells with one disturbed repetition (shared box); median of 5 with the first three
cd ~/alf-gpu/work/warp-baseline
for x in "hub_16 0 53 13" "hub_24 1 16 4" "hub_32 1 10 3" "pv_16 0 74 18" "pv_16 1 51 12" "pv_32 1 7 1"; do
  set -- $x; echo "== $1 ltau $2 n $3 lo $4"; ./run_cell.sh base $1 $3 LO=$4 REPS=2 LTAU=$2 TAG=x$2
done
echo EXTRA_DONE
