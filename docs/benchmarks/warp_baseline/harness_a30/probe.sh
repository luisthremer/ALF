#!/bin/bash
# #42 A30 probe: one run of 2 sweeps (incl. start-up) per cell, release build; one GPU process at a time via the flock lock (run_cell.sh)
cd ~/alf-gpu/work/warp-baseline
for c in hub_16 hub_24 hub_32 pv_16 pv_24 pv_32 tv_16 tv_24 tv_32 kondo_12 kondo_16 kondo_24 sp_12 sp_16 sp_24 z2_8 z2_12 z2_16 lrc_8 lrc_12 lrc_16; do
  for lt in 0 1; do echo "== $c ltau $lt"; ./run_cell.sh base $c 2 ONCE=1 LTAU=$lt TAG=probe$lt; done
done
echo PROBE_DONE
