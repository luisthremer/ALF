#!/bin/bash
# #42 / KNOWN_ISSUES G12: A30 host time with and without -Mnofma. base = 73167d6f (production, PGI MPI HDF5 GPU=nvidia),
# nofma = 73167d6f + the configure.sh hunk of aebc17df (PR 65: -Mnofma for Prog/ under GPU=nvidia). Same cells, Nwrap 10.
# Per alternation i = 1..5 and build: host path (gpu_disable, HOST=1) and device path, s/sweep = (T(n) - T(lo)) / (n - lo).
cd ~/alf-gpu/work/warp-baseline
until grep -q BASELINE_slots_DONE logs/slots.log 2>/dev/null; do sleep 60; done
for i in 1 2 3 4 5; do
  for b in base nofma; do
    echo "== i $i build $b load $(cut -d' ' -f1-3 /proc/loadavg)"
    ./run_cell.sh $b sp_12 20 LO=5 TAG=fma_host_$i HOST=1 | grep -E "^rep|RESULT"
    ./run_cell.sh $b sp_12 20 LO=5 TAG=fma_dev_$i | grep -E "^rep|RESULT"
    ./run_cell.sh $b hub_24 8 LO=2 TAG=fma_host_$i HOST=1 | grep -E "^rep|RESULT"
    ./run_cell.sh $b hub_24 40 LO=10 TAG=fma_dev_$i | grep -E "^rep|RESULT"
  done
done
echo FMA_DONE
