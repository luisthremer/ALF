#!/bin/bash
# GPU: 3 repeats of (short, long) x (Heat on, off) per lattice; then the GPU=none build of the same compiler once (long runs)
cd ~/heatcur-gpu
for rep in 1 2 3; do
  for c in "8 8 10 50" "16 8 5 25" "16 16 4 16" "32 16 2 8"; do set -- $c
    for h in .T. .F.; do ./timecase.sh gpu$rep $1 $2 $3 $h; ./timecase.sh gpu$rep $1 $2 $4 $h; done
  done
done
for c in "8 8 50" "16 8 25" "16 16 16" "32 16 8"; do set -- $c
  for h in .T. .F.; do ./timecase.sh cpu $1 $2 $3 $h ~/heatcur-gpu/ALF-cpu/Prog/ALF.out; done
done
echo SERIES_DONE
