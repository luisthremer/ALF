#!/bin/bash
# usage: slbatch.sh NAME NRUN L1 L2 BETA NT U NBINS NSWEEPS LATTICE(pi|sq) DIAG [EXTRA FLAGS]
# Starts NRUN independent single-thread SL runs in $RUNS/NAME/r<k>.
RUNS=${RUNS:-$HOME/heatcur/runs}; here=$(cd $(dirname $0) && pwd)
name=$1; nrun=$2; shift 2
for k in $(seq 1 $nrun); do
  (nohup $here/slrun.sh $RUNS/$name/r$k "$@" > /dev/null 2>&1 < /dev/null &)
  sleep 1.1   # SL seeds from the clock
done
