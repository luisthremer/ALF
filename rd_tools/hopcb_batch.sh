#!/bin/bash
# usage: hopcb_batch.sh TAG L beta dtau U nbin nseed   -> runs dense (d1) and checkerboard (d0), nseed seeds each, in parallel
H=/Users/luis/Documents/_WORK/Projects/QCF/ALF-hopcb/rd_tools; E=/private/tmp/claude-501/alf_hopcb.out
TAG=$1; L=$2; B=$3; DT=$4; U=$5; NB=$6; NS=$7
cd /private/tmp/claude-501/h
for s in $(seq 1 $NS); do for d in 0 1; do
  python3.13 $H/hopcb_run.py ${TAG}_d${d}_s$s $E $L $B $DT $U $d $NB 10 $((s*7919)) > ${TAG}_d${d}_s$s.log 2>&1 &
done; done; wait
