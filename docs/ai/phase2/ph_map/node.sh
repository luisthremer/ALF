#!/bin/bash
# PH-map R&D node script for job_bundle.sbatch. usage (as bundle arg): node_<A|B>.sh ; CFG lines: label|tile|qmc params
Q=$SCRATCH/qcf_rd_phmap; EXE=$Q/src/Prog/ALF.out; ST=$Q/src/Scripts_and_Parameters_files/Start
R=$Q/run_${NODE}_${SLURM_JOB_ID}; mkdir -p $R
. $Q/scripts/env_smuc2.sh
module load hdf5/1.14.5-intel25 >/dev/null 2>&1
export ZEX_NUMBER_OF_CCS=0:4,1:4,2:4,3:4,4:4,5:4,6:4,7:4
watch() { while :; do for d in $R/*_t*_*; do [ -f $d/data.h5 ] && echo "$(date +%s) $(basename $d) $(stat -c %Y $d/data.h5)"; done; sleep 1; done; }
watch > $R/watch.log & W=$!
pids=""
for c in "${CFG[@]}"; do
  IFS='|' read -r lab t qp <<< "$c"
  s=$(( t / 4 )); c0=$(( s * 56 + (t % 4) * 14 )); c1=$(( c0 + 13 ))
  for k in 0 1 2 3; do
    ( export ZE_AFFINITY_MASK=$t OMP_NUM_THREADS=3
      numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s \
        python3 $Q/scripts/run1.py $R/${lab}_t${t}_$k $EXE $ST $qp > $R/${lab}_t${t}_$k.run1 ) &
    pids="$pids $!"
  done
done
wait $pids
kill $W
cat $R/*_0.run1
