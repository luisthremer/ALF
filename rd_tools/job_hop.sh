#!/bin/bash
# Bundle-runner body (1 node): dense pin hopping (tiles 0,1) vs checkerboard (tiles 2,3), same L; NCH chains per tile.
# usage (bundle passes no args): edit via env: L BETA NCH NB TAG  e.g.  L=28 BETA=4 NCH=4 NB=3 TAG=L28 bash job_hop.sh
module load slurm_setup >/dev/null 2>&1
Q=$SCRATCH/qcf_rd_hopcb; S=$Q/scripts; EXE=$Q/src/Prog/ALF.out; ST=$Q/src/Scripts_and_Parameters_files/Start
R=$Q/run_${TAG}_$SLURM_JOB_ID; mkdir -p $R
. $S/env_smuc2.sh
module load hdf5/1.14.5-intel25 >/dev/null 2>&1
export ZEX_NUMBER_OF_CCS=0:4,1:4,2:4,3:4,4:4,5:4,6:4,7:4
rm -rf $R/stD $R/stC; cp -r $ST $R/stC; cp -r $ST $R/stD
sed -i 's/^\(ham_h0 .*\)$/\1\nham_pin_dense = .T./' $R/stD/parameters
NWRAP=${NWRAP:-10}
BASE="L1=$L L2=$L Beta=${BETA}d0 Dtau=0.1d0 N_Phi=$((L*L/2)) N_SUN=2 N_FL=2 Mz=.F. Checkerboard=.T. Symm=.T. ham_T=1.d0 ham_chem=0.d0 ham_U=5.25d0 ham_h0=1.d0 Ltau=0 Sequential_scheme=\"submatrix\" NSweep=1 NBin=$NB CPU_MAX=0.0 Nwrap=$NWRAP N_delay=32"
watch() { while :; do for d in $R/*_t*; do [ -f $d/data.h5 ] && echo "$(date +%s.%N) $d $(stat -c %Y.%y $d/data.h5 | cut -d' ' -f1)"; done; sleep 1; done; }
watch > $R/watch.log & W=$!
pids=""
for cfg in "dense|0 1|stD" "cb|2 3|stC"; do
  IFS='|' read -r lab tiles st <<< "$cfg"
  for t in $tiles; do
    s=$(( t / 4 )); c0=$(( s * 56 + (t % 4) * 14 )); c1=$(( c0 + 13 ))
    for k in $(seq 0 $((NCH-1))); do
      ( export ZE_AFFINITY_MASK=$t OMP_NUM_THREADS=3
        numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s \
          timeout ${TMAX:-2400} python3 $S/run1.py $R/${lab}_t${t}_$k $EXE $R/$st $BASE > $R/${lab}_t${t}_$k.run1 ) &
      pids="$pids $!"
    done
  done
done
wait $pids; kill $W
