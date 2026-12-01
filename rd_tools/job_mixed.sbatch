#!/bin/bash
# Mixed-precision R&D (production-QCF-pinning-mixedprec): L=28 jakob_params, 4 chains per tile (ZEX_NUMBER_OF_CCS=4); 4 settings
# per node, each on 2 tiles (8 chains). Settings come from a file: one line "label|tiles|threads|env (space sep.)|qmc params".
# Usage: sbatch job_mixed.sbatch <settings file> [NS NB]
#SBATCH -J qcf_mx
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:12:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
SETF=$1; NS=${2:-1}; NB=${3:-4}
Q=$SCRATCH/qcf_rd_mixed; S=$Q/scripts; EXE=$Q/src/Prog/ALF.out; ST=$Q/src/Scripts_and_Parameters_files/Start
R=$Q/run_$(basename $SETF .txt)_$SLURM_JOB_ID; mkdir -p $R; cp $SETF $R/
. $S/env_smuc2.sh
module load hdf5/1.14.5-intel25 >/dev/null 2>&1
export ZEX_NUMBER_OF_CCS=0:4,1:4,2:4,3:4,4:4,5:4,6:4,7:4
BASE="L1=28 L2=28 Beta=28.d0 Dtau=0.1d0 N_Phi=392 N_SUN=2 N_FL=2 Mz=.F. Checkerboard=.T. Symm=.T. ham_T=1.d0 ham_chem=0.d0 ham_U=5.25d0 ham_h0=1.d0 Ltau=0 Sequential_scheme=\"submatrix\" NSweep=$NS NBin=$NB CPU_MAX=0.0"
export ALFSH_BLKFUSE=5 ALFSH_BLKPF=1 ALFSH_ASYNCBLK=1
watch() { while :; do for d in $R/*_t*; do [ -f $d/data.h5 ] && echo "$(date +%s.%N) $d $(stat -c %Y.%y $d/data.h5 | cut -d' ' -f1)"; done; sleep 1; done; }
watch > $R/watch.log & W=$!
pids=""
while IFS='|' read -r lab tiles th envs qp; do
  [ -z "$lab" ] && continue; case "$lab" in \#*) continue;; esac
  for t in $tiles; do
    s=$(( t / 4 )); c0=$(( s * 56 + (t % 4) * 14 )); c1=$(( c0 + 13 ))
    for k in 0 1 2 3; do
      ( export ZE_AFFINITY_MASK=$t OMP_NUM_THREADS=$th; for e in $envs; do export $e; done
        numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s \
          python3 $S/run1.py $R/${lab}_t${t}_$k $EXE $ST $BASE $qp > $R/${lab}_t${t}_$k.run1 ) &
      pids="$pids $!"
    done
  done
done < $SETF
wait $pids
kill $W
python3 $S/eval_h5scan.py $R $NS
for lab in $(cut -d'|' -f1 $SETF | grep -v '^#'); do echo "== $lab"; grep -h ALFRD_PROF $R/${lab}_t*_0/stdout | head -8; done
