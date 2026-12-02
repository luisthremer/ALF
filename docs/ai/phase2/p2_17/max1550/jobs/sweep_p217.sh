#!/bin/bash
#SBATCH --job-name=p217_sweep
#SBATCH --output=%x.%j.log
#SBATCH --error=%x.%j.err
#SBATCH --no-requeue
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:59:00
# P2.17 item 2: one process on one Max 1550 tile (ZE_AFFINITY_MASK=0), OMP_NUM_THREADS=3, NBin=1, NSweep 1 and 3, timers on
# (ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1). Adapted from the P213 prof.sh (same environment and pinning), paths changed to $SCRATCH/P217.
# usage: sbatch sweep_p217.sh LISTFILE
# LISTFILE line: NAME MODEL L LTAU XTRA ENVX   (XTRA: Theta for hubp, or -; ENVX: one extra VAR=value, or -)
A=${SCRATCH:?SCRATCH not set}/P217; J=$A/jobs
source $J/env_intel_pvc.sh
module load hdf5/1.14.5-intel25
EXE=${EXE:-$A/build_nompi/Prog/ALF.out}
case "$EXE" in "$A"/build_*/Prog/ALF.out) ;; *) echo "refusing EXE=$EXE"; exit 1;; esac
export TMPDIR=$A/tmp
export OMP_TARGET_OFFLOAD=MANDATORY ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0 ALF_UNSTABLE_THRESHOLD=1e-4
export LIBOMPTARGET_LEVEL_ZERO_STAGING_BUFFER_SIZE=1048576 ALFSH_ASYNCBLK=1 ALFSH_DEVQR=2 ALFSH_DEVUNMQR=1 ALFSH_QRNB=16 ALFSH_OBSCORR=1 ALFSH_BLKFUSE=5 ALFSH_BLKPF=1
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_NUM_THREADS=3 MKL_NUM_THREADS=3
RD=$A/runs/sweep; mkdir -p $RD; SHM=$A/tmp/sweep_$SLURM_JOB_ID; mkdir -p $SHM
EMD5=$(md5sum $EXE | cut -c1-32)
echo "job $SLURM_JOB_ID host $(hostname) exe $EXE md5 $EMD5 start $(date -Is)"
while read -r NAME MODEL L LTAU XTRA ENVX; do
  [ -z "$NAME" ] || [[ $NAME == \#* ]] && continue
  [ "$XTRA" = - ] && XTRA=""
  [ "$ENVX" = - ] && ENVX=""
  for NSW in 1 3; do
    R=${NAME}_nsw${NSW}; D=$SHM/$R; rm -rf $D; mkdir -p $D/Temp_0; cd $D
    NSW=$NSW python3 $J/mk.py $J/template_parameters_RUN_L24.txt $MODEL $L $LTAU 1 1 $XTRA | sed 's/mpi_per_parameter_set *= *1/mpi_per_parameter_set = 1/' > parameters
    cp parameters Temp_0/parameters
    python3 -c "import random; random.seed(1000+$L); print('%12d' % random.randint(1, 2**30))" > seeds
    echo "== $R start $(date -Is)"
    T0=$(date +%s.%N)
    ( export ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1; [ -n "$ENVX" ] && export "$ENVX"; exec numactl --physcpubind=0-2,112-114 --membind=0 $EXE > run.log 2>&1 < /dev/null )
    RC=$?; T1=$(date +%s.%N)
    WALL=$(python3 -c "print(round($T1-$T0,3))")
    echo "name=$NAME model=$MODEL L=$L ltau=$LTAU nsw=$NSW xtra=${XTRA:--} envx=${ENVX:--} rc=$RC wall_s=$WALL job=$SLURM_JOB_ID exe_md5=$EMD5" > meta.txt
    cat meta.txt
    rm -f Temp_0/confout_* confout_*
    mkdir -p $RD/$R; cp -r $D/. $RD/$R/
    rm -rf $D
  done
done < "$1"
rm -rf $SHM; echo "end $(date -Is)"
