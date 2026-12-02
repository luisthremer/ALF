#!/bin/bash
# usage: sbatch -N1 -J name -p test|general -t HH:MM:SS run_set.sh LISTFILE
# LISTFILE line: SIDE MODEL L LTAU LAYOUT NBIN [XTRA]     SIDE cpu|gpu; LAYOUT cpu "T:1", gpu "W:T"; XTRA beta (hub...) or Theta (hubp)
#SBATCH --output=%x.%j.log
#SBATCH --error=%x.%j.err
#SBATCH --no-requeue
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --account=pn93la
#SBATCH --exclude=i20r02c06s02,i20r02c06s06,i20r03c06s06
A=/hppfs/work/pn73xu/di38zuw/SPEEDUP_2026-12-02; J=$A/jobs
source $J/env_intel_pvc.sh
export I_MPI_PIN=0 OMP_PROC_BIND=close OMP_PLACES=cores
RD=$A/${RUNDIR:-runs}; SHM=/dev/shm/sng2_${SLURM_JOB_ID}; mkdir -p $SHM $RD
echo "job $SLURM_JOB_ID host $(hostname) list $1 start $(date -Is)"
while read -r SIDE MODEL L LTAU LAY NBIN XT; do
  [ -z "$SIDE" ] || [[ $SIDE == \#* ]] && continue
  a=${LAY%:*}; b=${LAY#*:}
  if [ $SIDE = cpu ]; then
    EXE=$A/buildL_cpu-pp/Prog/ALF.out; unset OMP_TARGET_OFFLOAD W; export MODE=cpu T=$a; NR=$(( (56 / a) * 2 )); TH=$a; TAG=t${a}
  else
    EXE=${GPUEXE:-$A/build_pp/Prog/ALF.out}; unset T; export MODE=gpu W=$a OMP_TARGET_OFFLOAD=MANDATORY ZE_FLAT_DEVICE_HIERARCHY=FLAT ALF_UNSTABLE_THRESHOLD=1e-4
    export LIBOMPTARGET_LEVEL_ZERO_STAGING_BUFFER_SIZE=1048576 ALFSH_ASYNCBLK=1 ALFSH_DEVQR=2 ALFSH_DEVUNMQR=1 ALFSH_QRNB=16 ALFSH_OBSCORR=1 ALFSH_BLKFUSE=5 ALFSH_BLKPF=1
    NR=$(( 8 * a )); TH=$b; TAG=w${a}t${b}
    c=$(( a < 4 ? a : 4 )); export ZEX_NUMBER_OF_CCS=$(for t in 0 1 2 3 4 5 6 7; do printf '%s:%s,' $t $c; done | sed 's/,$//')
  fi
  export NR OMP_NUM_THREADS=$TH MKL_NUM_THREADS=$TH
  R=${SIDE}_L${L}_${MODEL}_lt${LTAU}_${TAG}${XT:+_x$XT}_r1; D=$SHM/$R; mkdir -p $D/Temp_0; cd $D
  python3 $J/mk.py $J/template_parameters_RUN_L24.txt $MODEL $L $LTAU $NR $NBIN $XT > parameters || { echo "mk.py failed $R"; continue; }
  cp parameters Temp_0/parameters
  python3 -c "import random; random.seed(1000+$L); print('\n'.join('%12d' % random.randint(1, 2**30) for _ in range($NR)))" > seeds
  echo "== $R ranks $NR threads $TH start $(date -Is)"
  XP=""; [ $SIDE = gpu ] && { xpu-smi dump -d -1 -m 0,1,8,9,11 -i 1 > xpu.txt 2>&1 < /dev/null & XP=$!; }
  T0=$(date +%s%N)
  timeout ${RUN_TIMEOUT:-9000} mpiexec -bootstrap fork -hosts $(hostname) -n $NR -ppn $NR $J/pin.sh $EXE > run.log 2>&1 < /dev/null & P=$!
  python3 $J/watch.py $D/Temp_0/data.h5 $P > watch.txt < /dev/null & WP=$!
  wait $P; RC=$?; T1=$(date +%s%N); wait $WP; [ -n "$XP" ] && kill $XP
  echo "side=$SIDE L=$L beta=${XT:-4} nbin=$NBIN tag=${MODEL}_lt${LTAU}_${TAG}${XT:+_x$XT} rep=1 ranks=$NR threads=$TH w=${W:-} rc=$RC t0_ns=$T0 t1_ns=$T1 node=$(hostname) job=$SLURM_JOB_ID exe=$EXE" > meta.txt
  echo "   rc=$RC wall $(( (T1 - T0) / 1000000 )) ms, bin writes $(wc -l < watch.txt)"
  grep -E "Sequential scheme|AUTO" Temp_0/info | head -2; grep -A1 -E "Precision Green" Temp_0/info | tail -1; grep -E "Acceptance" Temp_0/info | tail -1
  rm -f Temp_0/confout_* confout_*; cp -r $D $RD/${R}_$SLURM_JOB_ID; rm -rf $D
done < "$1"
rm -rf $SHM; echo "end $(date -Is)"
