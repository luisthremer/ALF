#!/bin/bash
# usage: sbatch -N n -J name -t HH:MM:SS multi.sh ITEM...   ITEM = L:T:NBIN:BETA ; one full node per item (srun step)
#SBATCH --output=%x.%j.log
#SBATCH --error=%x.%j.err
#SBATCH --no-requeue
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --account=pn73xu
#SBATCH --partition=test
A=/hppfs/work/pn73xu/di38zuw/SNG1_BENCH_2026-11-30; J=$A/jobs
module load slurm_setup >/dev/null 2>&1
echo "job $SLURM_JOB_ID nodes $SLURM_JOB_NODELIST items $* start $(date -Is)"
for it in "$@"; do
  IFS=: read L T NB BE <<< "$it"
  srun -N1 -n1 -c 96 --cpu-bind=none --mem=0 --exclusive bash $J/run_layout.sh $L $T $NB $BE > $A/logs/${SLURM_JOB_NAME}.${SLURM_JOB_ID}.L${L}_b${BE}_t${T}.log 2>&1 &
  sleep 2
done
wait; echo "end $(date -Is)"
