#!/bin/bash
# P2.16 on SuperMUC-NG Phase 2: checks, then one sweep per L on its own GPU (tiles 0, 2, 4, 6), all four at once.
# usage (from the folder of the binary): sbatch job_pvc.sh
#SBATCH --job-name=p216
#SBATCH --output=%x.%j.log
#SBATCH --error=%x.%j.err
#SBATCH --no-requeue
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:30:00
cd "$SLURM_SUBMIT_DIR"
source ./env_pvc.sh
echo "job $SLURM_JOB_ID host $(hostname) start $(date -Is)"
export ZE_FLAT_DEVICE_HIERARCHY=FLAT
ZE_AFFINITY_MASK=0 ./tvb_sycl -L 8 -W 3 -check 1 -npass 6
ZE_AFFINITY_MASK=0 ./tvb_sycl -L 16 -W 4 -check 1 -npass 4
ZE_AFFINITY_MASK=0 ./tvb_sycl -L 8 -W 2 -check 1 -npass 6 -symm 0 -V 1
i=0
for L in ${LS:-16 24 32 40}; do
  ./sweep_pvc.sh $(( 2 * i )) $L > sweep_L$L.$SLURM_JOB_ID.txt 2>&1 &
  i=$(( i + 1 ))
done
wait
for L in ${LS:-16 24 32 40}; do echo "== L=$L"; cat sweep_L$L.$SLURM_JOB_ID.txt; done
echo "end $(date -Is)"
