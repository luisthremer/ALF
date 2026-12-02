#!/bin/bash
# P2.16b on SuperMUC-NG Phase 2: checks, then sweep_pvc_c.sh per L on its own GPU (tiles 0, 2, 4, 6) at the same time.
#SBATCH --job-name=p216c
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
export ZE_FLAT_DEVICE_HIERARCHY=FLAT OMP_NUM_THREADS=4
for a in "-kmax 0" "-kmax 160" "-kmax 160 -fact 1"; do ZE_AFFINITY_MASK=0 ./tvb_sycl -L 16 -W 4 -check 1 -npass 4 $a | grep -E "CHECK|walker 0"; done
i=0
for L in ${LS:-16 24 32 40}; do
  ./sweep_pvc_c.sh $(( 2 * i )) $L > sweepc_L$L.$SLURM_JOB_ID.txt 2>&1 &
  i=$(( i + 1 ))
done
wait
for L in ${LS:-16 24 32 40}; do echo "== L=$L"; cat sweepc_L$L.$SLURM_JOB_ID.txt; done
echo "end $(date -Is)"
