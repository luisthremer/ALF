#!/bin/bash
# bench_prec on one tile (1 process) and on one tile with 4 processes (as the 4-chain production layout). Usage: sbatch job_bench.sbatch
#SBATCH -J qcf_mxb
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:06:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
Q=$SCRATCH/qcf_rd_mixed; . $Q/scripts/env_smuc2.sh
export ZE_AFFINITY_MASK=0
for n in 784 1568; do $Q/scripts/bench_prec $n; done
echo "== 4 processes on tile 1 (ZEX_NUMBER_OF_CCS=1:4)"
export ZE_AFFINITY_MASK=1 ZEX_NUMBER_OF_CCS=1:4
for k in 0 1 2 3; do $Q/scripts/bench_prec 784 > bench4_$k.$SLURM_JOB_ID & done; wait; cat bench4_*.$SLURM_JOB_ID; rm -f bench4_*.$SLURM_JOB_ID
