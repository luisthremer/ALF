#!/bin/bash
# one-off diagnostic: plain-text build, one process, eu-stack samples every 1 s (where does the per-bin time go?)
# sbatch sample_stacks.sbatch BUILD_DIR CELL NSWEEP NBIN
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:15:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o /dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/logs/%x.%j.out
module load slurm_setup
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1; module unload intel-mkl >/dev/null 2>&1; module load intel-mkl/2025.3.0 hdf5/1.14.5-intel25 >/dev/null 2>&1
H=/dss/dsshome1/0C/di38zuw/rd-night-2026-12-06
D=$H/runs/stack_$SLURM_JOB_ID; mkdir -p $D/samples; cd $D
python3 $H/harness_max/gen_cell.py $1 $2 $D $3 --nbin $4
export OMP_TARGET_OFFLOAD=MANDATORY ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "job $SLURM_JOB_ID node $(hostname) start $(date -Is)"
$1/Prog/ALF.out > stdout 2>&1 &
P=$!
while kill -0 $P 2>/dev/null; do eu-stack -p $P > samples/$(date +%s.%N).txt 2>&1; sleep 1; done
echo "end $(date -Is)"; grep "CPU Time" info
