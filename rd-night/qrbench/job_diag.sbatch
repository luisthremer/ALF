#!/bin/bash
#SBATCH -J rdn_qrdiag
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:05:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1
module load intel-mkl/2025.3.0 >/dev/null 2>&1
export ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0 SYCL_UR_USE_LEVEL_ZERO_V2=1 OMP_NUM_THREADS=3 MKL_NUM_THREADS=3
D=$HOME/rd-night-2026-12-06/qr_max
echo "HOST $(hostname) JOB $SLURM_JOB_ID"; date
for v in v_omp v_tbb v_jit; do echo "=== $v"; srun -n 1 --cpus-per-task=224 --cpu-bind=none $D/$v 16 0 quick 0 2>&1 | grep -E "selftest|EXC|rror"; done
echo "=== v_omp, SYCL_UR_USE_LEVEL_ZERO_V2 unset"; SYCL_UR_USE_LEVEL_ZERO_V2= srun -n 1 --cpus-per-task=224 --cpu-bind=none $D/v_omp 16 0 quick 0 2>&1 | grep -E "selftest|EXC|rror" | head
date
