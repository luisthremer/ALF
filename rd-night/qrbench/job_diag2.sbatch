#!/bin/bash
#SBATCH -J rdn_qrdiag2
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:08:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1
module load intel-mkl/2025.3.0 >/dev/null 2>&1
export ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0 OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OMP_PLACES=cores OMP_PROC_BIND=close
D=$HOME/rd-night-2026-12-06/qr_max
echo "HOST $(hostname) JOB $SLURM_JOB_ID"; date
R="srun -n 1 --cpus-per-task=224 --cpu-bind=none"
echo "=== chained, L0 v2 (x2)"; for i in 1 2; do SYCL_UR_USE_LEVEL_ZERO_V2=1 $R $D/qrbench_sycl 16 0 quick 0 2>&1 | grep -E "selftest (gemm|trsm|unmqr|colscale|prim)|EXC|rror"; done
echo "=== unchained v_omp, OpenCL backend"; ONEAPI_DEVICE_SELECTOR=opencl:gpu $R $D/v_omp 16 0 quick 0 2>&1 | grep -E "selftest|backend|EXC|rror" | head -24
echo "=== chained, L0 v2, N=784 rand/g10 quick"; date
SYCL_UR_USE_LEVEL_ZERO_V2=1 $R $D/qrbench_sycl 784 0,10 quick 0 2>&1 | grep -v "^# selftest"
date
