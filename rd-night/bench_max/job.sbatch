#!/bin/bash
#SBATCH -J consts_max
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:20:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1
module load intel-mkl/2025.3.0 >/dev/null 2>&1
export ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0 OMP_NUM_THREADS=1 OMP_TARGET_OFFLOAD=MANDATORY
D=$(dirname $(readlink -f $0))
echo HOST $(hostname); date; module list 2>&1 | tr '\n' ' '; echo
icpx --version | head -1; ifx --version | head -1
sycl-ls 2>&1 | head
echo "== ZE driver"; ls /usr/lib64/libze_intel_gpu* 2>/dev/null; rpm -qa 2>/dev/null | grep -i -E "level-zero|intel-level|igc|compute-runtime" | head
echo "== M1c"; $D/omp_empty
echo "== bench"; $D/bench
echo "== verbose geqrf N=784 (head)"
ONEAPI_DEVICE_SELECTOR=level_zero:gpu MKL_VERBOSE=1 ONEMKL_VERBOSE=1 $D/bench 2>&1 | grep -i -E "geqrf|ungqr|LAPACK|MKL_VERBOSE|ONEMKL" | head -12
