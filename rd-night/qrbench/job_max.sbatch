#!/bin/bash
#SBATCH -J rdn_qr
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:20:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
# job_max.sbatch "<Ns>" "<ks>" <set> <extras> "<thread list>" -- one Max 1550 tile, qrbench_sycl once per host-thread count.
module load slurm_setup
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1
module load intel-mkl/2025.3.0 >/dev/null 2>&1
export ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0
export OMP_PLACES=cores OMP_PROC_BIND=close
D=$HOME/rd-night-2026-12-06/qr_max
NS=${1:-784}; KS=${2:-0,10}; SET=${3:-quick}; EX=${4:-0}; THR=${5:-"3"}; BIN=${6:-qrbench_sycl}; BE=${7:-l0}
# backend: l0 = Level Zero v2 adapter (the default adapter fails on these nodes), cl = OpenCL
if [ "$BE" = cl ]; then export ONEAPI_DEVICE_SELECTOR=opencl:gpu; else export SYCL_UR_USE_LEVEL_ZERO_V2=1; fi
echo "HOST $(hostname) JOB $SLURM_JOB_ID"; date; module list 2>&1 | tr '\n' ' '; echo; icpx --version | head -1
echo "commit: $(cat $D/COMMIT 2>/dev/null)"; echo "SYCL backend: $BE (ONEAPI_DEVICE_SELECTOR=$ONEAPI_DEVICE_SELECTOR SYCL_UR_USE_LEVEL_ZERO_V2=$SYCL_UR_USE_LEVEL_ZERO_V2)"
for t in $THR; do
  echo "=== OMP_NUM_THREADS=MKL_NUM_THREADS=$t  cmd: $D/$BIN $NS $KS $SET $EX"; date
  OMP_NUM_THREADS=$t MKL_NUM_THREADS=$t srun -n 1 --cpus-per-task=224 --cpu-bind=none $D/$BIN $NS $KS $SET $EX
  echo "rc=$?"; date
done
