#!/bin/bash
# P2.16: the multi-process runs on one tile (4 processes x Wp walkers), with per-run timeouts. usage: sbatch job_pvc_mp.sh
#SBATCH --job-name=p216mp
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
export OMP_NUM_THREADS=1 ZE_FLAT_DEVICE_HIERARCHY=FLAT RUN_TIMEOUT=150
echo "job $SLURM_JOB_ID host $(hostname) start $(date -Is)"
ccs() { export ZEX_NUMBER_OF_CCS=$(for t in 0 1 2 3 4 5 6 7; do printf '%s:%s,' $t $1; done | sed 's/,$//'); }
mp() {   # TILE L P Wp batched NP
  local T=$1; shift
  s=$(( T / 4 )); c0=$(( s * 56 + (T % 4) * 14 )); c1=$(( c0 + 13 ))
  ZE_AFFINITY_MASK=$T ./run_mp.sh "numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s ./tvb_sycl" $1 $2 $3 $4 1 $5 30
}
echo "== probe: 2 processes, L=16, ccs=4"; ccs 4; mp 0 16 2 1 0 4
echo "== probe: 2 processes, L=16, ccs=1"; ccs 1; mp 0 16 2 1 0 4
for L in ${LS:-16 24 32 40}; do
  case $L in 16) NP=16;; 24) NP=8;; 32) NP=4;; *) NP=2;; esac
  echo "== L=$L"
  ccs 4
  echo "ccs=4:"; mp 0 $L 4 1 0 $NP; mp 0 $L 4 2 0 $NP; mp 0 $L 4 2 1 $NP; mp 0 $L 4 4 1 $NP
  ZE_AFFINITY_MASK=0 ./tvb_sycl -L $L -W 4 -batched 1 -npass $NP -warm 1 | grep RESULT | sed 's/^/ccs4-1proc /'
  ccs 1
  echo "ccs=1:"; mp 0 $L 4 1 0 $NP
done
echo "end $(date -Is)"
