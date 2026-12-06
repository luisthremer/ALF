#!/bin/bash
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:08:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -J vxc_replay
#SBATCH -o /dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/chain/replay/%x.%j.out
# rd-night track V: host replay of the vertex-block chain (block_body vs hostfast), one pinned core, no GPU used.
# Binaries are built on the login node (icpx: flags of the ALF Makefile for alf_vxb_hostexec.o; gcc 15 for comparison).
module load slurm_setup
cd /dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/chain/replay
D=/dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/vxhost/step1/dump
echo "job $SLURM_JOB_ID node $(hostname) start $(date -Is)"; lscpu | grep -E "Model name|L1d|L2|L3"
for c in T1024_m40 K1152_m40 T1024_m48 K1152_m48; do
  for b in icx gcc icx_prof gcc_prof; do echo "== $b $c"; taskset -c 20 ./vxc_$b $D/$c/blocks.bin 10; done
done
echo "end $(date -Is)"
