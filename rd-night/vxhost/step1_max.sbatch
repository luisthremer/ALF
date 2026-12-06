#!/bin/bash
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:10:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -J vxh_step1
#SBATCH -o /dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/vxhost/step1/%x.%j.out
# rd-night C2 step 1: host timing of the vertex-block kernel body (one core), no GPU used
module load slurm_setup
cd /dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/vxhost/step1
echo "job $SLURM_JOB_ID node $(hostname) start $(date -Is)"; lscpu | grep "Model name"
g++ --version | head -1
g++ -O3 -march=native -std=c++17 -I. -o vxh_replay_gcc vxh_replay.cpp 2>&1 | grep -i error
g++ -O2 -std=c++17 -I. -o vxh_replay_gccO2 vxh_replay.cpp 2>&1 | grep -i error
module load intel/2025.3.0 >/dev/null 2>&1; icpx --version | head -1
icpx -O3 -xHost -fp-model=precise -std=c++17 -I. -o vxh_replay_icx vxh_replay.cpp 2>&1 | grep -i error
for c in T1024_m40 K1152_m40 T1024_m48 K1152_m48; do
  for b in gcc icx gccO2; do [ -x vxh_replay_$b ] || continue; echo "== $b $c"; taskset -c 20 ./vxh_replay_$b dump/$c/blocks.bin 10; done
done
echo "end $(date -Is)"
