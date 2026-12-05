#!/bin/bash -l
# Scheduled replay test (seam S2, ticket #16) on a real device: NHR@FAU Helma, one H100, GPU=nvidia (nvhpc 25.7), serial build.
# Builds the checkout in $ALF_REPLAY_SRC (default ~/replay_ci/ALF; updated to $ALF_REPLAY_REF, default origin/cm/dev/readability-integrate)
# and runs testsuite/GPU.tests/gpu_replay.py (all serial cases: host decisions replayed on the device, negative controls included).
# Schedule: the job resubmits itself for the same time next week (--begin=now+7days); start it once by hand:
#   sbatch testsuite/GPU.tests/replay_helma.sbatch          (or as a Slurm cron entry: scrontab, "0 3 * * 1 sbatch <this file>")
# Result: replay_<jobid>.out (the harness prints PASSED / FAILED and one line per case); exit code 1 on FAILED.
# Not yet run (written 2026-12-05, unverified): modules, account and configure line follow docs/ai/phase2/nvidia/ctest.sbatch and hbuild.sh.
#SBATCH -p preempt
#SBATCH -A b133ae
#SBATCH --gres=gpu:h100:1
#SBATCH -t 01:00:00
#SBATCH -J alf_replay
#SBATCH -o ./replay_%j.out
SRC=${ALF_REPLAY_SRC:-$HOME/replay_ci/ALF}
REF=${ALF_REPLAY_REF:-origin/cm/dev/readability-integrate}
WORK=${ALF_REPLAY_WORK:-$HOME/replay_ci/work_$SLURM_JOB_ID}
[ "${ALF_REPLAY_ONCE:-0}" = 1 ] || sbatch --begin=now+7days "$0"
module load gpu-env/2025 nvhpc/25.7 openmpi/5.0.8-nvhpc25.7-cuda cmake/3.30.5 >/dev/null 2>&1
export OMP_TARGET_OFFLOAD=MANDATORY OMP_NUM_THREADS=1
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
cd "$SRC" || exit 1
git fetch -q origin && git checkout -q --detach "$REF" || exit 1
git log --oneline -1
. ./configure.sh HELMAGPU noMPI GPU=nvidia DEBUG NO-INTERACTIVE > build.log 2>&1
make -j8 lib program >> build.log 2>&1 || { tail -20 build.log; exit 1; }
python3 testsuite/GPU.tests/gpu_replay.py --exe "$SRC/Prog/ALF.out" --start Scripts_and_Parameters_files/Start --work "$WORK" --debug-build
