#!/bin/bash
# Replay test (seam S2, ticket #16) once on SuperMUC-NG Phase 2: one Max 1550 tile, GPU=intel (OpenMP offload + oneMKL), serial.
# Expects a finished build in $ALF_REPLAY_SRC (git archive of the commit under test; configure.sh SUPERMUCNG2 noMPI GPU=intel DEBUG,
# ALF_INTEL_AOT=pvc, make lib program on the login node). Result: %x.%j.out (PASSED / FAILED and one line per case).
#SBATCH -J alf_replay
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:45:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
module load intel/2025.3.0 intel-mpi/2021.15.0 >/dev/null 2>&1
module unload intel-mkl >/dev/null 2>&1
module load intel-mkl/2025.3.0 >/dev/null 2>&1
export OMP_TARGET_OFFLOAD=MANDATORY ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0 OMP_NUM_THREADS=1
SRC=${ALF_REPLAY_SRC:?set ALF_REPLAY_SRC}
WORK=${ALF_REPLAY_WORK:-$SRC/../replay_$SLURM_JOB_ID}
cd "$SRC" || exit 1
python3 testsuite/GPU.tests/gpu_replay.py --exe "$SRC/Prog/ALF.out" --start Scripts_and_Parameters_files/Start --work "$WORK" --debug-build
