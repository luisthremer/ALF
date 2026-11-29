#!/bin/bash
# One script per GPU machine: build the main binary and all variants, then run run_all.sh + run_p26.sh.
# usage: run_backend.sh build|run <repo (unpacked tip, not a git checkout needed)> <work dir> <MACHINE> <GPU target>
#   Helma H100: build on the login node:  run_backend.sh build ~/p25/tip ~/p25/w HELMAGPU nvidia
#               run in a job (modules gpu-env/2025 nvhpc/25.7 openmpi/5.0.8-nvhpc25.7-cuda): run_backend.sh run ...
#   amd MI210:  . ~/amd/env.sh first; run_backend.sh build|run ~/p2_amd/p25/tip ~/p2_amd/p25/w AMDGPU amd
#   SuperMUC Max 1550 (owner login only): not run, see docs/ai/phase2/GPU_FEATURES.md
# HDF5 variant: built only with MACHINE GNU (skipped here).
MODE=$1; REPO=$(cd "$2" && pwd); mkdir -p "$3"; W=$(cd "$3" && pwd); export VMACH=$4 VGPU=$5 VCOPY=1 VJ=${VJ:-8}
R=$REPO/docs/ai/phase2/p25_runs; V=$W/var
export OMP_TARGET_OFFLOAD=MANDATORY OMP_NUM_THREADS=1
mkdir -p "$W"
if [ "$MODE" = build ]; then
  # variants first: they copy REPO, which must still be unbuilt (a built tree would not be rebuilt with the other flags)
  bash $R/build_variants.sh "$REPO" "$V"
  ( cd "$REPO" && source ./configure.sh $VMACH noMPI GPU=$VGPU NO-INTERACTIVE > "$W/main.cfg.log" 2>&1 && make -j$VJ > "$W/main.make.log" 2>&1 && echo "main: built" || echo "main: BUILD FAILED" )
else
  bash $R/run_all.sh "$REPO" "$V" "$W/all" > "$W/run_all.log" 2>&1
  bash $R/run_p26.sh "$REPO" "$V" "$W/p26" > "$W/run_p26.log" 2>&1
  echo ALLDONE >> "$W/run_p26.log"
fi
