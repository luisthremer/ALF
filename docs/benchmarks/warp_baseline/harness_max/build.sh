#!/bin/bash
# Build ALF (IntelLLVM, noMPI, ${ALF_BUILD_GPU-GPU=intel}, AOT for pvc, HDF5) in place, on the SuperMUC-NG Phase 2 LOGIN node.
# usage: build.sh SRC_DIR     (SRC_DIR = a NEW folder with the sources, e.g. git archive <commit> | tar -x -C SRC_DIR)
# env ALF_BUILD_EXTRA=DEBUG adds the DEBUG configure flag (needed for the ALF_GPU_UPROF update/slot timers).
# env ALF_BUILD_HDF5= (empty) builds the plain-text-output variant (never time that one; only for comparisons).
# result: SRC_DIR/Prog/ALF.out, log SRC_DIR/build.log (last line "BUILD rc=0 ALLDONE" when finished).
# Never run on a folder that already holds results; configure.sh/make write into the tree.
# No set -e/-u: configure.sh is sourced.
T=$(cd "$1" && pwd) || { echo "usage: build.sh SRC_DIR"; exit 1; }
export ALF_INTEL_AOT=pvc
cd "$T" || exit 1
{ . ./configure.sh SUPERMUCNG2 noMPI ${ALF_BUILD_GPU-GPU=intel} ${ALF_BUILD_HDF5-HDF5} NO-INTERACTIVE ${ALF_BUILD_EXTRA}
  make -j16 lib program; rc=$?; echo "BUILD rc=$rc"
  git -C "$T" rev-parse HEAD 2>/dev/null; module list 2>&1; } > "$T/build.log" 2>&1
tail -3 "$T/build.log" | head -1
ls -l "$T/Prog/ALF.out" && md5sum "$T/Prog/ALF.out" | cut -c1-12
echo ALLDONE >> "$T/build.log"
