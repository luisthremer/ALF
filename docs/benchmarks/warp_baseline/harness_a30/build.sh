#!/bin/bash
# build.sh <src_dir> [DEBUG]   -- builds in place: nvhpc 26.11, PGI MPI HDF5 GPU=nvidia, cc80 (A30). Binary: <src_dir>/Prog/ALF.out
# Log: <src_dir>/build.log . Use a NEW folder ~/rd-night-2026-12-06/<name>/ (git archive <commit> | tar -x -C there).
# 2nd arg DEBUG: adds the configure DEBUG flag (needed for ALF_GPU_UPROF / debug namelist timers).
SRC=$(cd "$1" && pwd) || exit 1
[ -f "$SRC/configure.sh" ] || { echo "no configure.sh in $SRC"; exit 1; }
. ~/alf-gpu/env/nvhpc26_11.sh
export ALF_GPU_CC=cc80
cd "$SRC" || exit 1
{
  date; echo "configure: . ./configure.sh PGI MPI HDF5 GPU=nvidia ${2:-} NO-INTERACTIVE   (ALF_GPU_CC=cc80)"
  . ./configure.sh PGI MPI HDF5 GPU=nvidia $2 NO-INTERACTIVE
  echo "ALF_FLAGS_PROG=$ALF_FLAGS_PROG"
  /usr/bin/time -f "make wall %e s" make -j12 all; rc=$?
  echo "BUILD rc=$rc"; date
} > "$SRC/build.log" 2>&1
tail -3 "$SRC/build.log"
ls -l "$SRC/Prog/ALF.out"
