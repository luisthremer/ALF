#!/bin/bash
. ~/alf-gpu/env/nvhpc26_11.sh
cd ~/alf-gpu/src/ALF-p217
export ALF_GPU_CC=cc80
{ . ./configure.sh PGI MPI HDF5 GPU=nvidia NO-INTERACTIVE
  /usr/bin/time -f "make wall %e s" make -j12 all && cp Prog/ALF.out ~/alf-gpu/bin/ALF-p217.out && echo BUILD_OK
} > ~/alf-gpu/p217/build_p217.log 2>&1
echo "rc=$?" >> ~/alf-gpu/p217/build_p217.log
