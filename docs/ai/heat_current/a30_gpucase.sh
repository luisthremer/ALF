#!/bin/bash
# usage: gpucase.sh NAME L BETA DTAU U NPHI MZ DIAG NSWEEP [SYMM CHECKER]
# Same parameters and seeds twice with the GPU=nvidia binary: device path (dev) and ALF_GPU_DISABLE=1 (host path, ref).
. ~/alf-gpu/env/nvhpc26_11.sh
A=~/heatcur-gpu/ALF; name=$1
for v in dev ref; do
  d=~/heatcur-gpu/runs/$name/$v; mkdir -p "$d"
  sed -e "s/^L1 .*/L1 = $2/" -e "s/^L2 .*/L2 = $2/" -e "s/^Beta .*/Beta = $3/" -e "s/^Dtau .*/Dtau = $4/" \
      -e "s/^ham_U  .*/ham_U = $5/" -e "s/^NSweep .*/NSweep = $9/" -e "s/^NBin .*/NBin = 2/" -e "s/^N_Phi .*/N_Phi = $6/" \
      -e "s/^Checkerboard .*/Checkerboard = ${11:-.F.}/" -e "s/^Symm .*/Symm = ${10:-.F.}/" -e "s/^Nwrap .*/Nwrap = 4/" \
      -e "s/^Mz .*/Mz = $7\nHeat_current = ${HEAT:-.T.}\nHeat_current_diag = $8/" \
      $A/Scripts_and_Parameters_files/Start/parameters > "$d/parameters"
  cp $A/Scripts_and_Parameters_files/Start/seeds "$d/"
  cd "$d"; for f in *_scal *_eq *_tau *_info RUNNING info confout_0; do [ -e $f ] && /bin/rm -f $f; done
  if [ $v = dev ]; then OMP_NUM_THREADS=1 OMP_TARGET_OFFLOAD=MANDATORY /usr/bin/time -f "$name $v wall %e s" $A/Prog/ALF.out > out.log 2>&1
  else OMP_NUM_THREADS=1 /usr/bin/time -f "$name $v wall %e s" ~/heatcur-gpu/ALF-cpu/Prog/ALF.out > out.log 2>&1; fi
  tail -1 out.log
done
