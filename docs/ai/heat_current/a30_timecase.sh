#!/bin/bash
# usage: timecase.sh TAG L1 L2 NSWEEP HEAT(.T.|.F.) [EXE]   -> one run (NBin = 1, Ltau = 1, Mz = .T., pi-flux, U = 10, beta = 1.6666666667,
# Ltrot = 16, Nwrap = 4) under the GPU lock; prints "TAG L1 L2 NSWEEP HEAT wall_seconds"
. ~/alf-gpu/env/nvhpc26_11.sh
A=~/heatcur-gpu/ALF; exe=${6:-$A/Prog/ALF.out}
d=~/heatcur-gpu/runs/time/$1_$2x$3_n$4_heat$5; mkdir -p "$d"; cd "$d"
sed -e "s/^L1 .*/L1 = $2/" -e "s/^L2 .*/L2 = $3/" -e "s/^Beta .*/Beta = 1.6666666667/" -e "s/^Dtau .*/Dtau = 0.10416666666875/" \
    -e "s/^ham_U  .*/ham_U = 10.0/" -e "s/^NSweep .*/NSweep = $4/" -e "s/^NBin .*/NBin = 1/" -e "s/^N_Phi .*/N_Phi = $(( $2 * $3 / 2 ))/" \
    -e "s/^Checkerboard .*/Checkerboard = .F./" -e "s/^Symm .*/Symm = .F./" -e "s/^Nwrap .*/Nwrap = 4/" -e "s/^Ltau .*/Ltau = 1/" \
    -e "s/^Mz .*/Mz = .T.\nHeat_current = $5\nHeat_current_diag = .F./" \
    $A/Scripts_and_Parameters_files/Start/parameters > parameters
cp $A/Scripts_and_Parameters_files/Start/seeds .
for f in *_scal *_eq *_tau *_info RUNNING info confout_0; do [ -e $f ] && /bin/rm -f $f; done
( flock -w 20 9 || echo "no lock: $1 $2 $3 $4 $5" >&2
  s=$(date +%s.%N); OMP_NUM_THREADS=1 OMP_TARGET_OFFLOAD=MANDATORY $exe > out.log 2>&1; e=$(date +%s.%N)
  echo "$1 $2 $3 $4 $5 $(echo "$e - $s" | bc -l | cut -c1-8)" ) 9>>~/alf-gpu/gpu.lock
