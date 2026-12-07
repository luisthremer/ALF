#!/bin/bash
# CPU timing of the heat current (branch heat-current, gfortran, one thread): pi-flux, U = 10, beta = 1.6666666667, Ltrot = 16,
# Mz = .T., Nwrap = 4, Ltau = 1, NBin = 1. Per lattice 4 runs at once (Heat on/off, 2 repeats). Prints: L1 L2 NSWEEP HEAT rep CPU_time
A=~/heatcur/ALF
one() { d=~/heatcur/runs/time/$1x$2_n$3_heat$4_r$5; mkdir -p "$d"; cd "$d"
  sed -e "s/^L1 .*/L1 = $1/" -e "s/^L2 .*/L2 = $2/" -e "s/^Beta .*/Beta = 1.6666666667/" -e "s/^Dtau .*/Dtau = 0.10416666666875/" \
    -e "s/^ham_U  .*/ham_U = 10.0/" -e "s/^NSweep .*/NSweep = $3/" -e "s/^NBin .*/NBin = 1/" -e "s/^N_Phi .*/N_Phi = $(( $1 * $2 / 2 ))/" \
    -e "s/^Checkerboard .*/Checkerboard = .F./" -e "s/^Symm .*/Symm = .F./" -e "s/^Nwrap .*/Nwrap = 4/" -e "s/^Ltau .*/Ltau = 1/" \
    -e "s/^Mz .*/Mz = .T.\nHeat_current = $4\nHeat_current_diag = .F./" $A/Scripts_and_Parameters_files/Start/parameters > parameters
  cp $A/Scripts_and_Parameters_files/Start/seeds .
  for f in *_scal *_eq *_tau *_info RUNNING info confout_0; do [ -e $f ] && /bin/rm -f $f; done
  OMP_NUM_THREADS=1 $A/Prog/ALF.out > out.log 2>&1
  echo "$1 $2 $3 $4 $5 $(grep "CPU Time" info | awk "{print \$4}")"; }
for c in "8 8 100" "16 8 30" "16 16 10" "32 16 4"; do set -- $c
  one $1 $2 $3 .T. 1 & one $1 $2 $3 .F. 1 & one $1 $2 $3 .T. 2 & one $1 $2 $3 .F. 2 & wait
done
echo SERIES_DONE
