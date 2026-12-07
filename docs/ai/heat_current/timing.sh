#!/bin/bash
# usage: timing.sh L BETA DTAU U NPHI NSWEEP MZ   -> wall time of 4 runs (Ltau x Heat_current)
ALF=/Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/heat-current
L=$1; beta=$2; dtau=$3; U=$4; nphi=$5; ns=$6; mz=$7
for ltau in 0 1; do for heat in .F. .T.; do
  d=t_L${L}_mz${mz}_ltau${ltau}_heat${heat}; mkdir -p $d
  sed -e "s/^L1 .*/L1 = $L/" -e "s/^L2 .*/L2 = $L/" -e "s/^Beta .*/Beta = $beta/" -e "s/^Dtau .*/Dtau = $dtau/" \
      -e "s/^ham_U  .*/ham_U = $U/" -e "s/^NSweep .*/NSweep = $ns/" -e "s/^NBin .*/NBin = 2/" -e "s/^N_Phi .*/N_Phi = $nphi/" \
      -e "s/^Checkerboard .*/Checkerboard = .F./" -e "s/^Symm .*/Symm = .F./" -e "s/^Ltau .*/Ltau = $ltau/" -e "s/^Nwrap .*/Nwrap = ${NWRAP:-10}/" \
      -e "s/^Mz .*/Mz = $mz\nHeat_current = $heat\nHeat_current_diag = .F./" \
      $ALF/Scripts_and_Parameters_files/Start/parameters > $d/parameters
  cp $ALF/Scripts_and_Parameters_files/Start/seeds $d/
  cd $d; for f in *_scal *_eq *_tau *_info RUNNING info confout_0; do [ -e $f ] && /bin/rm -f $f; done
  s=$(python3 -c 'import time; print(time.time())')
  OMP_NUM_THREADS=1 $ALF/Prog/ALF.out > out.log 2>&1
  e=$(python3 -c 'import time; print(time.time())')
  cd ..
  echo "L=$L Mz=$mz Ltau=$ltau Heat=$heat  $(python3 -c "print(f'{$e-$s:.2f} s')")"
done; done
