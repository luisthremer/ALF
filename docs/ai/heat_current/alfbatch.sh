#!/bin/bash
# usage: [MZ=.T.] [SYMM=.T.] [CHECKER=.T.] [HEAT=.F.] [LTAU=0] [NWRAP=n] alfbatch.sh NAME NRUN L1 L2 BETA DTAU U NSWEEP NBIN NPHI DIAG
# Starts NRUN independent single-core ALF runs (different seeds) in $RUNS/NAME/r<k>.
# NPHI = L1*L2/2 gives the pi-flux lattice; DIAG = .T./.F. is Heat_current_diag.
ALF=${ALF:-$HOME/heatcur/ALF}; RUNS=${RUNS:-$HOME/heatcur/runs}
name=$1; nrun=$2
for k in $(seq 1 $nrun); do
  d=$RUNS/$name/r$k; mkdir -p $d
  sed -e "s/^L1 .*/L1 = $3/" -e "s/^L2 .*/L2 = $4/" -e "s/^Beta .*/Beta = $5/" -e "s/^Dtau .*/Dtau = $6/" \
      -e "s/^ham_U  .*/ham_U = $7/" -e "s/^NSweep .*/NSweep = $8/" -e "s/^NBin .*/NBin = $9/" -e "s/^N_Phi .*/N_Phi = ${10}/" \
      -e "s/^Checkerboard .*/Checkerboard = ${CHECKER:-.F.}/" -e "s/^Symm .*/Symm = ${SYMM:-.F.}/" -e "s/^Nwrap .*/Nwrap = ${NWRAP:-10}/" \
      -e "s/^Ltau .*/Ltau = ${LTAU:-1}/" \
      -e "s/^Mz .*/Mz = ${MZ:-.F.}\nHeat_current = ${HEAT:-.T.}\nHeat_current_diag = ${11}/" \
      $ALF/Scripts_and_Parameters_files/Start/parameters > $d/parameters
  python3 -c "
import random, zlib
random.seed(zlib.crc32(b'$name') + 7919*$k)
print('\n'.join(str(random.randrange(1, 900000)) for _ in range(20)))" > $d/seeds
  (cd $d && OMP_NUM_THREADS=1 nohup $ALF/Prog/ALF.out > out.log 2>&1 < /dev/null &)
done
