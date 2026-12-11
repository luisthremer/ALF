#!/bin/sh
# usage: run.sh <fortran compiler>; builds nml_reproducer.f90 and reads the three RG1 inputs
set -e
cd "$(dirname "$0")"
printf '&VAR_lattice\nL1 = 4\n/\n&VAR_QMC\nNSweep = 3\nBeta = 1.0\n\n&VAR_Hubbard\nMz = .T.\n/\n' > noslash.par
printf '&VAR_lattice\nL1 = 4.5\n/\n&VAR_QMC\nNSweep = 3\nBeta = 1.0\n/\n&VAR_Hubbard\nMz = .T.\n/\n' > l1real.par
printf '&VAR_lattice\nL1 = 4\n/\n&VAR_QMC\nNSweep = 3\nBeta = 1.0\n/\n&VAR_Hubbard\nMz = 7\n/\n' > mzint.par
"$1" -o nml_exe nml_reproducer.f90
"$1" --version 2>&1 | head -2
for p in noslash l1real mzint; do echo "== $p"; ./nml_exe $p.par || echo "rc=$?"; done
