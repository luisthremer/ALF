#!/bin/bash
# R4 reproducer (GPU=amd, LOG build, SU(2) Hubbard 4x4, Ltau = 1): SpinZ_tau contains NaN on the device path, exit code 0.
# usage on the amd machine (tip 1d4951bd or later): . ~/amd/env.sh; repro_amd_log_su2.sh <repo>
REPO=$(cd "$1" && pwd); W=${2:-./r4work}; mkdir -p $W/build && cp -a $REPO/. $W/build/ && cd $W/build
source ./configure.sh AMDGPU noMPI LOG GPU=amd NO-INTERACTIVE > ../cfg.log 2>&1 && make -j16 > ../make.log 2>&1 || exit 1
mkdir -p ../run && cd ../run && cp $REPO/Scripts_and_Parameters_files/Start/{parameters,seeds} .
sed -i -E 's/^Mz *=.*/Mz = .F./; s/^NSweep *=.*/NSweep = 4/; s/^NBin *=.*/NBin = 2/; s/^Ltau *=.*/Ltau = 1/; s/^N_SUN *=.*/N_SUN = 2/' parameters
export GCN_NUM_THREADS=4 OMP_TARGET_OFFLOAD=MANDATORY OMP_NUM_THREADS=1
../build/Prog/ALF.out > stdout 2>&1; echo "exit $?  NaN lines in SpinZ_tau: $(grep -c NaN SpinZ_tau)   (expected 0)"
ALF_GPU_DISABLE=1 ../build/Prog/ALF.out > /dev/null 2>&1; echo "CPU path, same binary: NaN lines $(grep -c NaN SpinZ_tau)"
