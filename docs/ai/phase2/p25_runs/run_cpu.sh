#!/bin/bash
# CPU column: the same cases on GPU=none builds of the same tip (one run per case, p25_run.py --cpu).
# usage: run_cpu.sh <repo (tip checkout)> <dir for the CPU build trees> <work dir>   (melmac: builds -j16)
REPO=$(cd "$1" && pwd); mkdir -p "$2"; C=$(cd "$2" && pwd); W=$3; R=$REPO/docs/ai/phase2/p25_runs; Q=$REPO/docs/ai/phase2/p26_runs; S=$REPO/Scripts_and_Parameters_files/Start
VGPU=none bash $R/build_variants.sh "$REPO" "$C"        # log stab1-3 mpi tempering pp qrref hdf5, all GPU=none
( cd "$REPO" && git worktree add --detach "$C/serial" HEAD >/dev/null 2>&1; cd "$C/serial" && source ./configure.sh GNU noMPI GPU=none > "$C/serial.cfg.log" 2>&1 && make -j16 > "$C/serial.make.log" 2>&1 )
P="python3 $R/p25_run.py --cpu --start $S"
rm -rf "$W"; mkdir -p "$W"
$P --build serial --exe $C/serial/Prog/ALF.out --work $W $R/cases_main.py
$P --build LOG --exe $C/log/Prog/ALF.out --work $W/log $R/cases_main.py
for s in stab1 stab2 stab3; do $P --build $s --exe $C/$s/Prog/ALF.out --work $W/$s $R/cases_stab.py; done
$P --build MPI-np2 --exe $C/mpi/Prog/ALF.out --work $W/mpi --mpi 2 --only hub-mz-4x4,mv-global,mod-kondo $R/cases_main.py
$P --build PP-np2 --exe $C/pp/Prog/ALF.out --work $W/pp --mpi 2 --groups 2 $R/cases_group.py
$P --build TEMPERING-np2 --exe $C/tempering/Prog/ALF.out --work $W/tempering --mpi 2 --groups 2 $R/cases_tempering.py
for c in cases_p26 cases_calcfl cases_langevin cases_type3; do $P --build serial --exe $C/serial/Prog/ALF.out --work $W/$c $Q/$c.py; done
echo ALLDONE >> $W/results_done.txt
