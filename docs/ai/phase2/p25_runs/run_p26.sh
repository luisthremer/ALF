#!/bin/bash
# P2.6 evidence cases on the same tip (after run_all.sh).  usage: run_p26.sh <repo> <variants dir> <work dir>
REPO=$(cd "$1" && pwd); V=$(cd "$2" && pwd); W=$3; R=$REPO/docs/ai/phase2/p25_runs; Q=$REPO/docs/ai/phase2/p26_runs; S=$REPO/Scripts_and_Parameters_files/Start
P="python3 $R/p25_run.py --start $S"
mkdir -p "$W"
for c in cases_p26 cases_calcfl; do $P --work $W/$c --build serial --exe $REPO/Prog/ALF.out $Q/$c.py; done
for c in cases_langevin cases_type3; do P25_CONFOUT_NUMERIC=1 $P --work $W/$c --build serial --exe $REPO/Prog/ALF.out $Q/$c.py; done
$P --build STAB3 --exe $V/stab3/Prog/ALF.out --work $W/stab3_p26 $Q/cases_p26.py
$P --build TEMPERING-np2 --exe $V/tempering/Prog/ALF.out --work $W/tempering_p26 --mpi 2 --groups 2 $Q/tempering/cases_tempering.py
