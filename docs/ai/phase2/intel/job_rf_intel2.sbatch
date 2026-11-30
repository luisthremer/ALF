#!/bin/bash
# rf-intel2 on the Max 1550 (GPU=intel): cases of Global_moves, MPI + Global_moves, HMC, MALA, LRC, discrete global moves, tempering.
# Builds first (login node): ~/p2_intel/rf2f/build_final.sh (serial, mpi, tempering; ALF_INTEL_AOT=pvc).  1 node, <= 1 h = at most 4 GPU-hours.
#SBATCH -J p2i_rf2
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:59:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
F=$HOME/p2_intel/rf2f; T=$F/tip; R=$T/docs/ai/phase2/p25_runs; Q=$T/docs/ai/phase2/p26_runs; S=$T/Scripts_and_Parameters_files/Start
. $HOME/p2_intel/scripts/env_smuc2.sh
export P25_MPIRUN=mpiexec
O=$F/job_$SLURM_JOB_ID; mkdir -p $O
P="python3 $R/p25_run.py --start $S"
tile() { t=$1; shift; ( export ZE_AFFINITY_MASK=$t; "$@" ) > $O/tile$t.log 2>&1 & }
export P25_CONFOUT_NUMERIC=1
tile 0 bash -c "$P --build serial --exe $F/serial/Prog/ALF.out --work $O/t0 $Q/cases_rf_intel2.py"
tile 1 bash -c "$P --build serial --exe $F/serial/Prog/ALF.out --work $O/t1 --only lrc-lang-4x4,lrc-lang-12x12 $Q/cases_langevin.py; $P --build serial --exe $F/serial/Prog/ALF.out --work $O/t1b --only mod-LRC,mod-kondo,hub-mz-4x4 $R/cases_main.py"
tile 2 bash -c "$P --build MPI-np2 --exe $F/mpi/Prog/ALF.out --work $O/t2 --mpi 2 --only mv-global,mod-kondo $R/cases_main.py"
tile 3 bash -c "$P --build TEMPERING-np2 --exe $F/tempering/Prog/ALF.out --work $O/t3 --mpi 2 --groups 2 $Q/tempering/cases_tempering.py"
tile 4 bash -c "$P --build TEMPERING-np2 --exe $F/tempering/Prog/ALF.out --work $O/t4 --mpi 2 --groups 2 $R/cases_tempering.py"
wait
cat $(find $O -name results.tsv) > $O/results_rf_intel2_max1550.tsv; wc -l $O/results_rf_intel2_max1550.tsv
