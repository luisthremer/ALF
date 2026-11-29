#!/bin/bash
# P2.5, Intel HDF5 tile only (rerun: the first job lacked the LRZ hdf5 module; the HDF5 binary links hdf5/1.14.5-intel25).
# Build first on the login node: ALF_INTEL_AOT=pvc VJ=16 p25_runs/run_backend.sh build ~/p2_intel/p25/tip ~/p2_intel/p25/w SUPERMUCNG2 intel
# 1 node, 20 min, tile 7 only (1 tile).  usage: sbatch job_p25_hdf5.sbatch
#SBATCH -J p2i_hdf5
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:20:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
T=$HOME/p2_intel/p25/tip; W=$HOME/p2_intel/p25/w; V=$W/var; R=$T/docs/ai/phase2/p25_runs; Q=$T/docs/ai/phase2/p26_runs
S=$T/Scripts_and_Parameters_files/Start; X=$T/Prog/ALF.out
. $HOME/p2_intel/scripts/env_smuc2.sh
export P25_MPIRUN=mpiexec
O=$W/job_$SLURM_JOB_ID; mkdir -p $O
P="python3 $R/p25_run.py --start $S"
tile() { t=$1; shift; ( export ZE_AFFINITY_MASK=$t; "$@" ) > $O/tile$t.log 2>&1 & }
tile 7 bash -c "if [ -x $V/hdf5/Prog/ALF.out ]; then module load hdf5/1.14.5-intel25; $P --build HDF5 --exe $V/hdf5/Prog/ALF.out --work $O/t7 --only hub-mz-4x4,hub-su2-4x4,sch-delayed-N4,mod-kondo $R/cases_main.py; fi"
wait
cat $(find $O -name results.tsv) > $O/results_max1550.tsv; wc -l $O/results_max1550.tsv
