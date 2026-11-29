#!/bin/bash
# P2.5 evidence on the Max 1550 (GPU=intel): the run_all.sh + run_p26.sh case list of p25_runs/, spread over the 8 tiles (one runner per tile).
# Build first on the login node: ALF_INTEL_AOT=pvc VJ=16 p25_runs/run_backend.sh build ~/p2_intel/p25/tip ~/p2_intel/p25/w SUPERMUCNG2 intel
# 1 node, 1 h = at most 4 GPU-hours (test partition).  usage: sbatch job_p25.sbatch
#SBATCH -J p2i_p25
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:59:00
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
tile 0 bash -c "$P --build serial --exe $X --work $O/t0 $R/cases_main.py"
tile 1 bash -c "$P --build serial --exe $X --work $O/t1r --restart $R/cases_restart.py; for c in cases_p26 cases_calcfl; do $P --build serial --exe $X --work $O/t1_\$c $Q/\$c.py; done"
tile 2 bash -c "$P --build LOG --exe $V/log/Prog/ALF.out --work $O/t2 $R/cases_main.py"
tile 3 bash -c "for s in stab1 stab2 stab3; do $P --build \$s --exe $V/\$s/Prog/ALF.out --work $O/t3_\$s $R/cases_stab.py; done; $P --build STAB3 --exe $V/stab3/Prog/ALF.out --work $O/t3_p26 $Q/cases_p26.py"
tile 4 bash -c "for c in cases_langevin cases_type3; do P25_CONFOUT_NUMERIC=1 $P --build serial --exe $X --work $O/t4_\$c $Q/\$c.py; done; $P --build QRREF --exe $V/qrref/Prog/ALF.out --work $O/t4_qrref --only hub-mz-4x4,hub-su2-4x4,sch-delayed-N4 $R/cases_main.py"
tile 5 bash -c "$P --build MPI-np2 --exe $V/mpi/Prog/ALF.out --work $O/t5_mpi --mpi 2 --only hub-mz-4x4,hub-su2-4x4,sch-delayed-N4,sch-submatrix-N4,mv-global,mod-kondo $R/cases_main.py; $P --build PP-np2 --exe $V/pp/Prog/ALF.out --work $O/t5_pp --mpi 2 --groups 2 $R/cases_group.py"
tile 6 bash -c "$P --build TEMPERING-np2 --exe $V/tempering/Prog/ALF.out --work $O/t6a --mpi 2 --groups 2 $R/cases_tempering.py; $P --build TEMPERING-np2 --exe $V/tempering/Prog/ALF.out --work $O/t6b --mpi 2 --groups 2 $Q/tempering/cases_tempering.py"
tile 7 bash -c "if [ -x $V/hdf5/Prog/ALF.out ]; then export PATH=\$(ls -d $V/hdf5/HDF5/*/bin | head -1):\$PATH; $P --build HDF5 --exe $V/hdf5/Prog/ALF.out --work $O/t7 --only hub-mz-4x4,hub-su2-4x4,sch-delayed-N4,mod-kondo $R/cases_main.py; fi"
wait
cat $(find $O -name results.tsv) > $O/results_max1550.tsv; wc -l $O/results_max1550.tsv
