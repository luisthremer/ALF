#!/bin/bash -l
# rf-intel2 on Helma H100 (GPU=nvidia): same cases as intel/job_rf_intel2.sbatch.  Builds first: ~/rf2f/build_final.sh (login node).
#SBATCH -p preempt
#SBATCH -A b133ae
#SBATCH --gres=gpu:h100:2
#SBATCH -c 16
#SBATCH -t 01:00:00
#SBATCH -J rf2nv
#SBATCH -o /home/hpc/b133ae/b133ae29/rf2f/job_%j.out
module load gpu-env/2025 nvhpc/25.7 openmpi/5.0.8-nvhpc25.7-cuda cmake/3.30.5 >/dev/null 2>&1
export OMP_TARGET_OFFLOAD=MANDATORY OMP_NUM_THREADS=1 P25_CONFOUT_NUMERIC=1
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
F=~/rf2f; T=$F/tip; R=$T/docs/ai/phase2/p25_runs; Q=$T/docs/ai/phase2/p26_runs; S=$T/Scripts_and_Parameters_files/Start
O=$F/job_$SLURM_JOB_ID; mkdir -p $O
P="python3 $R/p25_run.py --start $S"
$P --build serial --exe $F/serial/Prog/ALF.out --work $O/t0 $Q/cases_rf_intel2.py
$P --build serial --exe $F/serial/Prog/ALF.out --work $O/t1 --only lrc-lang-4x4,lrc-lang-12x12 $Q/cases_langevin.py
$P --build serial --exe $F/serial/Prog/ALF.out --work $O/t1b --only mod-LRC,mod-kondo,hub-mz-4x4 $R/cases_main.py
$P --build MPI-np2 --exe $F/mpi/Prog/ALF.out --work $O/t2 --mpi 2 --only mv-global,mod-kondo $R/cases_main.py
$P --build TEMPERING-np2 --exe $F/tempering/Prog/ALF.out --work $O/t3 --mpi 2 --groups 2 $Q/tempering/cases_tempering.py
$P --build TEMPERING-np2 --exe $F/tempering/Prog/ALF.out --work $O/t4 --mpi 2 --groups 2 $R/cases_tempering.py
cat $(find $O -name results.tsv) > $O/results_rf_intel2_h100.tsv; wc -l $O/results_rf_intel2_h100.tsv
