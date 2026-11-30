#!/bin/bash -l
# rf-intel2 on Helma H100 (GPU=nvidia): same cases as intel/job_rf_intel2.sbatch.  Builds first: ~/rf2f/build_final.sh (login node).
#SBATCH -p preempt
#SBATCH -A b133ae
#SBATCH --gres=gpu:h100:1
#SBATCH -c 16
#SBATCH -t 00:15:00
#SBATCH -J rf2nvn
#SBATCH -o /home/hpc/b133ae/b133ae29/rf2f/jobn_%j.out
module load gpu-env/2025 nvhpc/25.7 openmpi/5.0.8-nvhpc25.7-cuda cmake/3.30.5 >/dev/null 2>&1
export OMP_TARGET_OFFLOAD=MANDATORY OMP_NUM_THREADS=1 P25_CONFOUT_NUMERIC=1
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
F=~/rf2f; T=$F/tip; R=$T/docs/ai/phase2/p25_runs; Q=$T/docs/ai/phase2/p26_runs; S=$T/Scripts_and_Parameters_files/Start
O=$F/jobn_$SLURM_JOB_ID; mkdir -p $O
P="python3 $R/p25_run.py --start $S"
$P --build serial --exe $F/serial/Prog/ALF.out --work $O/t0 --only mv-global-neg,mv-global-discrete $Q/cases_rf_intel2.py
cat $O/t0/results.tsv > $O/results_neg_h100.tsv
