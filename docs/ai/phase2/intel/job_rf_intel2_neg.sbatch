#!/bin/bash
# rf-intel2: negative control of Global_moves (accepted discrete global moves, stale device fields) on the Max 1550.  1 tile, short.
#SBATCH -J p2i_rf2n
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:15:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
F=$HOME/p2_intel/rf2f; T=$F/tip; R=$T/docs/ai/phase2/p25_runs; Q=$T/docs/ai/phase2/p26_runs; S=$T/Scripts_and_Parameters_files/Start
. $HOME/p2_intel/scripts/env_smuc2.sh
O=$F/jobn_$SLURM_JOB_ID; mkdir -p $O
export ZE_AFFINITY_MASK=0 P25_CONFOUT_NUMERIC=1
python3 $R/p25_run.py --start $S --build serial --exe $F/serial/Prog/ALF.out --work $O/t0 --only mv-global-neg,mv-global-discrete $Q/cases_rf_intel2.py
cat $O/t0/results.tsv > $O/results_neg_max1550.tsv
