#!/bin/bash
# rf-intel: Langevin, field type 3, global tau moves, Propose_S0, projector on the Max 1550 (GPU=intel), one runner per tile.
# Build first (login node): cd ~/p2_intel/rf/tip && ALF_INTEL_AOT=pvc; source ./configure.sh SUPERMUCNG2 noMPI GPU=intel NO-INTERACTIVE && make -j16 all
# 1 node, <= 1 h = at most 4 GPU-hours (test partition).  usage: sbatch job_rf_intel.sbatch
#SBATCH -J p2i_rf
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:59:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
T=$HOME/p2_intel/rf/tip; R=$T/docs/ai/phase2/p25_runs; Q=$T/docs/ai/phase2/p26_runs
S=$T/Scripts_and_Parameters_files/Start; X=$T/Prog/ALF.out
. $HOME/p2_intel/scripts/env_smuc2.sh
O=$HOME/p2_intel/rf/job_$SLURM_JOB_ID; mkdir -p $O
P="python3 $R/p25_run.py --start $S --build serial --exe $X"
tile() { t=$1; shift; ( export ZE_AFFINITY_MASK=$t; "$@" ) > $O/tile$t.log 2>&1 & }
export P25_CONFOUT_NUMERIC=1
tile 0 bash -c "$P --work $O/t0 $Q/cases_type3.py"
# lrc-lang-* stay out: KNOWN_ISSUES I1 (ifx LRC abort, also on GPU=none)
tile 1 bash -c "$P --work $O/t1 --only lang-ladder,lang-ladder-tau,lang-mz-4x4,lang-su2-4x4,lang-mz-4x4-tau,lang-maxforce $Q/cases_langevin.py"
tile 2 bash -c "$P --work $O/t2 --only lang-mz-12x12,lang-su2-12x12 $Q/cases_langevin.py"
tile 3 bash -c "$P --work $O/t3 $Q/cases_rf_intel.py"
tile 4 bash -c "$P --work $O/t4 --only mv-langevin,mv-continuous-seq,mv-global-tau,mv-propose-S0,proj-hubbard,mod-plain-vanilla-proj $R/cases_main.py"
wait
cat $(find $O -name results.tsv) > $O/results_rf_intel.tsv; wc -l $O/results_rf_intel.tsv
