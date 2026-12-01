#!/bin/bash
# One layout on one node of the test partition (<= 10 min). Environment (sbatch --export=ALL,...): EXE, TILES, PPT, NW, L, NSW, NBA, NBB [XTRA]
# Runs wbench.py twice (NBin = NBA, then NBB) so that start-up cancels in the difference.
#SBATCH -J walker
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:10:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
module load intel/2025.3.0 intel-mpi/2021.15.0
module unload intel-mkl
module load intel-mkl/2025.3.0 hdf5/1.14.5-intel25
export OMP_TARGET_OFFLOAD=MANDATORY ZE_FLAT_DEVICE_HIERARCHY=FLAT LIBOMPTARGET_LEVEL_ZERO_STAGING_BUFFER_SIZE=1048576
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-3}
export ZEX_NUMBER_OF_CCS=0:$PPT,1:$PPT,2:$PPT,3:$PPT,4:$PPT,5:$PPT,6:$PPT,7:$PPT
S=$HOME/walker/scripts; R=$SCRATCH/walker/run_$SLURM_JOB_ID; mkdir -p $R
ST=$HOME/walker/base/Scripts_and_Parameters_files/Start
python3 $S/wbench.py $EXE $R $ST $L $TILES $PPT $NW $NSW $NBB $XTRA
echo "== bin wall times (all processes)"; grep -H "Bin wall time" $R/t*_p*/stdout
grep -h "Precision\|Acceptance  " -A1 $R/t0_p0/info | head
if [ -n "$PERF" ]; then perf report -i $R/t0_p0/perf.data --no-children --stdio 2>/dev/null | grep -v "^#" | grep "%" | head -50; fi
