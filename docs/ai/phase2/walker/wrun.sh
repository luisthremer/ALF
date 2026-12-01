#!/bin/bash
# One layout, body of a 1-node job for $SCRATCH/qcf_bundle/job_bundle.sbatch. usage: wrun.sh EXE TILES PPT NW L NSW NBIN [key=value ...]
# (environment PERF=1 PERF_DELAY_MS=ms adds a perf profile of process t0_p0)
EXE=$1; TILES=$2; PPT=$3; NW=$4; L=$5; NSW=$6; NBIN=$7; shift 7
module load intel/2025.3.0 intel-mpi/2021.15.0
module unload intel-mkl
module load intel-mkl/2025.3.0 hdf5/1.14.5-intel25
export OMP_TARGET_OFFLOAD=MANDATORY ZE_FLAT_DEVICE_HIERARCHY=FLAT LIBOMPTARGET_LEVEL_ZERO_STAGING_BUFFER_SIZE=1048576
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-3}
export ZEX_NUMBER_OF_CCS=0:$PPT,1:$PPT,2:$PPT,3:$PPT,4:$PPT,5:$PPT,6:$PPT,7:$PPT
R=$SCRATCH/walker/run_$(date +%m%d_%H%M%S)_t${TILES}p${PPT}w${NW}L${L}_$$; mkdir -p $R
python3 $HOME/walker/scripts/wbench.py $EXE $R $HOME/walker/base/Scripts_and_Parameters_files/Start $L $TILES $PPT $NW $NSW $NBIN "$@"
echo "RUNDIR $R"
grep -H "Bin wall time" $R/t*_p*/stdout | sed 's#.*/\(t[0-9]*_p[0-9]*\)/stdout:#\1#'
grep -h "Precision Green" -A1 $R/t0_p0/info | head -3
if [ -n "$PERF" ]; then perf report -i $R/t0_p0/perf.data --no-children --stdio --sort dso,sym -g none 2>/dev/null | grep -v "^#" | grep "%" | head -40; fi
