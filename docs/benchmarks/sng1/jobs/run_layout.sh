#!/bin/bash
# one run on one full SNG1 node: run_layout.sh L T NBIN BETA   (T = threads per rank, ranks = 48/T rounded: 48,24,12,8,6)
L=$1; T=$2; NBIN=$3; BETA=$4
A=/hppfs/work/pn73xu/di38zuw/SNG1_BENCH_2026-11-30; J=$A/jobs
source $J/env_sng1.sh
export I_MPI_PIN=1 I_MPI_PIN_DOMAIN=omp I_MPI_PIN_CELL=core I_MPI_PIN_ORDER=compact OMP_PROC_BIND=close OMP_PLACES=cores   # numactl is not installed on the compute nodes
EXE=$A/build_cpu-pp/Prog/ALF.out
NR=$(( 48 / T )); export MODE=cpu T NR OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T
R=cpu_L${L}_b${BETA}_t${T}; RD=$A/runs; SHM=/dev/shm/sng1_${SLURM_JOB_ID}_$R; D=$SHM; mkdir -p $D/Temp_0 $RD; cd $D
python3 $J/make_params.py $J/template_parameters_RUN_L24.txt $L $NR $BETA $NBIN > parameters || exit 3
cp parameters Temp_0/parameters
python3 -c "import random; random.seed(1000+$L); print('\n'.join('%12d' % random.randint(1, 2**30) for _ in range($NR)))" > seeds
echo "job $SLURM_JOB_ID host $(hostname) $R ranks $NR threads $T exe $EXE md5 $(md5sum < $EXE | cut -c1-32) start $(date -Is)"
T0=$(date +%s%N)
timeout ${RUN_TIMEOUT:-1650} mpiexec -bootstrap fork -hosts $(hostname) -n $NR -ppn $NR $EXE > run.log 2>&1 & P=$!
python3 $J/watch.py $D/Temp_0/data.h5 $P > watch.txt & WP=$!
wait $P; RC=$?; T1=$(date +%s%N); wait $WP
echo "side=cpu L=$L beta=$BETA nbin=$NBIN tag=t$T rep=1 ranks=$NR threads=$T w= rc=$RC t0_ns=$T0 t1_ns=$T1 node=$(hostname) job=$SLURM_JOB_ID exe=$EXE" > meta.txt
echo "   rc=$RC wall $(( (T1 - T0) / 1000000 )) ms, bin writes $(wc -l < watch.txt)"
grep -A1 "Precision Green" Temp_0/info | tail -1; grep Acceptance Temp_0/info | tail -1
rm -f Temp_0/confout_* confout_*
cp -r $D $RD/${R}_$SLURM_JOB_ID; rm -rf $D
echo "end $(date -Is)"
