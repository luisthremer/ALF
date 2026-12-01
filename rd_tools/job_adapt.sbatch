#!/bin/bash
# Adaptive Nwrap R&D (branch production-QCF-pinning-adaptnwrap). jakob_params (h0=1, N_FL=2, Beta=L, N_Phi=L^2/2, Mz=F,
# submatrix N_delay 64, Ltau 0), 4 chains per tile with ZEX_NUMBER_OF_CCS=4, 4 settings per node on 2 tiles each.
# Usage: sbatch job_adapt.sbatch <set: chk | u525 | u8 | u40 | u525r | u8r | u40r>  (r: thresholds 1e-10/1e-9)
#   chk : L = 8 and 16, base (unchanged code) / off / fix (Nwrap_min = Nwrap_max = 10) / ad (adaptive): bitwise and config checks
#   u525, u8 : L = 28 speed and Nwrap trace; nw10, nw20 fixed, adaptive from 20 and from 10; CPU_MAX stops the runs in time
#SBATCH -J qcf_adapt
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:12:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o %x.%j.out
module load slurm_setup
SET=$1
Q=$SCRATCH/qcf_rd_adapt; S=$Q/scripts; NEW=$Q/new/Prog/ALF.out; BASEX=$Q/base/Prog/ALF.out; ST=$Q/new/Scripts_and_Parameters_files/Start
R=$Q/${SET}_$SLURM_JOB_ID; mkdir -p $R
. $S/env_smuc2.sh
module load hdf5/1.14.5-intel25 >/dev/null 2>&1
export ZEX_NUMBER_OF_CCS=0:4,1:4,2:4,3:4,4:4,5:4,6:4,7:4
jak() { echo "L1=$1 L2=$1 Beta=$1.d0 Dtau=0.1d0 N_Phi=$(( $1 * $1 / 2 )) N_SUN=2 N_FL=2 Mz=.F. Checkerboard=.T. Symm=.T. ham_T=1.d0 ham_chem=0.d0 ham_U=$2 ham_h0=1.d0 ham_T2=1.d0 ham_U2=4.d0 ham_Tperp=1.d0 Projector=.F. Ltau=0 Sequential_scheme=\"submatrix\" N_delay=64"; }
AD="Nwrap_adapt=.T. Nwrap_min=10 Nwrap_k_up=1"
# label | tiles | exe | qmc params   (4 chains per tile = 4 processes, chain k uses its own seed line via run1's seeds copy)
case $SET in
 chk) NCH=1; P8="$(jak 8 5.25d0) NSweep=10 NBin=4 CPU_MAX=0.0"; P16="$(jak 16 5.25d0) NSweep=10 NBin=3 CPU_MAX=0.0"; CFG=(
 "b8|0|$BASEX|$P8 Nwrap=10"            "off8|0|$NEW|$P8 Nwrap=10"
 "fix8|1|$NEW|$P8 Nwrap=10 Nwrap_adapt=.T. Nwrap_min=10 Nwrap_max=10"  "ad8|1|$NEW|$P8 Nwrap=10 Nwrap_adapt=.T. Nwrap_min=5 Nwrap_k_up=1"
 "b16|2|$BASEX|$P16 Nwrap=10"          "off16|2|$NEW|$P16 Nwrap=10"
 "fix16|3|$NEW|$P16 Nwrap=10 Nwrap_adapt=.T. Nwrap_min=10 Nwrap_max=10" "ad16|3|$NEW|$P16 Nwrap=10 Nwrap_adapt=.T. Nwrap_min=5 Nwrap_k_up=1" ) ;;
 u525|u8) NCH=4; U=5.25d0; [ $SET = u8 ] && U=8.d0; P="$(jak 28 $U) NSweep=1 NBin=100000 CPU_MAX=0.155"; CFG=(
 "nw10|0 1|$NEW|$P Nwrap=10"           "nw20|2 3|$NEW|$P Nwrap=20"
 "ad20|4 5|$NEW|$P Nwrap=20 $AD"       "ad10|6 7|$NEW|$P Nwrap=10 $AD" ) ;;
 u40) NCH=1; P="$(jak 40 5.25d0) NSweep=1 NBin=100000 CPU_MAX=0.42"; A40="Nwrap_adapt=.T. Nwrap_min=8 Nwrap_k_up=1"; CFG=(
 "nw10|0 1|$NEW|$P Nwrap=10"           "nw20|2 3|$NEW|$P Nwrap=20"
 "ad10|4 5|$NEW|$P Nwrap=10 $A40"      "ad20|6 7|$NEW|$P Nwrap=20 $A40" ) ;;
 u525r|u8r) NCH=4; U=5.25d0; [ $SET = u8r ] && U=8.d0; P="$(jak 28 $U) NSweep=1 NBin=100000 CPU_MAX=0.38"; AR="Nwrap_adapt=.T. Nwrap_min=10 Nwrap_k_up=1 Nwrap_PG_low=1d-10 Nwrap_PG_high=1d-9"; CFG=(
 "nw16|0 1|$NEW|$P Nwrap=16"           "nw28|2 3|$NEW|$P Nwrap=28"
 "ar20|4 5|$NEW|$P Nwrap=20 $AR"       "ar28|6 7|$NEW|$P Nwrap=28 $AR" ) ;;
 u40r) NCH=1; P="$(jak 40 5.25d0) NSweep=1 NBin=100000 CPU_MAX=0.42"; AR="Nwrap_adapt=.T. Nwrap_min=8 Nwrap_k_up=1 Nwrap_PG_low=1d-10 Nwrap_PG_high=1d-9"; CFG=(
 "nw12|0 1|$NEW|$P Nwrap=12"           "nw16|2 3|$NEW|$P Nwrap=16"
 "ar12|4 5|$NEW|$P Nwrap=12 $AR"       "ar20|6 7|$NEW|$P Nwrap=20 $AR" ) ;;
esac
# u40: one chain per tile (Nwrap_min = 8 stacks: 50 entries of 2 x 2 x 3200^2 x 16 B = 33 GB per chain)
[ "$SET" = u40 -o "$SET" = u40r ] && export ZEX_NUMBER_OF_CCS=0:1,1:1,2:1,3:1,4:1,5:1,6:1,7:1
numactl --show | head -3
watch() { while :; do for d in $R/*_t*; do [ -f $d/data.h5 ] && echo "$(date +%s.%N) $d $(stat -c %Y.%y $d/data.h5 | cut -d' ' -f1)"; done; sleep 1; done; }
watch > $R/watch.log & W=$!
pids=""
for c in "${CFG[@]}"; do
  IFS='|' read -r lab tiles exe qp <<< "$c"
  for t in $tiles; do
    s=$(( t / 4 )); c0=$(( s * 56 + (t % 4) * 14 )); c1=$(( c0 + 13 ))
    for k in $(seq 0 $(( NCH - 1 ))); do
      ( export ZE_AFFINITY_MASK=$t OMP_NUM_THREADS=3
        numactl --physcpubind=$c0-$c1,$(( c0 + 112 ))-$(( c1 + 112 )) --membind=$s \
          python3 $S/run1.py $R/${lab}_t${t}_$k $exe $ST $qp > $R/${lab}_t${t}_$k.run1 ) &
      pids="$pids $!"
    done
  done
done
wait $pids
kill $W
if [ $SET = chk ]; then
  for L in 8 16; do
    b=$(ls -d $R/b${L}_t*_0)
    for v in off fix ad; do
      d=$(ls -d $R/${v}${L}_t*_0)
      h5diff -q $b/data.h5 $d/data.h5 > /dev/null 2>&1 && r=identical || r=DIFFERS
      cmp -s $b/confout_0.h5 $d/confout_0.h5 && c=identical || c=DIFFERS
      echo "L=$L $v vs base: data.h5 $r, confout $c"
    done
  done
fi
for f in $R/*/info; do echo "$f: $(grep -A1 'Precision Green' $f | tr -s ' ' | tr '\n' ' ' | cut -c1-90) $(grep 'Adaptive Nwrap: start' $f)"; done
python3 $S/eval_h5scan.py $R 1
grep -h 'Adaptive Nwrap: start' $R/*/info
