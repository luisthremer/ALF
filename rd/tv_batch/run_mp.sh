#!/bin/bash
# P2.16: P processes on one GPU (tile), each with Wp walkers, started together (barrier at t0) after their warm-up.
# Usage: run_mp.sh BIN L P Wp batched sync npass [delay_s]   -> one RESULT line per process + an AGG line
BIN=$1; L=$2; P=$3; WP=$4; BT=$5; SY=$6; NP=$7; DL=${8:-20}
T0=$(( $(date +%s%3N) + DL*1000 ))
TMP=$(mktemp -d)
for p in $(seq 0 $((P-1))); do
  timeout ${RUN_TIMEOUT:-300} $BIN -L $L -W $WP -batched $BT -sync $SY -npass $NP -warm 1 -proc $p -t0 $T0 > $TMP/out.$p 2>&1 &
done
wait
grep -q RESULT $TMP/out.0 && grep -h RESULT $TMP/out.* || head -50 $TMP/out.*
# aggregate: walker-slices per second of the whole device = P*Wp*npass / max(wall); per walker-slice tile time in ms
awk -v P=$P -v W=$WP -v N=$NP -v L=$L -v B=$BT -v S=$SY '/RESULT/{for(i=1;i<=NF;i++) if($i ~ /^wall=/){split($i,a,"=");w=a[2]+0; if(w>m)m=w}} END{printf "AGG L=%d P=%d Wp=%d batched=%d sync=%d tile_ms_per_walker_slice=%.3f maxwall=%.3f\n", L,P,W,B,S,1e3*m/(P*W*N),m}' $TMP/out.*
rm -r $TMP
