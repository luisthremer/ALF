#!/bin/bash
# run_case.sh LABEL NSWEEP [plain|uprof]
# One case, one run (NBin = 1, NSweep = NSWEEP), medium size from cases.tsv (L1 L2 from the case line, Beta 4, Dtau 0.1, Nwrap 10).
# Runs ALF-p217.out under nsys inside flock (GPU exclusive), then nsys stats (csv), sqlite export and analyze_case.py.
# uprof: ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1 (phase timers; info file kept).
# Output: ~/alf-gpu/p217/runs/LABEL/nswNSWEEP[_uprof]/ (info, parameters, prof.nsys-rep, prof.sqlite, st_*.csv, metrics.tsv)
set -u
LABEL=$1; NS=$2; MODE=${3:-plain}
P=$HOME/alf-gpu/p217
START=$HOME/alf-gpu/src/ALF-p217/Scripts_and_Parameters_files/Start
EXE=$HOME/alf-gpu/bin/ALF-p217.out
line=$(awk -F'\t' -v l="$LABEL" '$1==l' "$P/cases.tsv")
[ -n "$line" ] || { echo "no case $LABEL in cases.tsv" >&2; exit 2; }
L1=$(printf '%s' "$line" | cut -f3); L2=$(printf '%s' "$line" | cut -f4); EDITS=$(printf '%s' "$line" | cut -f5)
SUF=""; [ "$MODE" = uprof ] && SUF="_uprof"
D=$P/runs/$LABEL/nsw${NS}${SUF}
rm -rf "$D"; mkdir -p "$D"; cd "$D" || exit 3
python3 -I "$P/mkp217.py" "$START/parameters" "$L1" "$L2" "$NS" 1 "$EDITS" > parameters || { echo "mkp217 failed" >&2; exit 3; }
cp "$START/seeds" seeds
export TMPDIR=$P/tmp; mkdir -p "$TMPDIR"
. "$HOME/alf-gpu/env/nvhpc26_11.sh"
for v in $(env | sed -n 's/^\(ALF_[A-Za-z0-9_]*\)=.*/\1/p'); do unset "$v"; done
export OMP_NUM_THREADS=1
if [ "$MODE" = uprof ]; then export ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1; fi
date -Is > start.txt
flock "$HOME/alf-gpu/gpu.lock" timeout -k 30 1200 nsys profile --trace=cuda,nvtx,openmp -o "$D/prof" -f true --stats=false "$EXE" > run.log 2>&1
RC=$?
date -Is > end.txt
for rep in cuda_gpu_kern_sum cuda_api_sum cuda_gpu_mem_time_sum cuda_gpu_mem_size_sum; do nsys stats -q --report $rep --format csv "$D/prof.nsys-rep" > "$D/st_$rep.csv" 2>> stats.log; done
nsys export --type sqlite -o "$D/prof.sqlite" -f true "$D/prof.nsys-rep" > export.log 2>&1
python3 -I "$P/analyze_case.py" "$D" "$LABEL" "$NS" "$MODE" "$RC" > metrics.tsv
echo "$LABEL nsw$NS $MODE rc=$RC"
