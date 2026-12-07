#!/bin/bash
# run_cell.sh <build_dir> <cell> <nsweep> [TOKEN ...]      (cells: H256 H1024 H1024tau T1024 K1152 S576; see gen_cell.py)
# One GPU process at a time: every run takes the lock mkdir ~/rd-night-2026-12-06/gpu.lock (retry 30 s, up to 60 min), released at once after
# the run (also on failure/signal), and waits while nvidia-smi shows a foreign compute process.
# Timing (default): s/sweep from the DIFFERENCE of two runs, nsweep and LO sweeps (default nsweep/4):  (T_n - T_lo)/(n - lo), T = 'CPU Time' of
#   the info file (start-up cancels). Prints per repetition and median + (max-min)/median, acceptance, Precision Green (max).
# TOKENS (any order):  REPS=3  LO=<n>  SEED_FILE=<path>   UPROF=1  (one run with the slot timers, needs a DEBUG build with slot_timers.patch;
#   prints the slot table in s/sweep)   HOST=1 (gpu_disable: host path)   NBIN=<n>   TAG=<name>   ACCEL=<key=val> (extra accel line, repeatable
#   as ACCEL=a=b,c=d)   ONCE=1 (single run of nsweep, no differencing)   RUNDIR=<dir> (use this run dir)   NOLOCK=1 (no GPU lock, nice 19: host-only runs)   any other NAME=value is exported into the environment of ALF.out (e.g. ALF_GPU_DEBUG=1, ALF_GPU_XXX=...).
# Run directories: <build_dir>/runs/<cell>_<mode>_n<nsweep>_<tag>_<time>/   (info, stdout, parameters, accel, confout, data.h5)
BD=$(cd "$1" && pwd) || exit 1; CELL=$2; N=$3; shift 3
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$HERE; LOCK=~/alf-gpu/gpu.lock   # #42: the shared flock file of all sessions
ONCE=0; NOLOCK=0; RUNDIR=""; SEED_FILE=""; REPS=1; LO=$(( (N+3)/4 )); [ "$LO" -ge "$N" ] && LO=1; UPROF=0; HOST=0; LTAU=""; NBIN=1; TAG=run; ACC=""; ENVS=()
for t in "$@"; do case $t in
  LTAU=*) LTAU=${t#LTAU=};; REPS=*) REPS=${t#REPS=};; ONCE=*) ONCE=${t#ONCE=};; NOLOCK=*) NOLOCK=${t#NOLOCK=};; RUNDIR=*) RUNDIR=${t#RUNDIR=};; LO=*) LO=${t#LO=};; UPROF=*) UPROF=${t#UPROF=};; HOST=*) HOST=${t#HOST=};; NBIN=*) NBIN=${t#NBIN=};;
  TAG=*) TAG=${t#TAG=};; SEED_FILE=*) SEED_FILE=${t#SEED_FILE=};; ACCEL=*) ACC="$ACC ${t#ACCEL=}";; *=*) ENVS+=("$t");; *) echo "bad token $t"; exit 2;; esac; done
EXE=$BD/Prog/ALF.out; [ -x "$EXE" ] || { echo "no $EXE (run build.sh first)"; exit 1; }
[ "$UPROF" = 1 ] && ! grep -q "DEBUG BUILD\|ALF_DEBUG" "$BD/build.log" 2>/dev/null && { echo "UPROF=1 needs a DEBUG build (build.sh <dir> DEBUG)"; exit 1; }
. ~/alf-gpu/env/nvhpc26_11.sh; export OMP_NUM_THREADS=1
HAVE_LOCK=0
release() { [ "$HAVE_LOCK" = 1 ] && flock -u 9; HAVE_LOCK=0; }
trap 'release' EXIT; trap 'release; exit 130' INT TERM HUP
acquire() { local w=0
  while :; do
    exec 9>>"$LOCK"
    if flock -w 30 9; then HAVE_LOCK=1
      if [ -z "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader 2>/dev/null)" ]; then return 0; fi
      release; echo "foreign GPU process, waiting" >&2
    fi
    sleep 1; w=$((w+30)); [ $w -ge 7200 ] && { echo "lock timeout"; exit 3; }
  done; }
one() {  # one <nsweep> <mode> -> prints run dir
  local n=$1 mode=$2 d
  d="$BD/runs/${CELL}_${mode}_n${n}_${TAG}_$(date +%H%M%S)_$$"; [ -n "$RUNDIR" ] && d=$RUNDIR
  local opt=(--nbin $NBIN); [ -n "$LTAU" ] && opt+=(--ltau $LTAU); [ "$HOST" = 1 ] && opt+=(--host); [ "$UPROF" = 1 ] && opt+=(--uprof)
  for a in $ACC; do for kv in ${a//,/ }; do opt+=(--accel "$kv"); done; done
  python3 "$HERE/gen_cell.py" "$BD" "$CELL" "$d" "$n" "${opt[@]}" || exit 1
  [ -n "$SEED_FILE" ] && cp "$SEED_FILE" "$d/seeds"
  [ "$NOLOCK" = 1 ] || acquire
  ( cd "$d" && env "${ENVS[@]}" $([ "$NOLOCK" = 1 ] && echo nice -n 19) "$EXE" > stdout 2>&1; echo "rc=$?" > rc )
  release
  echo "$d"; }
if [ "$ONCE" = 1 ]; then   # single run, no differencing (reference runs): prints info numbers
  d=$(one "$N" once | tail -1); echo "run dir $d ($(cat $d/rc))"; python3 "$HERE/cellstat.py" info "$d/info"; exit 0
fi
if [ "$UPROF" = 1 ]; then
  d=$(one "$N" slots | tail -1); echo "run dir $d ($(cat $d/rc))"
  python3 "$HERE/cellstat.py" info "$d/info" | awk '{print "cpu_time",$1,"acc",$2,"precG_max",$3,"precP_max",$4}'
  python3 "$HERE/cellstat.py" slots "$d/info" "$N"
  exit 0
fi
S=(); for r in $(seq 1 $REPS); do
  dh=$(one "$N" hi | tail -1); dl=$(one "$LO" lo | tail -1)
  read th acc pg pp nh < <(python3 "$HERE/cellstat.py" info "$dh/info"); read tl _ _ _ nl < <(python3 "$HERE/cellstat.py" info "$dl/info")
  s=$(python3 -c "print(($th-$tl)/($nh-$nl))"); S+=($s)
  echo "rep $r: n=$nh T=$th s | lo=$nl T=$tl s | s/sweep=$s startup~$(python3 -c "print($tl-$nl*$s)") s | acc=$acc precG_max=$pg precP_max=$pp $(cat $dh/rc) dir=$dh"
done
echo "RESULT cell=$CELL build=$BD n=$N lo=$LO reps=$REPS host=$HOST env='${ENVS[*]}' s/sweep median,spread: $(python3 "$HERE/cellstat.py" med "${S[@]}")"
