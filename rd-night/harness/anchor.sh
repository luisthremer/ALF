#!/bin/bash
# anchor.sh <build_dir> [mode] [TOKENS...]   mode: time (default; 3 reps, difference method) | slots (one UPROF run per cell, needs DEBUG+timers build)
# -> prints to stdout; redirect to ~/rd-night-2026-12-06/logs/anchor_<name>.log . Sweep counts = the baseline ones (~25-30 s per timing run).
B=$1; MODE=${2:-time}; shift 2 2>/dev/null; EXTRA=("$@")
cd ~/rd-night-2026-12-06
if [ "$MODE" = slots ]; then
  for spec in "H256 40" "H1024 8" "H1024tau 6" "T1024 3" "K1152 2" "S576 2"; do
    set -- $spec; echo "== $1 n=$2 (slots)"; ./run_cell.sh $B $1 $2 UPROF=1 TAG=slots "${EXTRA[@]}"
  done
else
  for spec in "H256 100 LO=25" "H1024 16 LO=4" "H1024tau 10 LO=3" "T1024 5 LO=2" "K1152 3 LO=1" "S576 3 LO=1"; do
    set -- $spec; echo "== $1 n=$2 $3"; ./run_cell.sh $B $1 $2 $3 REPS=3 TAG=anchor "${EXTRA[@]}"
  done
fi
