#!/bin/bash
# sampler.sh MPIPID DIR EXE : poor-man's host profile. Every ~0.25 s eu-stack of the main thread of two ranks (first rank of tile 0 and of tile 4).
# Writes DIR/stacks.txt ("### rank-index pid epoch" followed by the frames of the main thread, symbolised). No change to the program.
P=$1; D=$2; EXE=$3
mapfile -t PIDS < <(pgrep -x ALF.out | sort -n)
N=${#PIDS[@]}; [ $N -lt 2 ] && { echo "only $N pids"; exit 1; }
SEL=(${PIDS[0]} ${PIDS[$(( N / 2 ))]})
echo "ranks found $N, sampling ${SEL[*]}"
while kill -0 $P 2>/dev/null; do
  for pid in "${SEL[@]}"; do
    echo "### $pid $(date +%s.%N)"
    timeout 4 eu-stack -p $pid -n 64 2>/dev/null | awk -v pid=$pid '/^TID /{m=($2==pid":")} m'
  done
  sleep 0.15
done > $D/stacks.txt
