#!/bin/bash
# #42 A30 baseline: (1) timing, release build of 73167d6f (base): s/sweep = (T(n) - T(lo)) / (n - lo) of two runs, 3 repetitions;
# (2) slot split, DEBUG build of f6ed335a with the slot timers (slots_f6ed335a): two runs of m and 3m sweeps, gpu_uprof = "1".
# n = clamp(round(20 s / s_probe), 4, 100), lo = max(1, n/4); m = clamp(round(6 s / s_probe), 1, 20); s_probe = probe CPU time / 2.
cd ~/alf-gpu/work/warp-baseline
mode=${1:-time}
awk '/^== /{c=$2" "$4} /^[0-9.]+ /{print c, $1}' logs/probe.log | while read cell lt t2; do
  s=$(python3 -c "print($t2/2)")
  if [ "$mode" = time ]; then
    n=$(python3 -c "print(max(4,min(100,round(20/$s))))"); lo=$(python3 -c "print(max(1,$n//4))")
    echo "== $cell ltau $lt n $n lo $lo"; ./run_cell.sh base $cell $n LO=$lo REPS=3 LTAU=$lt TAG=t$lt
  else
    m=$(python3 -c "print(max(1,min(20,round(6/$s))))")
    for k in $m $((3*m)); do echo "== $cell ltau $lt slots n $k"; ./run_cell.sh slots_f6ed335a $cell $k UPROF=1 LTAU=$lt TAG=s$lt; done
  fi
done
echo BASELINE_${mode}_DONE
