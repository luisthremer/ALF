#!/bin/bash
# Ticket 302c-2 round 4 (development only), on intel: all tables over rounds 2+3+4, generated from processed runs, per beta and path -> t302c-2d/tab/
#   gates_b<beta>_<path>.{json,log}   t302c2c_gates.py (unchanged code of round 3) over
#       main runs: round 2's m<beta>_<path>_dev5, _dev6 (t302c-2b/runs, label r2_), round 3's m<beta>_<path>_dev10, _dev11 (beta 10 only;
#                  t302c-2c/runs, label r3_; the bit-identity reruns of dev5 are left out) and round 4's m<beta>_<path>_dev* (t302c-2d/runs);
#                  all with the binaries of d3e82a36 (round 2's main runs carry over: bit identity shown in round 3, logs/bitid.txt)
#       controls:  round 2's f<beta>_<path>_* (08559f0b binaries, label r2_), round 3's (label r3_) and round 4's, processed ones only
#   summary.md                        t302c2d_summary.py: tables (a)-(d) of round 3 over the pooled rounds, (e) kinds, (f) decisive gate sets
cd ~/alf-gpu/work/t302c-2d || exit 1; export TMPDIR=$PWD/tmp
O2=$HOME/alf-gpu/work/t302c-2b; O3=$HOME/alf-gpu/work/t302c-2c
P=~/alf-gpu/venv/bin/python3; mkdir -p tab
for b in 4 10; do
  c=hub12x12_cb_p; [ $b = 10 ] && c=hub12x12_cb_b10_p
  for p in def log; do
    g=()
    for d in $O2/runs/m${b}_${p}_dev5/$c $O2/runs/m${b}_${p}_dev6/$c; do [ -f $d/qref_proc.json ] && g+=("main:r2_$(basename $(dirname $d))=$d"); done
    for d in $O3/runs/m${b}_${p}_dev*/$c; do case $d in */m${b}_${p}_dev5/*) continue;; esac
      [ -f $d/qref_proc.json ] && g+=("main:r3_$(basename $(dirname $d))=$d"); done
    for d in runs/m${b}_${p}_dev*/$c; do [ -f $d/qref_proc.json ] && g+=("main:$(basename $(dirname $d))=$PWD/$d"); done
    for d in $O2/runs/f${b}_${p}_*/$c; do [ -f $d/qref_proc.json ] && g+=("flt:r2_$(basename $(dirname $d))=$d"); done
    for d in $O3/runs/f${b}_${p}_*/$c; do [ -f $d/qref_proc.json ] && g+=("flt:r3_$(basename $(dirname $d))=$d"); done
    for d in runs/f${b}_${p}_*/$c; do [ -f $d/qref_proc.json ] && g+=("flt:$(basename $(dirname $d))=$PWD/$d"); done
    q=bin/qref_pp.out; [ $p = log ] && q=bin/qref_log.out
    $P -I t302c2c_gates.py tab/gates_b${b}_$p.json b${b}_$p $p $(cut -d' ' -f1 $q.sha256) "${g[@]}" > tab/gates_b${b}_$p.log 2>&1
    echo "gates b${b}_$p rc=$? (${#g[@]} runs)"
  done
done
$P -I t302c2d_summary.py tab > tab/summary.md; echo "summary rc=$?"
