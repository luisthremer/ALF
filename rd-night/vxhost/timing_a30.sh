#!/bin/bash
# rd-night C2: A30 timing pairs (difference method, same build, flag off / on) and slot splits (prof build)
cd ~/rd-night-2026-12-06
A=ACCEL=gpu_vxb_host=.true.,allow_experimental=.true.
./run_cell.sh vxhost/rel T1024 5 LO=2 REPS=1 TAG=off
./run_cell.sh vxhost/rel T1024 5 LO=2 REPS=1 TAG=on $A
./run_cell.sh vxhost/rel K1152 3 LO=1 REPS=1 TAG=off
./run_cell.sh vxhost/rel K1152 3 LO=1 REPS=1 TAG=on $A
./run_cell.sh vxhost/prof T1024 3 UPROF=1 TAG=off
./run_cell.sh vxhost/prof T1024 3 UPROF=1 TAG=on $A
./run_cell.sh vxhost/prof K1152 2 UPROF=1 TAG=off
./run_cell.sh vxhost/prof K1152 2 UPROF=1 TAG=on $A
echo ALLDONE
