#!/bin/bash
# Nwrap need of the mapped model at real beta = L (Precision Green max < 1e-8): L = 28 Nwrap 3/4/5 (+ original Nwrap 10), L = 16 Nwrap 4/6/8/10
NODE=B; CPUMAX=0.33
. $SCRATCH/qcf_rd_phmap/scripts/jakfn.sh
CFG=("m3|0|$(jak 28 28.d0 1 -5.25d0) Nwrap=3" "m4|1|$(jak 28 28.d0 1 -5.25d0) Nwrap=4"
     "m5|2|$(jak 28 28.d0 1 -5.25d0) Nwrap=5" "o10|3|$(jak 28 28.d0 2 5.25d0) Nwrap=10"
     "s4|4|$(jak 16 16.d0 1 -5.25d0) Nwrap=4" "s6|5|$(jak 16 16.d0 1 -5.25d0) Nwrap=6"
     "s8|6|$(jak 16 16.d0 1 -5.25d0) Nwrap=8" "s10|7|$(jak 16 16.d0 1 -5.25d0) Nwrap=10")
. $SCRATCH/qcf_rd_phmap/scripts/node.sh
