#!/bin/bash
# timing L = 28, beta = 8: original (N_FL = 2, U = 5.25) Nwrap 10/20 vs mapped (N_FL = 1, U = -5.25) Nwrap 5/10
NODE=A; CPUMAX=0.30
. $SCRATCH/qcf_rd_phmap/scripts/jakfn.sh
CFG=("o10|0|$(jak 28 8.d0 2 5.25d0) Nwrap=10" "o10|1|$(jak 28 8.d0 2 5.25d0) Nwrap=10"
     "o20|2|$(jak 28 8.d0 2 5.25d0) Nwrap=20" "o20|3|$(jak 28 8.d0 2 5.25d0) Nwrap=20"
     "m5|4|$(jak 28 8.d0 1 -5.25d0) Nwrap=5"  "m5|5|$(jak 28 8.d0 1 -5.25d0) Nwrap=5"
     "m10|6|$(jak 28 8.d0 1 -5.25d0) Nwrap=10" "m10|7|$(jak 28 8.d0 1 -5.25d0) Nwrap=10")
. $SCRATCH/qcf_rd_phmap/scripts/node.sh
