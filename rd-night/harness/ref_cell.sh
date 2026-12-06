#!/bin/bash
# ref_cell.sh <build_dir> <cell>   2 sweeps, default seed (Start/seeds), NBin 1: device run (GPU lock) -> <build_dir>/ref/<cell>/dev, host run on the
# same binary (accel gpu_disable = .true.; no GPU lock, nice 19, one thread) -> <build_dir>/ref/<cell>/host; then h5cmp.py (device vs host).
BD=$(cd "$1" && pwd); C=$2; HERE=$(cd "$(dirname "$0")" && pwd); R=$BD/ref/$C; mkdir -p $R
. ~/alf-gpu/env/nvhpc26_11.sh; . ~/alf-gpu/venv/bin/activate
$HERE/run_cell.sh $BD $C 2 ONCE=1 RUNDIR=$R/dev TAG=ref > $R/dev.log 2>&1
$HERE/run_cell.sh $BD $C 2 ONCE=1 HOST=1 NOLOCK=1 RUNDIR=$R/host TAG=ref > $R/host.log 2>&1
python3 $HERE/h5cmp.py $R/dev $R/host > $R/compare_dev_host.txt 2>&1; cat $R/compare_dev_host.txt
