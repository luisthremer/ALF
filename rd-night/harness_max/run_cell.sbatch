#!/bin/bash
# sbatch [-J name] [--nodes 1] run_cell.sbatch LISTFILE        (one whole node = 8 tiles; partition test, max 1 h)
# LISTFILE lines:  ROUND TILE BUILD_DIR CELL NSWEEP LAYOUT [TOKEN ...]      ('#' comments).  All lines of the same ROUND run CONCURRENTLY, each on its own
#   TILE (so before/after pairs, repetitions, A/B builds of one round share the node and the same neighbours); rounds run one after the other.
#   Use distinct TILEs inside a round; put A and B of a comparison into the same round on different tiles (and swap the tiles in a second round).
# Results: stdout "RESULT {json}" lines, RUNROOT/results.jsonl (default RUNROOT = $HOME/rd-night-2026-12-06/runs/<jobid>), per-process info files under it.
#SBATCH --account=pn93la
#SBATCH --partition=test
#SBATCH --nodes=1
#SBATCH --time=00:55:00
#SBATCH --export=NONE
#SBATCH --get-user-env
#SBATCH -o /dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/logs/%x.%j.out
module load slurm_setup
H=/dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/harness_max
export RUNROOT=${RUNROOT:-/dss/dsshome1/0C/di38zuw/rd-night-2026-12-06/runs/$SLURM_JOB_ID}
mkdir -p $RUNROOT
echo "job $SLURM_JOB_ID node $(hostname) list $1 start $(date -Is) epoch $(date +%s)"
for r in $(awk '!/^#/ && NF {print $1}' "$1" | sort -n | uniq); do
  echo "== round $r start $(date -Is)"
  while read -r R TILE BD CELL NS LAY TOK; do
    [ "$R" = "$r" ] || continue
    ( TILE=$TILE $H/run_cell.sh $BD $CELL $NS $LAY $TOK > $RUNROOT/round${r}_tile${TILE}_${CELL}.log 2>&1; grep -h '^RESULT' $RUNROOT/round${r}_tile${TILE}_${CELL}.log || tail -5 $RUNROOT/round${r}_tile${TILE}_${CELL}.log ) &
  done < <(grep -v '^#' "$1" | awk 'NF')
  wait
  echo "== round $r end $(date -Is)"
done
echo "end $(date -Is) epoch $(date +%s)"
