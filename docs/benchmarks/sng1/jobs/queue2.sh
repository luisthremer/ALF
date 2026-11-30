#!/bin/bash
cd /hppfs/work/pn73xu/di38zuw/SNG1_BENCH_2026-11-30/jobs
while IFS="|" read -r args; do
  until [ "$(squeue -u di38zuw -h | wc -l)" -lt 3 ]; do sleep 20; done
  eval "sbatch $args" >> submitted.txt 2>&1
done <<"LIST"
-N5 -J s1_L16 -t 00:10:00 multi.sh 16:1:11:4 16:2:11:4 16:4:11:4 16:6:11:4 16:8:11:4
-N5 -J s1_L24 -t 00:20:00 multi.sh 24:1:6:4 24:2:6:4 24:4:6:4 24:6:6:4 24:8:6:4
-N5 -J s1_L32 -t 00:30:00 multi.sh 32:1:4:4 32:2:4:4 32:4:4:4 32:6:4:4 32:8:4:4
-N5 -J s1_L36 -t 00:30:00 multi.sh 36:1:3:4 36:2:3:4 36:4:3:4 36:6:3:4 36:8:3:4
LIST
