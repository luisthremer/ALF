# GPU ledger (readability spec luisthremer/ALF#2)

Budget: SuperMUC-NG Phase 2 (project pn93la) at most 1000 GPU-h for the whole project; 1 node-hour = 4 GPU-h (4 Max 1550 per
node, whole nodes only). Other machines are listed for the record and cost nothing against that budget.

| date | job id | machine | node-h | GPU-h | purpose |
|---|---|---|---|---|---|
| 2026-12-05 | 572149 | SuperMUC-NG Ph2, partition test, 1 node (one tile used) | 0.13 (7 min 41 s) | 0.51 | replay gate (seam S2) of 2940f165 before #19: PASSED |
| 2026-12-05 | (no Slurm, nohup) | A30 (`ssh nividia`) | 0.03 (about 1.5 min) | - | replay gate (seam S2) of 2940f165 before #19: PASSED |

SuperMUC total so far: 0.51 GPU-h of 1000. The build ran on the login node (no allocation). Elapsed time of 572149 is
start 18:09:16 to the last write of its output file 18:16:57 (sacct database unreachable at the time).
