# GPU ledger (readability spec luisthremer/ALF#2)

Budget: SuperMUC-NG Phase 2 (project pn93la) at most 1000 GPU-h for the whole project; 1 node-hour = 4 GPU-h (4 Max 1550 per
node, whole nodes only). Other machines are listed for the record and cost nothing against that budget.

| date | job id | machine | node-h | GPU-h | purpose |
|---|---|---|---|---|---|
| 2026-12-05 | 572149 | SuperMUC-NG Ph2, partition test, 1 node (one tile used) | 0.13 (7 min 41 s) | 0.51 | replay gate (seam S2) of 2940f165 before #19: PASSED |
| 2026-12-05 | (no Slurm, nohup) | A30 (`ssh nividia`) | 0.03 (about 1.5 min) | - | replay gate (seam S2) of 2940f165 before #19: PASSED |
| 2026-12-05 | 572162 | SuperMUC-NG Ph2, partition test, 1 node (one tile used) | 0.24 (14 min 17 s) | 0.95 | #19 at 8a1f586c vs integrate 508dd2f4 (GPU=intel AOT pvc): replay (S2) of both PASSED; byte comparison of every output file: only the timing line "GPU mirror setup time" differs |
| 2026-12-05 | 572167 | SuperMUC-NG Ph2, partition test, 1 node | 0.02 (under 1 min) | 0.07 | #19 at 12c2aa3a (after merging #17): no result, the builds were not DEBUG builds and the replay harness skipped (since #17 it needs `configure.sh ... DEBUG` and `--debug-build`) |
| 2026-12-05 | 572171 | SuperMUC-NG Ph2, partition test, 1 node (one tile used) | 0.24 (14 min 30 s) | 0.97 | #19 at 12c2aa3a vs integrate 0ea75e54, DEBUG builds: replay (S2) of both PASSED; byte comparison: 0 files differ |
| 2026-12-05 | (no Slurm, nohup) | A30 (`ssh nividia`) | 0.13 (7.6 min) | - | #19 at 8a1f586c vs 508dd2f4 (GPU=nvidia cc80): replay of both PASSED (23 cases); byte comparison: only the timing line differs. Also ctest 55-cuda-linalg, 56-cuda-order, accel-backend: passed |
| 2026-12-05 | (no Slurm, nohup) | A30 (`ssh nividia`) | 0.13 (7.6 min) | - | #19 at 12c2aa3a vs 0ea75e54, DEBUG builds: replay of both PASSED; byte comparison: one bin of hmc-su2 replay `Ener_scal` differs by 2 ulp, not reproduced when the case runs alone (4 of 4 identical; KNOWN_ISSUES T19-1). A non-DEBUG attempt before it only printed "skipped" (seconds) |
| 2026-12-05 | (no Slurm, nohup) | MI210 (`ssh amd`) | 0.01 | - | #19 at 1805322c and at 12c2aa3a (GPU=amd, compile and unit tests, built by hand: no cmake there): 55-linalg-hip compare PASSED, mixed control fails as it must, accel-backend OK; Analysis links no HIP library |
| 2026-12-05 | 572218 | SuperMUC-NG Ph2, partition test, 1 node (one tile used) | 0.24 (14 min 39 s) | 0.98 | #19 at ec0544ee (after merging #14 and #18) vs integrate 6840f698, DEBUG builds: replay (S2) of both PASSED; byte comparison: 0 files differ. Production build (no DEBUG) of ec0544ee on the login node: lib, program, Analysis OK, no GPU SDK library in Analysis |
| 2026-12-05 | (no Slurm, nohup) | A30 (`ssh nividia`) | 0.13 (7.6 min) | - | #19 at ec0544ee vs 6840f698, DEBUG builds: replay of both PASSED (23 cases); byte comparison: 0 files differ. Production build of ec0544ee: lib, program, Analysis, tests 55/56/accel-backend compile |
| 2026-12-05 | (no Slurm, nohup) | MI210 (`ssh amd`) | 0.01 | - | #19 at 4fc4a748 and ec0544ee (GPU=amd, by hand): build OK; 55-linalg-hip compare PASSED with the own HIP QR and with hipSOLVER (`hip_qr = .false.`), mixed control fails as it must, accel-backend OK; Analysis links no HIP library |
| 2026-12-05 | 572269 | SuperMUC-NG Ph2, partition test, 1 node (one tile used) | 0.24 (14 min 37 s) | 0.97 | #20 at a02a285c vs integrate ecf1cfd1, DEBUG builds (GPU=intel AOT pvc): S3 test 58-slot-propagate (openmp_offload vs host variant) PASSED, checkerboard 2.9e-16, dense 0, `propagate_slice = host` with the GPU path on stops; replay (S2) of both PASSED; byte comparison: 0 files differ. The S3 test was compiled by hand on the login node (KNOWN_ISSUES T20-1) |
| 2026-12-05 | (no Slurm, nohup) | A30 (`ssh nividia`) | 0.13 (7.6 min) | - | #20 at a02a285c vs ecf1cfd1 (GPU=nvidia cc80, DEBUG builds): S3 test 58-slot-propagate PASSED (checkerboard 2e-16, dense 0, refuse stops); replay of both PASSED (23 cases); byte comparison: one bin of the `proj-su2-delayed-N4` replay `Ener_scal` differs by 2 ulp (shared GPU, 8 groups). Run alone, ref twice and new twice: data files identical, equal to the shared new run (KNOWN_ISSUES T19-1) |
| 2026-12-05 | (no Slurm, nohup) | MI210 (`ssh amd`) | 0.01 | - | #20 at a02a285c (AMDGPU noMPI GPU=amd): lib, program and Analysis build. Compile only, no device run for #20 |

SuperMUC total so far: 4.45 GPU-h of 1000 (0.51 + 0.95 + 0.07 + 0.97 + 0.98 + 0.97). The build ran on the login node (no allocation). Elapsed time of 572149 is
start 18:09:16 to the last write of its output file 18:16:57 (sacct database unreachable at the time).
The sacct database was unreachable for 572162, 572167, 572171 and 572218 as well: start is the first file the job wrote, end the last
write of its output file. For 572269 (sacct unreachable too) start is the start time squeue showed (21:17:29), end the last
write of its output file (21:32:06).
