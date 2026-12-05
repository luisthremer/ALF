# Device gate before #19: replay test (seam S2) on real devices, 2026-12-05

Code: `git archive 2940f165` (cm/dev/readability-integrate), unchanged; no script or source fix was needed, so the host path
is untouched (S1). Harness: `testsuite/GPU.tests/gpu_replay.py`, all 23 serial cases (19 `ok`, 3 `fault`, `abort-short`,
`invert-mz`); one GPU / one tile, noMPI. Tempering cases (MPI build) were not part of this gate.

| machine | backend | build | job | verdict | largest scaled diff vs tol (ok cases) |
|---|---|---|---|---|---|
| SuperMUC-NG Ph2, Max 1550 | GPU=intel, OpenMP offload + oneMKL, AOT pvc, ifx 2025.3 | `configure.sh SUPERMUCNG2 noMPI GPU=intel`, `ALF_INTEL_AOT=pvc` | 572149 (`replay_smuc2.sbatch`) | PASSED 23/23 | ratio: tV-delayed-N4 1.03e-12 / 1e-11; absolute: mz-standard 1.47e-9 / 4.7e-8 |
| A30 (`nividia`) | GPU=nvidia, cuBLAS/cuSOLVER, cc80, nvhpc 26.11 | `configure.sh PGI noMPI GPU=nvidia`, `ALF_GPU_CC=cc80` | nohup, under `~/alf-gpu/gpu.lock` | PASSED 23/23 | ratio: hmc-su2 1.01e-12 / 1e-11; absolute: mz-standard 2.73e-9 / 8e-8 |

Every `ok` case: 0 flips, all recorded decisions consumed, confout byte-identical for discrete fields, every output within
the rule at about 1/10 of the tolerance or less. Negative controls behave: `fault-upd*` rejected (scaled diff 8.9e-3 on
Intel, 9.4e-2 on A30), `fault-kondo-auto` rejected (4.4e-4 / 1.7e-4), `abort-short` stops with exit 1, `invert-mz`
acceptances sum to 1. Device vertex blocks (`kondo-auto`, decision on the device via `Replay_force`) replay exactly
(max weight diff 0 on both).

Remote directories (kept): SuperMUC `~/rgate_2940f165` (src, build logs, `replay_572149/`, `alf_replay.572149.out`);
nividia `~/rgate_2940f165` (src, `build_a30.log`, `replay_a30/`, `replay_a30.log`, `run_a30.sh`).
