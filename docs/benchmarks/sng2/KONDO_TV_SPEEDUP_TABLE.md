# GPU node vs CPU node: Kondo and t-V, history of measured speedups

Rules for this file (task P2.11, branch `cm/feat/kondo-speedup`):
- Only measured values. `not measured` = no run exists; nothing is extrapolated. New measurements are appended as a new block under "History" (build/commit, machine, date); older blocks are never overwritten.
- Speedup = GPU node sweeps/h divided by CPU node sweeps/h (SuperMUC-NG Phase 2: GPU node = 4x Max 1550, 32 walkers; CPU node = 2x Xeon 8480, 112 ranks, 1 thread per rank). Below 1 = the GPU node is slower.
- Method: FT-AFQMC = finite temperature (Theta = 0); Projector = projector QMC (Theta > 0). Kondo and t-V have no projector measurement.
- Target of P2.11: Kondo, FT-AFQMC, Ltau=0, L=24, beta=4: speedup >= 2.0.

## CPU reference values (measured 2026-12-01, `results.csv`, best layout t1; not re-measured)

| Model | Ltau | Method | L | CPU s/sweep per rank | CPU node sweeps/h |
|---|---|---|---|---|---|
| Kondo | 0 | FT-AFQMC | 12 | 1.49 | 270924 |
| Kondo | 0 | FT-AFQMC | 16 | 9.56 | 42182 |
| Kondo | 0 | FT-AFQMC | 20 | 31.01 | 13002 |
| Kondo | 0 | FT-AFQMC | 24 | 100.30 | 4020 |
| Kondo | 0 | FT-AFQMC | 28 | 220.76 | 1826 |
| Kondo | 1 | FT-AFQMC | 12 | 2.98 | 135344 |
| Kondo | 1 | FT-AFQMC | 16 | 20.78 | 19399 |
| Kondo | 1 | FT-AFQMC | 20 | 74.23 | 5432 |
| Kondo | 1 | FT-AFQMC | 24 | 238.31 | 1692 |
| Kondo | 1 | FT-AFQMC | 28 | 546.10 | 738 |
| t-V | 0 | FT-AFQMC | 16 | 3.20 | 126097 |
| t-V | 0 | FT-AFQMC | 24 | 23.30 | 17302 |
| t-V | 0 | FT-AFQMC | 32 | 156.59 | 2575 |
| t-V | 0 | FT-AFQMC | 40 | 435.20 | 926 |
| t-V | 1 | FT-AFQMC | 16 | 5.18 | 77794 |
| t-V | 1 | FT-AFQMC | 24 | 41.13 | 9804 |
| t-V | 1 | FT-AFQMC | 32 | 295.45 | 1365 |
| t-V | 1 | FT-AFQMC | 40 | 809.52 | 498 |
| Kondo, t-V | 0, 1 | Projector | all | not measured | not measured |

CPU runs for Kondo at L >= 32 were not done.

## History of GPU speedups

### Block 1: 2026-12-01, build 9ed9918c (GPU line), SuperMUC-NG Phase 2 (before P2.11)

GPU s/sweep per walker in brackets; speedup in front.

| Model | Ltau | Method | L=12 | L=16 | L=20 | L=24 | L=28 | L=32 | L=40 |
|---|---|---|---|---|---|---|---|---|---|
| Kondo | 0 | FT-AFQMC | 0.06 (7.71) | 0.15 (17.65) | 0.28 (31.85) | 0.42 (68.85) | 0.56 (113.15) | not measured | not measured |
| Kondo | 1 | FT-AFQMC | 0.08 (10.10) | 0.20 (29.51) | 0.32 (66.01) | 0.37 (183.66) | 0.42 (372.23) | not measured | not measured |
| Kondo | 0 | Projector | not measured | not measured | not measured | not measured | not measured | not measured | not measured |
| Kondo | 1 | Projector | not measured | not measured | not measured | not measured | not measured | not measured | not measured |
| t-V | 0 | FT-AFQMC | not measured | 0.03 (35.53) | not measured | 0.08 (83.17) | not measured | 0.27 (166.83) | 0.42 (294.01) |
| t-V | 1 | FT-AFQMC | not measured | 0.04 (39.93) | not measured | 0.12 (98.82) | not measured | 0.28 (302.89) | not measured (GPU not run) |
| t-V | 0 | Projector | not measured | not measured | not measured | not measured | not measured | not measured | not measured |
| t-V | 1 | Projector | not measured | not measured | not measured | not measured | not measured | not measured | not measured |

For comparison (same block, Hubbard submatrix scheme): FT-AFQMC Ltau=0: 0.92 (L16), 2.17 (L24), 5.15 (L32), 6.86 (L40); Ltau=1: 0.91, 2.27, 5.79, 8.25; projector Ltau=0: 0.84, 2.59, 5.17, 6.78. Hubbard projector with Ltau=1 was not measured.

Source: `README.md` and `results.csv` in this folder (single runs, about 5%).

<!-- Append the next block here: "### Block 2: <date>, build <commit>, <machine>" -->

### Block 2: 2026-12-01, build 0f63afd6 (cm/feat/kondo-speedup, P2.11), SuperMUC-NG Phase 2

Device vertex blocks with delayed rank-k update and Kondo device observables. Layout w4t3 (32 walkers per GPU node). GPU s/sweep
per walker in brackets (L=24 measured; the others computed as 32 x 3600 / sweeps per hour); speedup in front. Job 568921.
CPU values unchanged (CPU path not touched).

| Model | Ltau | Method | L=12 | L=16 | L=20 | L=24 | L=28 | L=32 | L=40 |
|---|---|---|---|---|---|---|---|---|---|
| Kondo | 0 | FT-AFQMC | 0.26 (1.62) | 0.77 (3.56) | 1.39 (6.36) | 2.58 (11.12) | 3.37 (18.70) | not measured | not measured |
| Kondo | 1 | FT-AFQMC | not measured | not measured | not measured | not measured | not measured | not measured | not measured |
| t-V | 0, 1 | FT-AFQMC | not measured | not measured | not measured | not measured | not measured | not measured | not measured |

Other layouts, Kondo Ltau=0 L=24: w2t7 2.12 (8537 sweeps/h), w8t1 1.79 (7201 sweeps/h). Single runs.

### Block 3: 2026-12-01, build 05672869 (cm/dev/p2-13-submatrix, P2.13 native vertex-block kernel), SuperMUC-NG Phase 2

Native SYCL kernel of the vertex-block loop (block state in SLM). Layout w4t3, 8 bins, GPU s/sweep per walker in brackets; speedup in
front. Jobs 569304 (L = 16 / 24 / 32, Kondo L = 24), 569305 (tV L = 40). Same harness, bff09867 measured again for tV in the same
session (jobs 569214, 569335): tV 0.16 (5.84), 0.40 (16.68), 0.72 (61.82), 1.07 at L = 16 / 24 / 32 / 40. CPU values unchanged.

| Model | Ltau | Method | L=12 | L=16 | L=20 | L=24 | L=28 | L=32 | L=40 |
|---|---|---|---|---|---|---|---|---|---|
| Kondo | 0 | FT-AFQMC | not measured | not measured | not measured | 3.20 (8.96) | not measured | not measured | not measured |
| t-V | 0 | FT-AFQMC | not measured | 0.24 (3.85) | not measured | 0.54 (12.43) | not measured | 0.82 (54.75) | 1.19 (104.93) |
| Kondo, t-V | 1 | FT-AFQMC | not measured | not measured | not measured | not measured | not measured | not measured | not measured |

Single runs.
