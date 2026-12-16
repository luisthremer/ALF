# SuperMUC-NG Phase 2: GPU node vs CPU node, several models (2026-12-01)

Code: GPU line `Code-modularity-GPU` commit 9ed9918c. GPU node = 4x Max 1550 (8 tiles, 32 walkers, layout w4t3; L=40 Hubbard: w2t7). CPU node = 2x Xeon 8480 (112 cores), best of 1 thread/rank (t1) and 4 threads/rank (t4). Sequential_scheme=auto. Metric: node throughput in sweeps per node-hour (each GPU walker / CPU rank runs its own walker; the s/sweep columns are per walker, so they are NOT the node speedup). Speedup = GPU node sweeps/h divided by CPU node sweeps/h. Every number below is measured (single run each, error about 5%); nothing is extrapolated. Raw data: `results.csv` (columns as in node_throughput/analyse.py). Correctness: GPU and CPU observables agree in the smoke test for all models (projector included).

Hubbard grant set: N_Phi=L^2/2, U=5.25, beta=4, Dtau=0.1, Nwrap=10, N_delay=64 (Hubbard uses the submatrix scheme). Kondo: Bilayer_square; tV: Square, N_SUN=1 (both have non-diagonal vertices: with Sequential_scheme=auto the GPU path runs the standard rank-1 update, one vertex at a time, and the CPU runs the delayed scheme; GPU rule in Prog/lowrank_update_mod.F90, "AUTO -> STANDARD").

### Hubbard (grant set), Ltau=0

| L | GPU s/sweep per walker | CPU s/sweep per rank (best layout) | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node speedup | note |
|---|---|---|---|---|---|---|
| 16 | 0.88 | 2.82 (t1) | 131350 | 143103 | 0.92 | measured |
| 24 | 2.90 | 22.02 (t1) | 39744 | 18311 | 2.17 | measured |
| 32 | 9.07 | 163.56 (t1) | 12702 | 2465 | 5.15 | measured |
| 36 | 15.42 | 229.27 (t1) | 7470 | 1759 | 4.25 | measured |
| 40 | 8.90 | 427.86 (t1) | 6469 | 942 | 6.86 | measured |

### Hubbard (grant set), Ltau=1

| L | GPU s/sweep per walker | CPU s/sweep per rank (best layout) | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node speedup | note |
|---|---|---|---|---|---|---|
| 16 | 1.94 | 6.17 (t1) | 59480 | 65375 | 0.91 | measured |
| 24 | 6.94 | 55.15 (t1) | 16598 | 7311 | 2.27 | measured |
| 32 | 20.39 | 413.49 (t1) | 5649 | 975 | 5.79 | measured |
| 36 | 34.03 | 609.40 (t1) | 3385 | 662 | 5.12 | measured |
| 40 | 19.65 | 1134.22 (t1) | 2931 | 356 | 8.25 | measured |

### Hubbard projector (Theta>0), Ltau=0 (equal time)

| L | GPU s/sweep per walker | CPU s/sweep per rank (best layout) | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node speedup | note |
|---|---|---|---|---|---|---|
| 16 | 1.14 | 3.37 (t1) | 100682 | 119808 | 0.84 | measured |
| 24 | 2.51 | 22.74 (t1) | 45952 | 17731 | 2.59 | measured |
| 32 | 9.24 | 167.27 (t1) | 12461 | 2410 | 5.17 | measured |
| 36 | 13.32 | 214.44 (t1) | 8646 | 1880 | 4.60 | measured |
| 40 | 8.18 | 388.12 (t1) | 7046 | 1039 | 6.78 | measured |

### Kondo (Bilayer_square), Ltau=0

| L | GPU s/sweep per walker | CPU s/sweep per rank (best layout) | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node speedup | note |
|---|---|---|---|---|---|---|
| 12 | 7.71 | 1.49 (t1) | 14938 | 270924 | 0.06 | measured |
| 16 | 17.65 | 9.56 (t1) | 6526 | 42182 | 0.15 | measured |
| 20 | 31.85 | 31.01 (t1) | 3617 | 13002 | 0.28 | measured |
| 24 | 68.85 | 100.30 (t1) | 1673 | 4020 | 0.42 | measured |
| 28 | 113.15 | 220.76 (t1) | 1018 | 1826 | 0.56 | measured |

### Kondo (Bilayer_square), Ltau=1

| L | GPU s/sweep per walker | CPU s/sweep per rank (best layout) | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node speedup | note |
|---|---|---|---|---|---|---|
| 12 | 10.10 | 2.98 (t1) | 11401 | 135344 | 0.08 | measured |
| 16 | 29.51 | 20.78 (t1) | 3903 | 19399 | 0.20 | measured |
| 20 | 66.01 | 74.23 (t1) | 1745 | 5432 | 0.32 | measured |
| 24 | 183.66 | 238.31 (t1) | 627 | 1692 | 0.37 | measured |
| 28 | 372.23 | 546.10 (t1) | 310 | 738 | 0.42 | measured |

### tV (Square, N_SUN=1), Ltau=0

| L | GPU s/sweep per walker | CPU s/sweep per rank (best layout) | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node speedup | note |
|---|---|---|---|---|---|---|
| 16 | 35.53 | 3.20 (t1) | 3242 | 126097 | 0.03 | measured |
| 24 | 83.17 | 23.30 (t1) | 1385 | 17302 | 0.08 | measured |
| 32 | 166.83 | 156.59 (t1) | 690 | 2575 | 0.27 | measured |
| 40 | 294.01 | 435.20 (t1) | 392 | 926 | 0.42 | measured |

### tV (Square, N_SUN=1), Ltau=1

| L | GPU s/sweep per walker | CPU s/sweep per rank (best layout) | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node speedup | note |
|---|---|---|---|---|---|---|
| 16 | 39.93 | 5.18 (t1) | 2885 | 77794 | 0.04 | measured |
| 24 | 98.82 | 41.13 (t1) | 1166 | 9804 | 0.12 | measured |
| 32 | 302.89 | 295.45 (t1) | 380 | 1365 | 0.28 | measured |
| 40 | n/a | 809.52 (t1) | 0 | 498 | n/a | measured |

## Findings

- Hubbard, Ltau=1: GPU node is 0.9x (L=16), 2.3x (24), 5.8x (32), 5.1x (36), 8.3x (40) a CPU node. Ltau=1 costs 2.2-2.4x Ltau=0 on the GPU and 2.3-2.8x on the CPU, so the speedup is about the same as for Ltau=0.
- Projector (Theta>0, equal time): 0.8x (16), 2.6x (24), 5.2x (32), 4.6x (36), 6.8x (40), same as Hubbard without projector.
- Kondo and tV: the GPU node is slower than a CPU node up to about L=28 (Kondo) and L=32 (tV); best measured 0.56x (Kondo L=28), 0.42x (tV L=40; Kondo Ltau=1 L=28 0.42x). The trend rises with L (tV 0.03, 0.08, 0.27, 0.42 for L=16, 24, 32, 40), but a crossover above 1 is not reached in the measured range. On the GPU these models run the standard update (one vertex at a time, about 250k blocking launches and copies per sweep at L=16 on an A30, P2.11), not the submatrix path of Hubbard; the CPU node runs the delayed scheme. So this is GPU standard against CPU delayed. A blocked update for their rank-2 vertices is open work (P2.11).
- Not measured: Kondo GPU at L>=32 and tV Ltau=1 GPU at L=40 (not run); CPU runs for Kondo at L>=32. Do not quote values there.
- Open: Ltau=0 on this build is 15-25% slower than the grant ALF GPU numbers; cause unknown.

Raw data (`results.csv`): tag `archive/docs-raw-results`, path `docs/benchmarks/sng2/results.csv`.
