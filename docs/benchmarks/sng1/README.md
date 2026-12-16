# ALF CPU benchmark on SuperMUC-NG Phase 1 (2026-11-30), compared with the Phase-2 proposal CPU numbers

Same benchmark as the "node throughput" test of the SuperMUC-NG Phase 2 proposal (CPU-node side), run on one Phase 1 node
(2x Xeon Platinum 8174, 48 cores, thin node) in the `test` partition. Reference = Phase 2 host CPU node (2x Xeon 8480L, 112 cores),
`phase2_results_beta4.csv` (fork branch `bench/supermuc2-grant-2026-11`, `node_throughput/results.csv`).
Proposal repo: `git.physik.uni-wuerzburg.de:fassaad/juelich` (Wuerzburg GitLab, folder `SuperMUC_Phase2_Conversion_2026`); not cloned, the fork branch holds the same data.

## Setup
- Code: ALF commit **410c7b04** (fork branch `antrag/2026-11-27`), the version of the Phase-2 CPU runs; no source change. Not the current `Code-modularity-CPU` tip, to keep the comparison exact.
- Build (login node, no `make` on compute nodes): `source configure.sh IntelLLVM PP HDF5 NO-INTERACTIVE`, i.e. `mpiifort -fc=ifx -std08 -cpp -O3 -fp-model=fast=2 -no-prec-div -static -xHost -unroll -finline-functions -no-wrap-margin -DMPI -DTEMPERING -DPARALLEL_PARAMS -DHDF5`, modules `intel/2025.3.0 intel-mpi/2021.15.0 intel-mkl/2025.3.0 hdf5/1.14.5-intel25` (as the Phase-2 build). Binary md5 `ffb34709cefbb97fab064165f847ccb3`. Scripts: `jobs/`.
- Model/parameters (`jobs/make_params.py` on the jakob_params template, as Phase 2): Hubbard, square, L1=L2=L, N_Phi=L^2/2, Beta=4, Dtau=0.1, U=5.25, h0=0, N_FL=2, Mz=F, Symm, Checkerboard, Nwrap=10, sequential submatrix, N_delay=64, Ltau=0, NSweep=1, CPU_MAX=0, one parameter set, `mpi_per_parameter_set` = ranks. Same seeds as Phase 2 (random.seed(1000+L)), so the first ranks' Green-function precision at L=16 agrees with Phase 2.
- Layout: one full node, T threads per rank, ranks = 48/T (Phase 2: 112/T). T = 1, 2, 4, 6, 8 -> 48, 24, 12, 8, 6 ranks. Pinning: Intel MPI (`I_MPI_PIN=1, I_MPI_PIN_DOMAIN=omp`, `OMP_PROC_BIND=close`) because `numactl` (used in Phase 2) is not installed on the compute nodes. Small deviation from Phase 2 pinning.
- Metric as Phase 2: seconds per sweep from the HDF5 bin write times (`jobs/analyse.py`, bin 1 discarded; t = compute gap + write time/10), node throughput = ranks x 3600 / t.
- Number of timed sweeps (differs from Phase 2 for the big cases, because the test queue has a 30 min limit): L16: 10; L24: 5; L32: 3; L36: 2; L40: 2 (Phase 2: 10, 10, 10, 10, 5). Errors in `results.csv` (s.e.m.) are therefore larger for L>=32.
- Not run, extrapolated (marked): L=40 with 1 and 2 threads per rank (Phase 1 would need > 30 min, Phase 2 only ran t1). Method: measured L=36 time x mean ratio L40/L36 of the measured t4/t6/t8 runs (1.944, 1.932, 1.961 -> 1.946). The beta = L series of the proposal was dropped.

## Results (measured unless marked)
### s/sweep, beta = 4 (Phase 1: 48 ranks x 1 thread ... 6 x 8; Phase 2: 112 x 1 ... 14 x 8)

| L | threads/rank | Phase 1 SNG1 [s] | Phase 2 CPU [s] | P1/P2 time | P1 node [sweeps/h] | P2 node [sweeps/h] | P1/P2 node throughput |
|---|---|---|---|---|---|---|---|
| 16 | 1 | 4.79 | 2.79 | 1.72 | 36039 | 144581 | 0.25 |
| 16 | 2 | 4.61 | 2.38 | 1.93 | 18752 | 84566 | 0.22 |
| 16 | 4 | 4.28 | 2.12 | 2.02 | 10097 | 47660 | 0.21 |
| 16 | 6 | 4.15 | 1.98 | 2.10 | 6932 | 32685 | 0.21 |
| 16 | 8 | 4.07 | 1.96 | 2.08 | 5308 | 25700 | 0.21 |
| 24 | 1 | 33.19 | 22.07 | 1.50 | 5206 | 18266 | 0.29 |
| 24 | 2 | 22.81 | 13.25 | 1.72 | 3787 | 15220 | 0.25 |
| 24 | 4 | 20.55 | 10.11 | 2.03 | 2103 | 9973 | 0.21 |
| 24 | 6 | 19.05 | 9.10 | 2.09 | 1511 | 7122 | 0.21 |
| 24 | 8 | 18.21 | 8.73 | 2.08 | 1186 | 5770 | 0.21 |
| 32 | 1 | 215.76 | 162.94 | 1.32 | 801 | 2475 | 0.32 |
| 32 | 2 | 129.82 | 95.70 | 1.36 | 666 | 2106 | 0.32 |
| 32 | 4 | 103.00 | 69.02 | 1.49 | 419 | 1460 | 0.29 |
| 32 | 6 | 97.14 | 54.43 | 1.78 | 296 | 1190 | 0.25 |
| 32 | 8 | 93.90 | 50.38 | 1.86 | 230 | 1000 | 0.23 |
| 36 | 1 | 277.30 | 233.30 | 1.19 | 623 | 1728 | 0.36 |
| 36 | 2 | 158.51 | 124.08 | 1.28 | 545 | 1625 | 0.34 |
| 36 | 4 | 116.06 | 77.81 | 1.49 | 372 | 1295 | 0.29 |
| 36 | 6 | 105.91 | 63.22 | 1.68 | 272 | 1025 | 0.27 |
| 36 | 8 | 100.00 | 55.44 | 1.80 | 216 | 909 | 0.24 |
| 40 | 1 | 539.63 (extrapolated) | 432.16 | 1.25 | 320 | 933 | 0.34 |
| 40 | 2 | 308.47 (extrapolated) | - | - | 280 | - | - |
| 40 | 4 | 225.66 | - | - | 191 | - | - |
| 40 | 6 | 204.67 | - | - | 141 | - | - |
| 40 | 8 | 196.12 | - | - | 110 | - | - |

### Best layout per L (node throughput)

| L | P1 best (threads) | P1 [sweeps/h] | P2 best (threads) | P2 [sweeps/h] | P2/P1 |
|---|---|---|---|---|---|
| 16 | 1 | 36039 | 1 | 144581 | 4.01 |
| 24 | 1 | 5206 | 1 | 18266 | 3.51 |
| 32 | 1 | 801 | 1 | 2475 | 3.09 |
| 36 | 1 | 623 | 1 | 1728 | 2.77 |
| 40 | 1 (extrapolated) | 320 | 1 | 933 | 2.91 |

Extrapolation: L=40 t1/t2 = measured L=36 t1/t2 x 1.946, the mean of the measured L40/L36 time ratios at 4, 6, 8 threads (1.944, 1.932, 1.961).

Reading: per core a Phase 1 core (Skylake) is 1.2-2.1x slower per sweep than a Phase 2 core (Sapphire Rapids), the gap being smallest for the memory-bound large-L, 1-thread layouts and largest for the many-thread layouts. A Phase 2 CPU node (112 cores) delivers about 2.8-4.0x the throughput of a Phase 1 node (48 cores) at best layout (1 thread per rank for all L), mostly the core count ratio 2.33 times a per-core factor of 1.2-1.7.

## Jobs (account pn73xu, partition test, 410c7b04)
| Job | Content | Nodes | Wall (limit 30 min) |
|---|---|---|---|
| 6387269 | L=16 t1,2,4,6,8 | 5 | ~7 min |
| 6387274 | L=24 | 5 | ~8 min |
| 6387474 | L=32 | 5 | ~19 min |
| 6387524 | L=36 | 5 | ~20 min |
| 6387199 | L=40 t4,6,8 | 3 | ~10 min |
| 6386789, 6386935 | build attempts, failed (no `make` on compute nodes) | 1 | seconds |
| 6387133/4/5/198 | first wave, failed after 0.4 s (rc=127: `numactl` not found); logs kept in `logs/`, results discarded | 5,5,5,5 | ~1 min each |
Charged: about 5-6 node-hours (5 nodes x 7+8+19+20 min + 3 x 10 min + failed jobs, under 1 node-h), well below the 20 node-hour cap. The test QOS limits me to 5 nodes in total and 3 submitted jobs, so the cases ran one job after another. The accounting database was unreachable (`sacctmgr`/`sacct` time out), so charged hours are estimated from the log timestamps (`logs/`).

## Files
`make_table.py` -> `table.md`, `jobs/` (build and run scripts as used), `logs/` (job logs, first-wave failures included).

Raw data (`results.csv`, `phase2_results_beta4.csv`): tag `archive/docs-raw-results`, path `docs/benchmarks/sng1/`.
