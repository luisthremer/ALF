> Archived copy (#200, 2026-12-11) of docs/ai/phase2/CHOLQR3_RD.md from tag archive/production-QCF-pinning-cholqr3, commit 758face36022b78272a015998e1796492ac1483c, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# CholeskyQR on the Intel Max 1550: device pivot, device Cholesky, shifted CholeskyQR3 (R&D)

Branch `production-QCF-pinning-cholqr3` (from `production-QCF-pinning-cholqr` 8e09efd9). R&D only, not for master.
Date 2026-12-01. Written by Claude, numbers from the runs listed below.

## Result in short

- Only at Nwrap 10 is the CholeskyQR faster: CholeskyQR2 30.6 vs QR 33.5 s/sweep/chain (-9 %). From Nwrap 20 on, QR,
  CholeskyQR2 and CholeskyQR3 are within about 1 s/sweep/chain of each other (scatter of the 8 chains about ±1.5 s);
  CholeskyQR3 is never faster than CholeskyQR2 (third pass). The device pivot (step 1) is inside these CholeskyQR2 numbers;
  its share is too small to see.
- Why: the decompose is not the bottleneck any more. The CholeskyQR cuts the decompose from 62 ms to 25-40 ms per call, but
  the CGR gets 10-20 ms per call slower, because without reflectors its phase must come from an LU (`cgr_mode 1`). The whole
  stabilisation (slice wraps + decompose + CGR) is 4-9 s of the 18-24 s per sweep; the rest (~15 s) is the G wraps, the
  submatrix updates and the measurements.
- Shifted CholeskyQR3 removes the Cholesky failures at large Nwrap (L=28 Nwrap 56: 0 of 960; CholeskyQR2: 99 of 100 in the main
  session's run), but it cannot raise the usable Nwrap: the Precision Green at large Nwrap is set by the wrap itself, and the
  QR gives the same values (Mac L=16 Nwrap 80: QR 3.5e-4, CholeskyQR3 5.7e-4; L=28 Nwrap 40: QR 1.9e-8, CholeskyQR3 1.1e-8,
  CholeskyQR2 4.9e-9 after 6 sweeps from a random start; Nwrap 56: 1.3e-6).
- The device blocked Cholesky (`ALFRD_DEVPOTRF=1`) is correct on the Mac host path but **wrong on the Max 1550** in commit
  30cd9655 (residual 1e-2..0.2). oneMKL's potrf takes only 3.0/4.2/5.7 ms at N = 576/784/1024 now (the 5.7 ms in the task was
  for N = 1024), and the device version is not faster even when wrong (3.1/4.5/5.8 ms at block 64). See section 3.

## Commits

| Commit | Content |
|---|---|
| 203a83bc | Step 1: pivot sorted on the device (rank by counting, ties by index = la_zqrpp order; inversion parity for the sign; NaN flag). No norms D->H, no permutation H->D; two reduction scalars come back. |
| 30cd9655 | Step 2: `dev_potrf`, blocked right-looking Cholesky (`ALFRD_DEVPOTRF=1`, `ALFRD_POTRF_NB`, bench `ALFRD_POTRF_BENCH=1`). |
| 0e9b67e6 | Step 3: shifted CholeskyQR3 (`ALFRD_CHOLQR=3`), shift s = 11 (n^2 + n(n+1)) u trace(M^H M). |
| c986cd15 | Part timers `ALFRD_PROF=1` (wrap slices, decompose, CGR). |
| 63df52fb | `ALFRD_DEVPOTRF=1` ignored in oneMKL builds (wrong on the Max 1550); CholeskyQR3 shift as two plain kernels (no in-kernel barrier). |

## 1. Correctness

Same seeds as the QR path, jakob_params (beta = L, N_Phi = L^2/2, U = 5.25, h0 = 1, N_FL = 2, Mz = .F., submatrix,
N_delay 32), 10 sweeps (NSweep 2 x NBin 5). Configurations compared byte for byte (Mac: `confout_0`; Max 1550 HDF5 build:
`h5diff -q confout_0.h5`).

### Mac, GPU=host (OMP_NUM_THREADS=1)

| Run | L=8 Nwrap 10 | L=8 Nwrap 20 | L=16 Nwrap 10 | L=16 Nwrap 20 |
|---|---|---|---|---|
| QR (reference) | PG 1.5e-12 | 1.1e-11 | 3.0e-11 | 2.1e-10 |
| CholeskyQR2 + device pivot (203a83bc) | identical, 1.9e-12 | identical, 1.2e-11 | identical, 3.0e-11 | identical, 1.8e-10 |
| CholeskyQR2 + dev_potrf (30cd9655) | identical, 1.5e-12 | identical, 1.3e-11 | identical, 2.9e-11 | identical, 1.4e-10 |
| CholeskyQR3 (0e9b67e6) | identical, 1.5e-12 | identical, 1.2e-11 | identical, 3.2e-11 | identical, 1.5e-10 |
| CholeskyQR3 + dev_potrf | | | identical, 2.9e-11 | identical, 1.6e-10 |

PG = Precision Green max. Cholesky failures 0 in all. The device pivot was also checked against the host sort and the host
`Pivot_phase` on all 320 calls at L=8 (temporary check, not committed): same permutation, order and sign.

Large Nwrap, Mac L=16 beta=16 (confout identical to QR in all):

| Nwrap | QR PG | CholeskyQR2 PG, failures | CholeskyQR3 PG, failures |
|---|---|---|---|
| 40 | 1.8e-8 | 4.4e-8, 0/160 | 5.8e-8, 0/160 |
| 80 | 3.5e-4 | 3.5e-4, 80/80 (all fell back to QR) | 5.7e-4, 0/80 |

### Max 1550 (job 569021, binary c986cd15)

| Run | L=8 Nwrap 10 | L=8 Nwrap 20 | L=16 Nwrap 10 | L=16 Nwrap 20 |
|---|---|---|---|---|
| QR | PG 6.9e-13 | 4.9e-12 | 2.6e-11 | 7.9e-11 |
| CholeskyQR2 | identical, 1.1e-12 | identical, 5.9e-12 | identical, 1.9e-11 | identical, 8.1e-11 |
| CholeskyQR3 | identical, 1.5e-12 | identical, 4.8e-12 | identical, 1.0e-11 | identical, 1.7e-10 |
| CholeskyQR3 + dev_potrf | aborted: G difference 11.8 (wrong Cholesky) | aborted | aborted | aborted |

Cholesky failures 0 in all CholeskyQR runs that finished.

## 2. Speed, L=28 on SuperMUC-NG Phase 2

jakob_params (beta 28, N_Phi 392, U 5.25, h0 1, N_FL 2, Mz .F., Symm/Checkerboard .T., submatrix, N_delay 64, Ltau 0), HDF5,
4 chains per tile with `ZEX_NUMBER_OF_CCS=4`, 3 OpenMP threads, 2 tiles (8 chains) per setting, 4 settings per node,
6 sweeps from a random start (NSweep 1, NBin 6; s/sweep from the data.h5 mtimes, first bin excluded), `ALFRD_PROF=1`.
Job 569021 (Nwrap 20/30/40/56) and 569022 (Nwrap 10, on a different node).
**Caveat:** both jobs ran under the first version of the shared bundle runner, whose step saw only socket 0
(56 cores for 32 chains). Settings on the same node share that, so the columns of one row are comparable; the absolute values
are not comparable with the main session's 1-node jobs (there: QR Nwrap 10/20/30 = 26.9/21.5/19.6).

s/sweep/chain (Precision Green max over 8 chains):

| Nwrap | QR | CholeskyQR2 (device pivot) | CholeskyQR3 |
|---|---|---|---|
| 10 | 33.5 (5.9e-11) | 30.6 (3.4e-11) | 34.0 (3.1e-11) |
| 20 | 23.2 (1.4e-10) | 23.6 (8.1e-11) | 24.0 (1.1e-10) |
| 30 | 21.7 (1.7e-9) | 21.4 (8.8e-10) | 22.7 (7.8e-10) |
| 40 | 20.0 (1.9e-8) | 19.9 (4.9e-9) | 20.8 (1.1e-8) |
| 56 | | | 18.1 (1.3e-6), 0/960 failed |
| 56 (569068, 63df52fb, fixed runner: 3 settings, full node) | 16.9 (8.5e-7) | 17.9 (8.5e-7), 119/120 failed per chain | 16.7 (1.3e-6), 0/120 failed |

Limit 1e-8: Nwrap 40 is at the edge already after 6 sweeps (QR above, CholeskyQR3 at, CholeskyQR2 below); Nwrap 56 fails
for every method. The dev_potrf column is missing: it aborted (section 1).

### Where the time goes (per sweep per chain, ALFRD_PROF=1, mean of 8 chains, 6 sweeps incl. the first)

| Setting | wrap slices | decompose (per call) | CGR (per call) | stabilisation total | rest of the sweep |
|---|---|---|---|---|---|
| QR Nwrap 10 | 1.49 | 7.31 (65 ms) | 7.62 (68 ms) | 16.4 | ~17 |
| CholQR2 Nwrap 10 | 1.60 | 2.51 (22 ms) | 9.53 (85 ms) | 13.6 | ~17 |
| CholQR3 Nwrap 10 | 1.59 | 3.62 (32 ms) | 9.63 (86 ms) | 14.8 | ~19 |
| QR Nwrap 20 | 1.68 | 3.45 (62 ms) | 3.55 (63 ms) | 8.7 | ~14.5 |
| CholQR2 Nwrap 20 | 1.72 | 1.42 (25 ms) | 4.35 (78 ms) | 7.5 | ~16 |
| CholQR3 Nwrap 20 | 1.75 | 2.03 (36 ms) | 4.14 (74 ms) | 7.9 | ~16 |
| QR Nwrap 40 | 1.83 | 1.77 (63 ms) | 1.79 (64 ms) | 5.4 | ~14.6 |
| CholQR2 Nwrap 40 | 1.79 | 0.82 (29 ms) | 2.37 (85 ms) | 5.0 | ~14.9 |
| CholQR3 Nwrap 40 | 1.84 | 1.12 (40 ms) | 2.10 (75 ms) | 5.1 | ~15.7 |
| CholQR3 Nwrap 56 | 1.92 | 0.81 (40 ms) | 1.29 (65 ms) | 4.0 | ~14 |

("rest" = s/sweep minus the stabilisation total; G wraps per slice, submatrix updates, measurements. With 4 chains per tile
all times include waiting for the other chains on the tile.)

Reading: the CholeskyQR saves 25-35 ms per decompose, and the LU phase of the CGR (`cgr_mode 1`) costs 10-20 ms of that back.
Even a free decompose would save at most 1.8/3.5/7.3 s of 20/23/33.5 s per sweep (QR, Nwrap 40/20/10). The 15 s floor is outside the
stabilisation.

## 3. dev_potrf (step 2)

Bench `ALFRD_POTRF_BENCH=1` (W = M^H M, M random, columns scaled by 10^(-e (j-1)/(N-1)); time per factorisation, mean of 10):

| N | oneMKL potrf [ms] | dev_potrf nb 32 / 64 / 128 [ms] | residual oneMKL | residual dev (c986cd15, GPU) |
|---|---|---|---|---|
| 576 | 3.0 | 3.6 / 3.1 / 3.2 | 7e-16 | 6.6e-2 .. 2.5e-1 (wrong) |
| 784 | 4.2 | 5.1 / 4.5 / 4.6 | 8e-16 | 5.3e-2 .. 1.6e-1 (wrong) |
| 1024 | 5.7 | 6.6 / 5.8 / 5.9 | 8e-16 | 4.1e-2 .. 1.3e-1 (wrong) |

On the Mac host path the same code gives residuals 4e-16..8e-16 and |R_dev - R_mkl| <= 2.3e-13 (blocked and single block).
Likely cause on the GPU: ifx spreads `!$omp target parallel` over more than one work-group, and the barriers of the
diagonal-block kernel do not span work-groups. Fix attempt `num_threads(256)` (job 569054, not committed): still wrong, also
with one block (nb 2048, no TRSM/GEMM at all): residual 0.96-1.0 (e = 0), 1.9e-2 (e = 6). So ifx 2025.3 does not keep the
`single`/`do` barriers of a `target parallel` region on this device. With block 64 dev_potrf then took 2.9/4.2/5.3 ms vs
oneMKL 2.9/4.2/5.5 ms. At L=28 Nwrap 10 the CholeskyQR3 + dev_potrf chains (569022) did not abort but ran at 77.9 s/sweep with
Precision Green NaN. Commit 63df52fb ignores `ALFRD_DEVPOTRF=1` in oneMKL builds (info line); the code stays for the host path.
`k_cqr_shift` had the same pattern (trace reduction and diagonal shift in one `target parallel`); it is now two plain kernels
(job 569068, binary 63df52fb: L=8/16 Nwrap 10/20 configurations identical to the QR runs of 569021, 0 Cholesky failures;
L=28 Nwrap 56 below).

Speed conclusion either way: per diagonal block the kernel launches and the ZTRSM/ZGEMM calls cost about as much as oneMKL's
whole potrf, and three potrf per decompose are ~12 ms of a 40 ms CholeskyQR3 decompose. Not worth pursuing.

## 4. What would help instead (not done here)

- The ~15 s per sweep outside the stabilisation (G wraps per slice, submatrix updates, measurements) is the target.
- CholeskyQR without the LU in the CGR: the phase of det(Q) is needed; with explicit Q it is not known from reflectors.
  Saves at most 10-20 ms per CGR call (0.3-0.6 s/sweep), only worth it together with something else.
- Nwrap > 40 needs a better wrap (the precision limit is the wrap itself), not a better decomposition.

## Not done / not checked

- Thermalised precision at Nwrap 30-40 (here only 6 sweeps from a random start; the main session saw growth with sweeps).
- U = 8 at large Nwrap.
- dev_potrf at L=28 (aborted before the fix).
