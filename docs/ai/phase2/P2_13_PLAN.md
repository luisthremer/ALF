# P2.13 plan: fast local updates on the GPU path (measured profile, then items cheapest first)

Branch `cm/dev/p2-13-submatrix` from `fork/Code-modularity-GPU` ac4e7455 (= bff09867 + docs). Status: step 1 (measure) done,
step 2 (this plan) waits for the manager's go. Nothing below step 1 is built yet.

## 1. How it was measured

- New opt-in timers (commit f09a8f02, `Prog/gpu_uprof_mod.F90`): `ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1` times the hopping/place
  wraps, the sequential update range of every WRAPGRUP/WRAPGRDO, the phases of the vertex-block pass (P2.11) and the
  submatrix block begin/end. Device phases end with `la_device_sync`; host phases are not synchronised. Off by default:
  no sync, no result change (Mac GPU=host Kondo L = 6: confout identical with and without).
  Timers on vs off changed the run time by < 2 % in every case below except Hubbard L = 24 on the Max 1550 (4.82 vs 5.25 s,
  the timed run faster: run-to-run noise).
- Inputs: `mk.py` of `docs/benchmarks/sng2` (as P2.11): Hubbard = pi flux, U 5.25, N_FL 2, Mz F, Symm T; Kondo = Bilayer_square,
  N_SUN 2, N_FL 1, Uf 1, JK 2; beta 4, Dtau 0.1, Ltau 0, Nwrap 10, N_delay 64, `Sequential_scheme = "auto"`, device
  observables every slice, 1 bin, 2-4 sweeps, HDF5 builds, one process.
- A30: nividia, nvhpc 26.11, PGI MPI HDF5 GPU=nvidia build of f09a8f02, 1 thread, plus nsys for one run per model.
- Max 1550: SuperMUC-NG Ph. 2 test queue, IntelLLVM noMPI GPU=intel HDF5 build of f09a8f02 (job 569191), one tile, 3 threads,
  production env (`ALFSH_ASYNCBLK=1 BLKFUSE=5 BLKPF=1`, ...; script `jobs/prof.sh` of the P2.13 work folder), job 569192;
  also 4 processes on one tile (the production layout, 4 chains per tile).
- "s/sweep" = ALF CPU Time / sweeps. It includes start-up (~0.1-0.5 s), so the shares of the update are lower bounds.

## 2. Where the update time goes

### 2.1 A30, one process

| case | s/sweep | update s/sweep (share) | inside the update, per sweep |
|---|---|---|---|
| Hubbard L = 24 | 0.75 | 0.29 (39 %) | 720 blocks of 64 vertices; per block: gather + D->H wait 99 us, host Metropolis ~104 us, block end (scale kernel, upload, 2 flush ZGEMMs per flavour) 202 us. nsys: flush ZGEMMs on the device only ~40 ms/sweep, blk_scale 15 ms: **host round trips, launch and sync latency, not GPU work** (21512 cuStreamSynchronize in 2 sweeps) |
| Hubbard L = 32 | 1.89 | 0.64 (34 %) | 1280 blocks/sweep: gather 99 us, host ~105 us, block end 298 us |
| Kondo L = 16 | 1.27 | 1.07 (84 %) | `k_vertices` 0.91 s (953 us per block), flush GEMMs 0.06, rest 0.1 |
| Kondo L = 24 | 3.54 | 2.73 (77 %) | `k_vertices` 2.13 s (984 us per block, ~23 us per vertex), flush GEMMs 0.36, gather/blkend/scatter 0.21 |

Kondo L = 24 on the A30, `k_vertices` (1 sweep each):

| variant | k_vertices s/sweep | us per block |
|---|---|---|
| default (blocks of <= 64 sites) | 2.13 | 984 |
| `ALF_GPU_VXB_DBG=2` (decision skipped, results wrong) | 1.57 | 729 |
| blocks of 32 sites | 1.84 | 426 |
| blocks of 24 sites | 1.95 | 338 |
| blocks of 16 sites | 2.07 | 239 |

So the time per vertex is about the same (~20 us) whatever the block size and the number of pending columns:
it is fixed latency per vertex (barriers of the one-team OpenMP kernel, the single-thread decision, dependent
global loads of the team state), not the O(m k) arithmetic. Smaller blocks only add flushes (GEMMs 0.36 -> 0.81 s).

### 2.2 Max 1550, one process per tile (3 threads)

| case | s/sweep | update s/sweep (share) | inside the update, per sweep |
|---|---|---|---|
| Hubbard L = 24 | 1.20-1.31 | 0.19 (15 %) | 720 blocks: blk_begin (wait for the previous flush and the gather) 144 us, host ~73 us, submission 50 us (async path + prefetch already hide part of it) |
| Hubbard L = 32 | 3.17 | 0.37 (12 %) | 1280 blocks: blk_begin 157 us, submission 53 us |
| Kondo L = 16 | 2.44 | 1.87 (77 %) | `k_vertices` 1.65 s (1723 us per block, ~40 us per vertex), flush GEMMs 0.11 |
| Kondo L = 24 | 6.47 | 4.30 (66 %) | `k_vertices` 3.70 s (1711 us per block), flush GEMMs 0.36, gather/blkend/scatter 0.22 |

### 2.3 Max 1550, four processes on one tile (production layout), per process

| case | s/sweep (incl. start-up) | update s/sweep | inside |
|---|---|---|---|
| Hubbard L = 24 (2 sweeps) | 4.6 | 1.42 (31 %) | blk_begin 1583 us per block (waiting for the device shared by 4 processes), submission 61 us |
| Kondo L = 24 (1 sweep) | 24.5 | 18.9 (77 %) | k_vertices 5.7 s (2.65 ms/block), but gather 1.65, blkend 4.0, flush GEMMs 4.3, scatter 3.1 s: under sharing every small per-block kernel costs 0.8-2 ms (one tile is time-sliced between the 4 processes) |

**Summary.** Kondo: the update is 66-84 % of a sweep on both GPUs; one-process time is dominated by the per-vertex latency of
`k_vertices` (A30 ~23 us, Max 1550 ~40 us per vertex); with 4 processes per tile the number of small kernels per block
(gather, blkend, 3 GEMMs, scatter) costs as much again. Hubbard: 12-15 % of a sweep on the Max 1550 alone, 31 % with
4 processes per tile, 34-39 % on the A30; the cost is the host round trip per block of 64 vertices (D->H wait, host steps,
5-8 submissions), the GPU work of the update is small.

## 3. Plan (cheapest first; gains are estimates from section 2)

| # | item | models | what | expected gain | effort |
|---|---|---|---|---|---|
| 1 | **Leaner block kernel** (P2.11 candidates a + c in OpenMP) | Kondo, tV | keep the block state explicit (G_SS, A, B, K updated in place by the rank-r accept, O(m^2 r) fully parallel) instead of pending columns: no k-loops, no NS partial sums, no `k_blkend`; fuse the wrap after vertex v with the wrap before v + 1 (one phase); every thread computes the r x r decision itself (no single-thread step, no barrier after it). Barriers per vertex 4 -> 2 | `k_vertices` -40 to -60 % (measured: no decision alone -26 %); Kondo L = 24 sweep A30 3.5 -> ~2.5 s, Max 1550 6.5 -> ~4.5 s (1.3-1.4x) | 1-2 days |
| 2 | **Fewer launches per block** | Kondo, tV | after item 1: gather of block b + 1 in the scatter kernel of block b; the 3 flush GEMMs as 2 (TC and BR in one GEMM on stacked operands) | 4 processes/tile: per-block small kernels 0.8-2 ms each -> ~-30 % of the update there; one process: ~5 % | 1 day |
| 3 | **Hubbard on the device block kernel** (submatrix analogue) | Hubbard (diagonal rank-1 vertices, N_FL 2) | run the diagonal vertices through the item-1 kernel (rank 1, diagonal wraps, both flavours in one launch): whole block on the device, no host round trip per block; proposals/draws in ALF's order up front (valid: Hubbard has S0 = 1 and flip depends only on the own field; same gate as P2.11) | A30 Hubbard update 0.29 -> ~0.08 s/sweep (sweep 0.75 -> ~0.55 s, ~1.35x); Max 1550 4/tile: the 1.6 ms waits per block go, if item 2 keeps the launch count low; 1 process/tile <= 10 % | 2 days (N_FL = 2 path of the kernel is untested) |
| 4 | **Native CUDA / SYCL block kernel** (candidate d) | Kondo, tV, Hubbard | only if 1-3 leave the per-vertex time above ~5 us: block loop in shared memory / SLM with __syncthreads | per vertex ~20-40 us -> ~2-5 us; Kondo sweep ~2x | 3-5 days, two (three with HIP) backends to keep |
| - | not planned now: several walkers per launch (candidate b) | small L | production uses processes per tile, not walkers; revisit after 1-3 | | |

Every item: GPU path vs `ALF_GPU_DISABLE=1` with `gpu_e2e.py` (`kondo|tV`, plus a new Hubbard block case for item 3) on
melmac GPU=host, A30 and Max 1550; GPU=none bitwise unchanged (the changed files are GPU-only); a timing per item on both
GPUs against f09a8f02 with the timers off (same binary path as bff09867). Items 1-3 change the summation order of the
device update: results agree with the CPU path within `GPU_TOLERANCE_RULE.md`, not bitwise with the P2.11 device path.
Numerics review on the final diff.

**Ask:** go for items 1-3 in this order (stop and report after each one's timing if it falls short of half the estimate);
item 4 only after a separate go with the item 1-3 numbers.
