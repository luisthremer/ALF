# P2.13 report: fast local updates on the GPU path

Branch `cm/dev/p2-13-submatrix` (from `fork/Code-modularity-GPU` ac4e7455 = bff09867 + docs). Plan: `P2_13_PLAN.md`
(profile of step 1, items 1-4). Manager's go (2026-12-01): items 1-3 in order, stop after an item whose timing falls short of
half its estimate; tV node throughput at bff09867 and after item 1 on the Max 1550.

**Status: partial. Item 1 was built, is correct, and is slower than the P2.11 kernel on both GPUs, so the work stopped
after item 1 (rule of the go). Items 2 and 3 were not started.** The branch tip keeps the update timers (f09a8f02) and the
docs; the item-1 kernel is reverted (7fc7d7ac) and stays in the history (e2d36030, c553fe3b).

## 1. What is on the branch

| commit | content | state |
|---|---|---|
| f09a8f02 | `Prog/gpu_uprof_mod.F90` + hooks: update phase timers, `ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1` (debug allow-list) | kept |
| e71c8859 | `P2_13_PLAN.md` (profile, plan) | kept |
| e2d36030, c553fe3b | item 1: `k_vx2`, block kernel with explicit block state (`ALF_GPU_VXB_K=1` selected the P2.11 kernel) | reverted in 7fc7d7ac |
| this commit | this report | |

Net code change against bff09867: only the timers (off by default; no synchronisation, no result change when off).

## 2. Item 1: what was tried

P2.11 kernel (`k_vertices` + `k_blkend`): delayed form inside the block (pending columns X, Y, AP, BP), up to 4 barriers per
vertex plus a single-thread decision. Item 1 (`k_vx2`):

- the block state G_SS, A, B, K kept explicitly, updated in place by the rank-r accept (O(m^2 r), fully parallel); no k-loops,
  no partial sums of the decision block, no `k_blkend`;
- the wrap after vertex v - 1 and the wrap before v in one phase; version 1 (e2d36030) with one thread for the corner,
  version 2 (c553fe3b) rows (E) then columns (F) in two parallel sub-phases (E and F commute), no serial step;
- the decision in every thread from a parity-buffered copy of the wrapped G(P,P), so a rejected vertex needs one barrier
  (version 2: two), an accepted one three (four).

Correctness: Mac GPU=host `gpu_e2e.py --only 'kondo|tV'` PASSED for both versions (confout byte-identical to the CPU path,
max scaled difference 2.4e-12 Kondo / 2.5e-13 tV against tol 7.3e-11 / 3.8e-11; `fault-upd-kondo-vxb` and the other faults
seen). A30 and Max 1550: acceptance equal to the P2.11 kernel to all printed digits in every timed run.

## 3. Item 1: timings (estimate was `k_vertices` -40 to -60 %, sweep 1.3-1.4x)

### 3.1 A30 (nividia, nvhpc 26.11, one process, 1 thread), ALF CPU Time incl. start-up

| case | P2.11 kernel, 64 sites | P2.11 kernel, 32 sites | item 1 (v2), 64 | item 1 (v2), 32 |
|---|---|---|---|---|
| Kondo L = 24, 2 sweeps | 7.07 s | **6.91 s** | 8.16 s | 7.28 s |
| tV L = 16, 4 sweeps | 11.82 s | **10.86 s** | 12.81 s | 11.14 s |
| tV L = 24, 2 sweeps | 14.21 s | **13.14 s** | 15.33 s | 13.41 s |

`k_vertices` per block, Kondo L = 16, 1 sweep (960 blocks), `ALF_GPU_UPROF=1`:

| kernel | us per block |
|---|---|
| P2.11 | 972 |
| item 1 v1 (serial corner) | 1752 |
| item 1 v2 | 1238 |
| v2 without wraps (`ALF_GPU_VXB_DBG=1`, results wrong) | 905 |
| v2 without the accept update (DBG=4) | 777 |
| v2 without both (DBG=5) | 419 |

So per vertex (~43 per block) in v2: wraps ~8 us, accept update ~11 us on average (~27 us per accepted vertex), and ~10 us
remain with neither (decision, the decision-block copy, two barriers, loop bookkeeping). The O(m^2) in-place update of four
m x m matrices costs more than the O(m k) pending-column work it replaces: the kernel runs on one SM (one team), so 4 x 64 x 64
complex read-modify-writes per accept are bound by that SM's memory path, and more threads (512) did not help (1778 vs 1752 us
in v1). The fixed cost per vertex of an OpenMP one-team kernel (global-memory latency of every phase, barriers) is ~10 us
even when wraps and updates are switched off.

### 3.2 Max 1550 (SuperMUC-NG Ph. 2, one tile, 3 threads, job 569213), ALF CPU Time incl. start-up

| case | P2.11 kernel, 64 | P2.11 kernel, 32 | item 1 (v2), 64 | item 1 (v2), 32 |
|---|---|---|---|---|
| Kondo L = 16, 4 sweeps | 9.11 s | | 13.24 s | |
| Kondo L = 24, 2 sweeps | 12.40 s | **11.42 s** | 16.45 s | 13.74 s |
| Kondo L = 24, 4 processes on the tile, 1 sweep, per process | 23.7-23.9 s | | 30.9-31.0 s | |

`k_vertices` Kondo L = 24: item 1 2534 us per block, P2.11 1711 us (job 569192).

### 3.3 tV node throughput, Max 1550 GPU node (w4t3, 32 walkers) vs CPU node (sng2 harness, beta 4, Ltau 0, 8 bins)

CPU node values: `docs/benchmarks/sng2/KONDO_TV_SPEEDUP_TABLE.md` (not re-measured). bff09867 = build of f09a8f02 (same code
path, timers off; job 569214); item 1 = build of c553fe3b (job 569215). Builds and runs under `/hppfs/scratch/0C/di38zuw/P213`.

| L | CPU node sweeps/h | bff09867: GPU s/sweep per walker, node sweeps/h, speedup | item 1: s/sweep, sweeps/h, speedup |
|---|---|---|---|
| 16 | 126097 | 5.84, 19718, **0.16** | 7.15, 16120, 0.13 |
| 24 | 17302 | 16.68, 6905, **0.40** | 19.83, 5808, 0.34 |
| 32 | 2575 | 61.82, 1863, **0.72** | 66.84, 1724, 0.67 |
| 40 | 926 | not run | not run |

Before P2.11 (Block 1 of the table): 0.03 / 0.08 / 0.27. P2.11 alone thus gave tV 5x (L = 16, 24) and 2.7x (L = 32); tV is still
slower on the GPU node than on the CPU node up to L = 32.

### 3.4 Blocks of 32 sites at the production layout (P2.11 kernel, `ALF_GPU_DEBUG=1 ALF_GPU_VXB_M=32`, job 569229; default 64: jobs 569214, 569230)

| case (w4t3, GPU s/sweep per walker) | 64 sites | 32 sites |
|---|---|---|
| Kondo L = 24 | 11.16 (10321 sweeps/h; P2.11 report: 11.12) | 11.28 (10216) |
| tV L = 16 | 5.84 | 5.90 |
| tV L = 24 | 16.68 | 16.92 |

With 4 processes per tile the one-process gain of 32-site blocks (sections 3.1, 3.2) is gone (within 1-2 %, slightly slower).

## 4. Verdict and what would decide the next step

- Item 1 is slower than the P2.11 kernel on both GPUs (A30 Kondo L = 24 +15 %, Max 1550 +33 %; tV node throughput -15 %):
  far below half its estimate. Stopped as agreed; items 2 and 3 not started.
- Inside an OpenMP one-team kernel neither fewer barriers nor less arithmetic per vertex pays: the cost per vertex is latency
  (~10 us fixed on the A30 even with wraps and updates switched off) and the single SM's memory path. Item 3 (Hubbard on
  the same kernel) would inherit that cost, so its estimate no longer holds either.
- Cheap finding outside the plan: the P2.11 kernel with blocks of 32 sites instead of 64 (`ALF_GPU_VXB_M=32`, today a debug
  variable) is 2-8 % faster on the A30 and 8 % on the Max 1550 for one process, but not at the production layout of 4
  processes per tile (section 3.4). No default change proposed.
- The lever that remains is item 4 (native CUDA / SYCL kernel of the block loop: shared memory / SLM for the block state,
  __syncthreads-class barriers). Needs the manager's separate go; the measured fixed cost (~10-20 us per vertex in OpenMP)
  is the number a native kernel has to beat.

## 5. Tests run and not run

Run: Mac GPU=host `gpu_e2e.py` kondo|tV with item 1 (both versions, PASSED); branch tip (timers only) full `gpu_e2e.py`:
PASSED (all cases, GPU=host, 1 thread). Timers on vs off: confout identical (Mac Kondo L = 6), run time within 2 % on A30 and Max 1550 (one
noisy Max 1550 pair, section 1 of the plan).
Not run: ctest on melmac (the tip changes only GPU-only files: `Prog/gpu_*.F90` and the GPU branch of `Prog/Makefile`; no
file compiled into a GPU=none build changed, so GPU=none is unchanged by construction; bitwise check of build.md section 2
not run); numerics review (no numerical code is left on the tip); CI (only cm/dev pushed).

## 6. Machines, paths

- A30: nividia `~/alf-gpu/src/ALF-p213` (source), `~/alf-gpu/bin/ALF-p213.out` (c553fe3b), `ALF-p213-base.out` (f09a8f02),
  runs `~/alf-gpu/p213/runs*`.
- Max 1550: `/hppfs/scratch/0C/di38zuw/P213` (src_base = f09a8f02, src_i1b = c553fe3b; builds `build_{nompi,pp}_{base,i1b}`;
  `jobs/build_intel.sh` refuses any build directory outside that folder). Earlier attempts in
  `/hppfs/work/pn73xu/di38zuw/P213_2026-12-01` (step-1 profile, job 569192; cancelled builds there: `build_nompi_i1`,
  `build_pp`, `build_pp_i1` may be half-copied, nothing uses them). No existing build directory was touched.
- Incident: on 2026-12-01 evening the WORK file system needed 10-12 s per file create (a 17 MB tar did not unpack in 20 min);
  SCRATCH was fast. The jump host wtpp004 refused ssh for ~10 min around 19:30.
