# P2.13 report: fast local updates on the GPU path

Branch `cm/dev/p2-13-submatrix` (from `fork/Code-modularity-GPU` ac4e7455 = bff09867 + docs). Plan: `P2_13_PLAN.md`
(profile of step 1, items 1-4). Manager's go (2026-12-01): items 1-3 in order, stop after an item whose timing falls short of
half its estimate; tV node throughput at bff09867 and after item 1 on the Max 1550.

Second go (2026-12-01, owner: "Speed up the t-V model!"): item 4, a native CUDA / SYCL kernel of the vertex-block loop; stop if
after the first working backend the per-vertex cost is not at least 2x lower than the P2.11 kernel.

**Status: ready** (CI green on d543f51e). Item 4 is built for CUDA and SYCL (GPU=host and HIP keep the OpenMP kernel; GPU=host also has a one-thread
host reference of the native kernel, opt-in). `k_vertices` per sweep 3.1-3.4x lower than the P2.11 kernel on the A30,
2.5x on the Max 1550 (one process); **tV GPU node vs CPU node (Max 1550, w4t3): 0.24 / 0.54 / 0.82 / 1.19 at L = 16 / 24 / 32 / 40
(bff09867: 0.16 / 0.40 / 0.72 / 1.07; so the GPU node beats the CPU node at L = 40 only, where it already did slightly); Kondo L = 24: 3.20 (bff09867: 2.58)**. Items 1-3 (OpenMP route) were stopped after
item 1 (sections 2-4: item 1 slower than P2.11 on both GPUs, reverted).

## 1. What is on the branch

| commit | content | state |
|---|---|---|
| f09a8f02 | `Prog/gpu_uprof_mod.F90` + hooks: update phase timers, `ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1` (debug allow-list) | kept |
| e71c8859 | `P2_13_PLAN.md` (profile, plan) | kept |
| e2d36030, c553fe3b | item 1: `k_vx2` (OpenMP, explicit block state) | reverted in 7fc7d7ac |
| 5e9eae18 .. 05672869 | item 4: native block kernel (four steps, section 1a) | kept |
| 98e270af | item 4: scatter / gather of the flush inside the native kernel | reverted in 02594982 (slower) |

Net code change against bff09867: the timers (off by default) and the native block kernel.

## 1a. Item 4: native CUDA / SYCL block kernel

### 1a.1 Structure (algorithm and backend separate, for the low-rank merge of P2.15)

| file | role |
|---|---|
| `Libraries/Modules/alf_vxb_body.h` | the algorithm, backend-neutral C++: one work-group per vertex block; block state G_SS, A, B (m x m) in shared memory, K in registers (16 elements per thread); the per-vertex data of the block (wrap matrices, sites, ratio scalars) staged in shared memory at the block start; per vertex: rows (E) of both wraps, barrier, columns (F), barrier, decision in every thread (Upgrade2's ratio from a parity-buffered copy of the wrapped G(P,P): a rejected vertex needs no further barrier), accepted: four vectors, barrier, rank-r update, barrier. The explicit-state algebra is item 1's (validated there). |
| `alf_vxb_cuda.cu` | CUDA launcher (nvcc of the NVHPC SDK, arch from ALF_GPU_CC), stream of the synchronous OpenMP regions (`acc_get_cuda_stream(acc_async_sync)`, as linalg_cuda_mod) |
| `alf_vxb_sycl.cpp` | SYCL launcher on the in-order OpenMP interop queue (`om_get_queue`), waited for; part of `libalfsb.so` |
| `alf_vxb_host.cpp` | one-thread host reference (GPU=host, `ALF_GPU_DEBUG=1 ALF_GPU_VXB_NAT=1`): runs the same body, checks the algorithm and indices on any machine and in CI |
| `Prog/gpu_vxblock_mod.F90` | `native_setup` (backend, block size: the largest multiple of 8 <= 64 whose state fits into shared memory: 48 on the A30, 40 on the Max 1550), `native_block` (device addresses taken once, as gpu_lowrank_mod's async block path), `vxb_block` calls it instead of `k_vertices` + `k_blkend`; gather, flush GEMMs and scatter unchanged |

Defaults: native on in CUDA and oneMKL builds; `ALF_GPU_VXB_NAT=0` (debug) keeps the OpenMP kernel; GPU=host and HIP use the
OpenMP kernel (the host reference only on request). The info file says which kernel ran ("GPU vertex blocks (P2.13): native
block kernel" / "OpenMP block kernel"). Results differ from the OpenMP kernel at rounding level (order of sums; rt ** N_SUN
by multiplication where the CPU uses ** dble(N_SUN)); same Markov chain in every timed run (acceptance equal to all digits).

### 1a.2 Steps and the 2x condition (A30, one process; `k_vertices` s per run, same binary, `ALF_GPU_VXB_NAT=0` = P2.11 kernel)

| case | P2.11 (OpenMP) | native v1 (5e9eae18) | + staging, integer power (d48f1064) | + unrolled loops, K in registers (05672869) |
|---|---|---|---|---|
| Kondo L = 16, 4 sweeps | 3.65 | 2.17 | 1.61 | **1.20 (3.0x)** |
| Kondo L = 24, 2 sweeps | 4.29 | 2.59 | 1.82 | **1.38 (3.1x)** |
| tV L = 16, 4 sweeps | 8.36 | 4.63 | 3.54 | **2.48 (3.4x)** |
| tV L = 24, 2 sweeps | 9.46 | 5.30 | 4.03 | **2.82 (3.4x)** |
| tV L = 32, 1 sweep | 8.74 | 5.06 | 3.68 | **2.75 (3.2x)** |

v1 was 1.7-1.8x (below the 2x condition); Nsight Compute showed a latency-bound kernel (8 warps per SM, 83 % of the cycles
without an eligible warp, 36 % of the stalls at barriers) and per-thread arrays in local memory; staging of the per-vertex data
and fixed-bound unrolled loops (0 bytes stack, 172 registers) brought it to 3.0-3.4x. More threads (512) did not help.
Native v1 with blocks of 32 instead of 48 sites: `k_vertices` -8 %, flush GEMMs +24 %, sweep equal (Kondo L = 24).

A30 sweeps (ALF CPU Time incl. start-up), same runs:

| case | P2.11 | native | speedup |
|---|---|---|---|
| Kondo L = 16 (4 sweeps) | 5.17 s | 2.69 s | 1.92x |
| Kondo L = 24 (2 sweeps) | 7.17 s | 4.28 s | 1.68x |
| tV L = 16 (4 sweeps) | 11.98 s | 6.10 s | 1.96x |
| tV L = 24 (2 sweeps) | 14.44 s | 7.73 s | 1.87x |
| tV L = 32 (1 sweep) | 21.10 s | 15.23 s | 1.39x |

### 1a.3 Max 1550 (SYCL)

One process per tile (3 threads, jobs 569297 staging version, 569306 final): tV L = 16 4 sweeps 9.77 s native vs 17.81 s OpenMP
(1.8x, staging version; final 11.0 s); Kondo L = 24 2 sweeps 8.62 s vs 12.94 s (1.5x; final 9.90 s); `k_vertices` Kondo L = 24
1.48 s/sweep (420 us per block of <= 40 sites) vs 3.70 s/sweep with the P2.11 kernel (1711 us per block of <= 64 sites): 2.5x.
The unrolled version is 10-15 % slower than the staging version for one process and equal at the production layout (next table);
node-to-node spread on this partition is up to 30 % (R&D results section 6), so the difference is not resolved.

**Node throughput** (sng2 harness, w4t3 = 4 processes x 3 threads per tile, 32 walkers per node, beta 4, Ltau 0, 8 bins; CPU node
values of `KONDO_TV_SPEEDUP_TABLE.md`, not re-measured; final build 05672869, jobs 569304 / 569305; bff09867 = jobs 569214, 569230,
569335):

| model | L | CPU node sweeps/h | bff09867: GPU s/sweep per walker, node sweeps/h, speedup | P2.13: s/sweep, sweeps/h, speedup |
|---|---|---|---|---|
| tV | 16 | 126097 | 5.84, 19718, 0.16 | 3.85, 29910, **0.24** |
| tV | 24 | 17302 | 16.68, 6905, 0.40 | 12.43, 9270, **0.54** |
| tV | 32 | 2575 | 61.82, 1863, 0.72 | 54.75, 2104, **0.82** |
| tV | 40 | 926 | 116.74, 987, 1.07 | 104.93, 1098, **1.19** |
| Kondo | 24 | 4020 | 11.16, 10321, 2.57 | 8.96, 12858, **3.20** |

Where the rest goes (4 processes on one tile, tV L = 24, `ALF_GPU_UPROF=1`, 1 sweep, per process; job 569306): sequential updates
28.4 s of 32.1 s: flush GEMMs 10.2, native kernel 8.1, scatter 7.1, gather 3.0. With 4 processes per tile the small gather /
scatter kernels and the three GEMMs per block dominate. Moving gather and scatter into the native kernel (98e270af) was slower on
both GPUs (one work-group copies N x m elements: A30 Kondo L = 24 239 -> 866 us per block; Max 1550 tV w4t3 L = 24 12.43 ->
14.09 s, L = 40 105 -> 124 s) and is reverted. Next levers: fewer flushes (larger blocks need more shared memory than the Max 1550
has; K in registers already freed m^2), a flush that batches the GEMMs of the 4 processes is not possible across processes;
several walkers per process with one launch for all (candidate b of the plan).

### 1a.4 Correctness

| machine, build | cases | result |
|---|---|---|
| Mac, GPU=host, host reference (`ALF_GPU_VXB_NAT=1`) | `kondo-vxb-nat`, `tV-vxb-nat`, `fault-upd-kondo-nat` + all vxb cases | PASSED: confout byte-identical to the CPU path, scaled diff <= 9.2e-13 (tol 3.8e-11 .. 7.3e-11), fault seen |
| A30, CUDA, text build (d48f1064) | `kondo\|tV` (incl. the new nat / omp cases) | PASSED: confout byte-identical, scaled diff <= 7.9e-13, faults seen |
| Max 1550, SYCL, serial text build (84d3f52c) | `kondo\|tV` | PASSED: confout byte-identical, scaled diff <= 2.4e-12, faults seen |
| A30, CUDA, text build of the tip (review fixes included) | `kondo\|tV` | PASSED, max scaled diff 3.5e-12 (run before the fixes) / PASSED after them |
| Max 1550, SYCL, serial text build of 05672869 (job 569334) | `kondo\|tV` | PASSED, max scaled diff 4.0e-12, nat / omp / fault cases OK (the later review fixes, zeroed decision buffer and the HIP case of gpu_e2e, not re-run there) |
| Mac, GPU=host, tip | full `gpu_e2e.py`; ctest | PASSED; ctest GPU=host 179/179, GPU=none 119/119 (clean build) |

GPU=none: no file compiled into a GPU=none build changed (the new sources are built only for ALF_GPU = host / nvidia / intel;
configure.sh changes only the nvidia branch); the bitwise check of build.md section 2 was not run. Not measured: H100, Ltau = 1,
N_walkers > 1 with the native kernel, GPU=amd (the native kernel is not built there; the OpenMP kernel stays).

CI (fork, canvas `cm/feat/p2-13-submatrix` d543f51e): Tests run 46773830776 and docs run 46773830756 green. The first two CI runs
failed in the GPU=nvidia build job only: the NVHPC 24.9 container has no nvcc. Since d543f51e a GPU=nvidia build without nvcc
links a stub (`alf_vxb_none.c`) and runs the OpenMP block kernel (info: "OpenMP block kernel (native kernel not built: no nvcc at
build time)"); with nvcc (nividia, SDK 26.11) nothing changes. The Makefile looks for the nvcc of the CUDA version in ALF_GPU_CC,
then the PATH, then the SDK's cuda/bin.

Canvas: `docs` (6c5f2e03, [skip ci]), `gpu: update phase timers` (998eb9c6), `vxb: native CUDA / SYCL kernel` (289e648e), `build: nvcc
lookup` (8f2b927a), `build: stub without nvcc` (d543f51e), this report commit; `git diff cm/dev/p2-13-submatrix cm/feat/p2-13-submatrix`
empty.

### 1a.5 Review

numerics-reviewer on 02594982 (= 05672869 code): algebra equivalent to k_vertices + k_blkend (wrap order, slot after accept /
reject, ratio, X, Tri, rank-r update, output layout), barriers and the parity buffer race-free, index arithmetic and shared-memory
layout correct, host / device ordering correct, OpenMP partition unchanged, GPU=none unchanged, timers inert when off. Required:
(1) run gpu_e2e on both GPUs at the final code (done, table above; `kondo-auto` uses the default block size, so the register
part of K beyond the first element is covered); (2) the new nat cases would fail on HIP builds (no native kernel) -> fixed in
gpu_e2e.py (expects the OpenMP line there). Nits applied: decision buffer zeroed at the block start, host reference built with
$(CXX) -fno-exceptions, the failing info line is printed. Nits left (recorded): nvcc arch from ALF_GPU_CC defaults to sm_80 when
the variable is not exported (PGI builds; PTX JIT on newer GPUs, cc70 unsupported); CUDA kernel faults surface at the next
library call; ALF_GPU_VXB_NAT values other than 0/1 are not checked; vrk is uploaded also when the OpenMP kernel runs;
rt ** N_SUN by multiplication and the corner order (E G) F instead of Operator_mod's `cf` order differ from the CPU path at
rounding level, so the byte-identical confout of the tests is empirical.

## 2. Item 1 (history): what was tried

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
path, timers off; job 569214); item 1 = build of c553fe3b (job 569215). Builds and runs under `$SCRATCH/P213`.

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

## 5. Tests of item 1 (history)

Run: Mac GPU=host `gpu_e2e.py` kondo|tV with item 1 (both versions, PASSED); branch tip (timers only) full `gpu_e2e.py`:
PASSED (all cases, GPU=host, 1 thread). Timers on vs off: confout identical (Mac Kondo L = 6), run time within 2 % on A30 and Max 1550 (one
noisy Max 1550 pair, section 1 of the plan).
Not run: ctest on melmac (the tip changes only GPU-only files: `Prog/gpu_*.F90` and the GPU branch of `Prog/Makefile`; no
file compiled into a GPU=none build changed, so GPU=none is unchanged by construction; bitwise check of build.md section 2
not run); numerics review (no numerical code is left on the tip); CI (only cm/dev pushed).

## 6. Machines, paths

- A30: nividia: source copy `ALF-p213`, binaries `ALF-p213.out` (c553fe3b) and `ALF-p213-base.out` (f09a8f02), runs `p213/runs*` in
  the work folder of the test account.
- Max 1550: `$SCRATCH/P213` (src_base = f09a8f02, src_i1b = c553fe3b; builds `build_{nompi,pp}_{base,i1b}`;
  `jobs/build_intel.sh` refuses any build directory outside that folder). Earlier attempts in
  the project WORK folder `P213_2026-12-01` (step-1 profile, job 569192; cancelled builds there: `build_nompi_i1`,
  `build_pp`, `build_pp_i1` may be half-copied, nothing uses them). No existing build directory was touched.
- Incident: on 2026-12-01 evening the WORK file system needed 10-12 s per file create (a 17 MB tar did not unpack in 20 min);
  SCRATCH was fast. The jump host wtpp004 refused ssh for ~10 min around 19:30.
