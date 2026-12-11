> Archived copy (#200, 2026-12-11) of docs/ai/phase2/TV_BATCH_PROTO.md from tag archive/rd/tv-max-speed, commit 7e42754b63d6e9263a7dab860c65708f00d31ea7, commit date 2026-12-02. Read-only record; the code it describes is not in the tip unless stated.

# P2.16 (R&D): batching walkers for the t-V vertex update on the GPU

Branch `rd/tv-walker-batch` (from `fork/Code-modularity-GPU` ede8f1fa). R&D only, nothing goes to the lines. Code: `rd/tv_batch/`,
raw logs: `rd/tv_batch/results/`.

## Verdict

**Yes, batching gives a real speed-up, but only with more walkers per tile than today, and mainly at L <= 24.**

- **The update itself, Max 1550, one tile.** Production layout today: 4 processes x 1 walker, 4 CCS (compute command streamers)
  per tile. Against that, batching **8 walkers per process (4 x 8 = 32 walkers per tile)** speeds up the update **5.8x / 4.6x /
  2.8x / 1.7x at L = 16 / 24 / 32 / 40**. One process with 32 batched walkers on the whole tile gives almost the same
  (5.0x / 4.0x / 2.5x / 1.6x).
- **With the same 4 walkers per tile, batching gives nothing on the Max 1550.** One process with 4 batched walkers is as fast as
  4 processes on 4 CCS (L = 24: 17.2 vs 16.1 ms per walker-slice). The 4-CCS layout already runs the four walkers concurrently.
  The gain comes from filling the 64 Xe-cores with 16-32 vertex-block work-groups at once, and from fewer launches per walker.
- **Node throughput, Max 1550 (projection).** The update is only part of an ALF sweep. The projected tV GPU node vs CPU node is:

  | L | today | lower bound | upper bound |
  |---|---|---|---|
  | 16 | 0.24 | 0.44 | n/a |
  | 24 | 0.54 | 0.79 | 1.72 |
  | 32 | 0.82 | 0.93 | 1.70 |
  | 40 | 1.19 | 1.29 | n/a |

  The bracket is this wide because ALF's untimed update share is not known (section 4). At L = 24 the GPU node passes the CPU node
  only if the update is more than ~55 % of an ALF sweep. The P2.13 timers say ~88 %, but they synchronise the device at every phase.
- **A30, one process.** The update speeds up **10x / 6x / 3.5x / 2.2x** at L = 16 / 24 / 32 / 40 (32 walkers batched vs
  unbatched walkers). 4 processes on the A30 are 4x slower than one (time-slicing, no MPS), so one batched process is the only
  sensible layout there.
- **Why the gain shrinks with L.** At L >= 32 the batched update is bound by the rank-m flush $G \mathrel{+}= (C K) R$, i.e. by
  reading and writing all of G once per block. That is 280 blocks per slice at L = 40, ~23 GB of traffic per walker-slice,
  ~0.6 TB/s. Batching cannot remove this traffic; larger blocks (fewer passes over G) can. That is the P2.15 / submatrix lever,
  not this one.
- **Correctness.** CUDA: batched bitwise identical to unbatched for every walker. SYCL: identical at L = 8; at L = 16 oneMKL
  `gemm_batch` rounds differently from single `gemm` (<= 4e-14 on |G| ~ 1, same accept decisions). Both pass the check against an independent
  vertex-by-vertex host reference (Max 1550 and Mac: <= 5e-14; section 2).

## 1. What was built (and why this way)

A stand-alone benchmark (cheapest way to answer the question; nothing in ALF changed). One time slice of the t-V sequential
update for W independent walkers:

- **ALF's data, rebuilt exactly** (`rd/tv_batch/tvb_driver.hpp`):
  - the harness model: Square, N_SUN = 1, ham_V = -1, Dtau = 0.1, Checkerboard, **Symm = .T.**. That gives 7 bond families in
    the order 4,2,3,1,3,2,4 = 3.5 N vertices per slice, Prop 1/2 except the middle family, g = sqrt(-dtau T Prop) (imaginary);
    101 blocks per pass at L = 24 on the Max 1550, as in ALF's timers (8080 blocks / 80 passes);
  - rank-2 vertices, type-2 fields (eta, Gama), wrap matrices of Op_Wrapup (slot 1: $e^{g\phi E}U^T$ rows, $U e^{-g\phi E}$
    columns; slots 2, 3: $U$, $U^T$);
  - proposals and random numbers in gpu_vxb_pass's order;
  - the block partition of gpu_vxb_pass (<= MB sites and <= MB pending columns; MB = 40 on the Max 1550, 48 on the A30, from
    the shared memory, as native_setup);
  - G starts as the free Green function $1 - f(T)$ at beta 2, a valid G, so ratios and acceptance are realistic
    (acceptance 0.41-0.44).
- **Per block, as `vxb_block`:** gather, P2.13 native block kernel (`Libraries/Modules/alf_vxb_body.h`, **used unchanged**),
  three flush GEMMs, two scatter kernels. Per pass: host proposals, one upload, one download of the accept flags.
- **Unbatched** (= ALF today with N_walkers > 1, T12 B1): for each walker, for each block, the 7 launches for that walker.
  By default the host waits after every launch, like ALF's synchronous OpenMP target regions and its SYCL launcher (`-sync 0`
  removes the waits; worth only 6-10 % on the Max 1550, 10-17 % on the A30).
- **Batched:** for each block, one launch of each kernel for all W walkers: W work-groups of the block kernel (each reads its
  walker's `Args`), gather / scatter over a walker grid dimension, `cublasZgemmStridedBatched` / oneMKL `gemm_batch`
  (strided). The partition and vertex list are the same for all walkers (they do not depend on the fields), so all walkers'
  blocks have the same size.
- **Backends:** `tvb_cuda.cu` (A30), `tvb_sycl.cpp` (Max 1550), `tvb_host.cpp` (one-thread host backend for checks on any
  machine). On SuperMUC-NG Phase 2 a stand-alone SYCL queue fails at Level Zero init (UR error 37 with driver NEO 23.43,
  every node; OpenCL sees the GPUs). The SYCL build therefore takes the in-order queue of the OpenMP offload runtime through
  OpenMP interop, as ALF's `linalg_onemkl_mod` does. This is also the queue ALF's native kernel runs on. (R&D results
  section 6 hit the same Level Zero failure with a stand-alone geqrf_batch bench; this is the way around it.)
- **Multi-process runs** (`run_mp.sh`): P processes on one tile, started together after their warm-up (time barrier). The
  Max 1550 4-process runs use `ZEX_NUMBER_OF_CCS=t:4` as the production w4 layout; one-process runs use 1 CCS (whole tile).
  4 processes on 1 CCS stall (3 of 4 did not finish warm-up within 150 s, job 569517), so that layout is not reported.

Not in the benchmark: the propagation by Op_T between slices, stabilisation, measurements (taken from ALF, section 4).

## 2. Correctness

| machine | case | batched vs unbatched, per walker | vs host vertex-by-vertex reference |
|---|---|---|---|
| Mac, host backend | L = 8, W = 3, 6 passes (also 40 passes, W = 2) | bitwise identical | max dG 2.9e-14 (\|G\| <= 1.2), accept flags equal |
| A30, CUDA | L = 8, W = 3, 6 passes; L = 16, W = 4, 4 passes | **bitwise identical** (G, accept flags, phase) | PASSED (tolerance 1e-8, flags equal; the values were not kept in the log; first model version: <= 9e-11 on \|G\| <= 14) |
| Max 1550, SYCL (job 569523) | L = 8, W = 3, 6 passes | max 2.0e-14, flags equal | <= 2.0e-14, flags equal |
| Max 1550, SYCL (job 569523) | L = 16, W = 4, 4 passes | max 3.5e-14, flags equal | <= 4.3e-14, flags equal |
| Max 1550, SYCL (job 569523) | L = 8, first model version (4 families, V = +1) | bitwise identical | 3.8e-12 (\|G\| <= 12), flags equal |

- **The reference** (`ref_pass`) applies every wrap and every accepted rank-2 update to the full N x N G, vertex by vertex
  (Upgrade2's order, no blocks, no flush). It therefore checks the block algebra, the partition, the per-walker indexing of the
  batched kernel and the batched GEMMs together. It uses the same random streams and follows the device's decisions.
- **The only difference between the modes** is oneMKL's `gemm_batch` vs single `gemm` at some sizes (summation order).
  cuBLAS strided-batched and single `Zgemm` gave identical bits at all tested sizes.
- **For per-chain identity in ALF on Intel**, use `gemm_batch` for every walker count, including 1. That gemm_batch with batch 1
  equals batch W was not tested.
- **The block kernel is unchanged and was validated against ALF's CPU path in P2.13** (gpu_e2e, confout byte-identical). The
  benchmark's unbatched path is ALF's block sequence. A direct comparison of the benchmark against an ALF run (same fields and
  random numbers) was not made.

## 3. Timings: update time per walker and time slice

All times are milliseconds per walker-slice: the device part of one pass (host proposals, upload, download included).
"Tile ms" for P processes is tile time per walker-slice = wall / (P · Wp · passes).

### 3.1 Max 1550 (SuperMUC-NG Phase 2, test partition, job 569523, one tile per L, four L at once on four GPUs)

| L | blocks/pass | 1 proc, W = 4 unbatched | 1 proc batched W = 4 / 8 / 16 / 32 | **4 proc x 1 unbatched, 4 CCS (production)** | 4 proc x Wp batched, 4 CCS: Wp = 2 / 4 / 8 | best vs production |
|---|---|---|---|---|---|---|
| 16 | 45 | 24.26 | 7.10 / 3.88 / 2.19 / 1.32 | **6.65** | 3.61 / 1.96 / 1.15 | **5.8x** (4x8), 5.0x (1x32) |
| 24 | 101 | 55.20 | 17.20 / 9.84 / 5.98 / 4.04 | **16.06** | 9.06 / 5.45 / 3.50 | **4.6x**, 4.0x |
| 32 | 180 | 105.64 | 34.87 / 21.57 / 16.01 / 13.27 | **32.89** | 20.37 / 14.04 / 11.84 | **2.8x**, 2.5x |
| 40 | 280 | 179.65 | 69.72 / 52.69 / 43.39 / 39.39 | **63.78** | 46.24 / 39.51 / 37.45 | **1.7x**, 1.6x |

- **4 CCS already gives 2.8-3.6x** over 1 process with sequential walkers (24.26 -> 6.65 at L = 16, 179.65 -> 63.78 at L = 40).
- **4 processes x 2 walkers unbatched = 4 x 1** (6.49 at L = 16). More walkers without batching do not help.
- **Without per-launch waits** (`-sync 0`), 1 proc W = 4 unbatched: 22.12 / 50.31 / 95.19 / 168.69. Batched W = 16:
  2.04 / 5.62 / 15.61 / 42.75.

### 3.2 A30 (nividia, CUDA 13.4, one GPU)

| L | blocks/pass | 1 proc, W = 4 unbatched | 1 proc batched W = 4 / 8 / 16 / 32 | 4 proc x 1 unbatched (time-sliced) | 4 proc x 4 batched | best vs 1 proc unbatched |
|---|---|---|---|---|---|---|
| 16 | 38 | 11.93 | 3.82 / 2.36 / 1.59 / 1.15 | 47.35 | 12.70 | **10.3x** |
| 24 | 84 | 29.73 | 11.11 / 7.67 / 5.80 / 5.00 | 109.32 | 30.50 | **5.9x** |
| 32 | 150 | 63.47 | 28.67 / 22.39 / 19.69 / 18.12 | 204.15 | 62.96 | **3.5x** |
| 40 | 234 | 128.23 | 72.78 / 64.95 / 60.92 / 58.69 | 351.28 | 127.84 | **2.2x** |

### 3.3 Where the batched time goes (rough, from the scaling)

- **Small L:** the batched time per walker falls ~1/W up to W = 8-16. Launch latency and the one-work-group-per-launch block
  kernel dominate there, and batching removes both.
- **Large L:** it saturates at the flush GEMM $G \mathrel{+}= TC\,R$.
  - Cost: 8 N^2 m flops and 2 N^2 x 16 B of traffic per block.
  - Max 1550, L = 40, W = 32: 229 GFLOP and ~23 GB per walker-slice in 39 ms, i.e. ~5.8 TFLOP/s and ~0.6 TB/s. The GEMM has
    a short inner dimension (k = m = 40), so it is memory-bound.
  - A30 L = 40: ~4 TFLOP/s.
  - Fewer, larger blocks would cut this traffic. That needs more shared memory or a different state layout (P2.15, submatrix).

## 4. Projection to node throughput (Max 1550, vs the CPU node of `KONDO_TV_SPEEDUP_TABLE.md`)

### Inputs

- **ALF today** (P2.13, build 05672869, w4t3, beta 4, Ltau 0, 8 bins): 3.85 / 12.43 / 54.75 / 104.93 s per walker-sweep.
  - Per tile: 4 walkers, 80 passes per sweep (Ltrot = 40, up and down).
  - That is **12.0 / 38.8 / 171.1 / 327.9 ms tile time per walker-slice**, everything included.
- **Benchmark update at the production layout:** 6.65 / 16.06 / 32.89 / 63.78 ms. That is 55 / 41 / 19 / 19 % of ALF's total.
- **ALF's own update timers** (P2.13 job 569306, 4 processes, 1 sweep, `ALF_GPU_UPROF=1`):
  - L = 24: 28.4 s update of 32.1 s per process-sweep (88 %); 101 blocks per pass, as in the benchmark;
  - L = 32: 44.4 s update per process-sweep, against 54.75 s total in the untimed harness (<= 81 %);
  - per block, ALF's 7 launches cost 3.5 ms per process (L = 24) with the timers' device syncs. The benchmark's same 7 launches
    cost 0.64 ms per process. ALF's untimed update therefore lies somewhere between the benchmark's 16 ms and the timers' share
    of the 38.8 ms.
  - The "hopping+place wraps" timer is small: 0.43 s per process-sweep at L = 24 and L = 32.
  - Stabilisation and measurements are not timed separately. They are the rest.

### Two estimates of the batched node (layout 4 processes x 8 batched walkers, 32 walkers per tile = 256 per node)

- **Lower bound.**
  - Assumption: ALF's update costs today what the benchmark's unbatched update costs. Then everything else = ALF total -
    benchmark update.
  - New time = that rest + the benchmark's batched update.
- **Upper bound.**
  - Assumption: the update share f of the P2.13 timers is right (0.88 at L = 24, 0.81 at L = 32).
  - Batching divides that part by the benchmark's ratio (4.6x, 2.8x).

| L | CPU node sweeps/h | GPU/CPU today | lower bound: walker-slice ms, x, GPU/CPU | upper bound: ms, x, GPU/CPU |
|---|---|---|---|---|
| 16 | 126097 | 0.24 | 6.5, 1.84x, **0.44** | not measured (no timer split at L = 16) |
| 24 | 17302 | 0.54 | 26.3, 1.48x, **0.79** | 12.1, 3.21x, **1.72** |
| 32 | 2575 | 0.82 | 150.0, 1.14x, **0.93** | 82.2, 2.08x, **1.70** |
| 40 | 926 | 1.19 | 301.6, 1.09x, **1.29** | not measured |

With 4 x 4 walkers per tile (128 per node) the factors are 1.64 / 1.38 / 1.12 / 1.08x (lower) and 2.39x / 1.87x (upper, L = 24 / 32).

### What decides between the bounds

ALF's untimed update share at w4t3. One harness run with the update phases timed without device syncs (or the update switched
off) at L = 24 and 32 settles it. `Nt_sequential_start/end` only acts together with global tau moves (`Setup_update_schemes`), so
it is not a clean switch.

### Costs of the layout

32 walkers per tile instead of 4 means 8x the walkers to thermalise (CG-ALF I10 would split thermalised chains) and 8x the
per-walker device memory (G, UDV stacks; L = 40: G alone 41 MB per walker). The sweeps/h numbers above count all walkers.

## 5. What a full implementation in ALF needs (and how it relates to T12 B2/B3 and P2.15)

1. **Walkers in lockstep through the slice (T12 B2).** The walker loop moves from `main` into the sweep, so all W walkers of a
   process sit at the same slice and direction. The device state becomes x W:
   - G_d, nsigma_d per walker;
   - the gpu_vxblock_mod pass arrays (vex, vhs, vrw, WM, vacc, ph_d, Gs, Bm, KA, CT, RT, TC, BR) with a walker stride, as in
     the prototype.

   B2's "one stream per walker" alone is not enough on the Max 1550. 4 CCS with 1 walker each is that case already: 16 ms vs
   3.5 ms batched at L = 24.
2. **A batched vertex-block pass** (new item; T12 lists batched wraps B3 and batched flushes B5, not this):
   - host proposals per walker (per-walker RNG and fields: the T12 A swap per walker, or W RNG states in the pass; host cost
     0.36 ms per walker-slice at L = 24);
   - one upload per pass; k_wmats over walkers;
   - per block: one gather, one native block kernel with W work-groups (an `Args` array; `alf_vxb_body.h` needs **no change**),
     three `gemm_batch` / strided-batched GEMMs, one scatter;
   - the partition is shared by all walkers.
3. **The gather / scatter as native batched kernels** instead of OpenMP target regions (fewer, cheaper launches).
4. **On Intel, `gemm_batch` for every walker count**, so chains do not depend on W (bitwise identity per chain, T12 rule).
   Untested: batch 1 vs batch W.
5. **Everything else stays per walker for now** (Op_T wraps, stabilisation, measurements). Batching those is B3/B4/B5 and
   matters once the update no longer dominates. R&D section 6 (Hubbard): the oneMKL QR is host-assisted, so B4 is limited on
   the Max 1550 until the QR is device-only.
6. **P2.15 (low-rank module merging gpu_vxblock and gpu_lowrank):** give its device state a walker dimension and its launchers
   a walker count from the start. The kernel body does not care: the prototype ran it unchanged with one work-group per
   walker. The large-L limit (G traffic per flush) is P2.15's own lever (larger blocks / more pending columns).

**Effort (estimate):** steps 1-4 ~1-2 weeks on top of T12 A/B0/B1. Step 1 is the large part (lockstep walker loop, x W device
state, restart files).

## 6. Runs, files, machines

- **Mac:** `tvb_host` checks (section 2).
- **A30 (nividia):** source in the test account's `alf-gpu/p216/tv_batch`, built with `build_a30.sh` (NVHPC 26.11, CUDA 13.4,
  sm_80). `sweep.sh ./tvb_cuda 16 24 32 40` -> `results/a30_sweep.log`.
- **Max 1550 (SuperMUC-NG Phase 2):** `$SCRATCH/P216/tv_batch`, built on the login node with `build_pvc.sh` (intel 2025.3.0,
  intel-mkl 2025.3.0, AOT for pvc, OpenMP interop queue).
  - Job 569523 (`job_pvc.sh`: checks, then `sweep_pvc.sh` on tiles 0 / 2 / 4 / 6 for L = 16 / 24 / 32 / 40 at the same time)
    -> `results/pvc_sweep.log`.
  - Earlier jobs: 569503-569510 (Level Zero init failure, debugging), 569511 / 569517 (first model version, see below).
- **First model version:** 4 families, V = +1, 2N vertices per slice instead of ALF's 3.5N (`results/*_v1_nosymm*`). Same
  verdict, slightly larger factors. It is superseded because its block count did not match ALF's.
- **No existing build directory was touched.** The P2.13 binaries and harness were only read.
- **Not run:**
  - H100;
  - Ltau = 1;
  - W > 32;
  - the batched layout inside ALF;
  - an untimed ALF update split (section 4);
  - the bitwise check gemm_batch(batch 1) vs (batch W).

## 7. P2.16b: maximum speed of the t-V update (test branch `rd/tv-max-speed`)

Owner request (2026-12-02): push the prototype to the fastest update it can reach. Still R&D: stand-alone benchmark, nothing in
ALF changed.

### 7.1 What was added (options of `tvb_*`)

- **`-kmax K`: block-level delayed flush.**
  - Today every block ends with a rank-m GEMM over all of G (N^2 m flops, G read and written once per block).
  - Instead, the block's change is split as $\Delta = \tilde C W + E_S Z$:
    - $\tilde C$ = G(:,S) with rows S zeroed; W = K R with columns S replaced by A − 1;
    - Z = new minus old rows S.
  - $E_S Z$ is added to the rows S of $G_0$ at once (m × N). $\tilde C W$ is kept pending ($G = G_0 + U_p W_p$) and applied by
    one GEMM of rank ≤ K when the next block would not fit, and at the end of the pass.
  - Every later gather reads $G_0(:,S) + U_p W_p(:,S)$ and $G_0(S,:) + U_p(S,:) W_p$ (two small GEMMs).
  - Fewer passes over G and longer GEMMs (k = K instead of m).
- **`-fact 1`: K factors from the kernel** (with `-kmax`).
  - The local kernel copy `rd/tv_batch/tvb_body.h` (= `alf_vxb_body.h` plus 15 lines) also writes the factors of
    $K = X_o Y_t$: one column per accepted vertex and rank.
  - The pending rank of a block is then 2 × (accepted vertices) instead of m. That is ~0.4 m at the measured acceptance, padded
    to the largest over the walkers of a launch.
  - The columns S are applied at once ($G_0(:,S) \mathrel{+}= \tilde C (A - 1)$).
  - Costs one read-back of W integers per block.
- **Wrap matrices on the device** (as ALF's `k_wmats`): upload only eta(old field), 16 KB instead of ~0.8 MB per walker and
  pass. Host proposals run in parallel over the walkers (OpenMP), and there is one upload per array. Host plus upload fell from
  ~1 ms to 0.02-0.3 ms per walker-slice.

### 7.2 Correctness

- **Mac (host backend), A30, Max 1550 (job 570126):** every variant (kmax 0 / 32 / 96 / 120 / 160 / 200 / 320 / 640, with and
  without `-fact`) matches the vertex-by-vertex reference.
  - Max scaled error ≤ 9e-14 on |G| ~ 1; accept flags identical.
- **Batched vs unbatched per walker:**
  - `-kmax`: bitwise on the Mac and the A30;
  - `-fact`: to rounding only (≤ 4e-14). The padding to the largest rank of a launch moves the flush points of a walker.
    Bitwise identity per chain would need per-walker pending offsets (pointer-array GEMM, not built).

### 7.3 Results: update time per walker-slice (tile time)

**Max 1550** (job 570127, one tile per L; production = 4 processes × 1 walker, 4 CCS, unbatched, measured in the same job):

| L | production | 32 walkers/tile | 64 walkers/tile | 128 walkers/tile | best x |
|---|---|---|---|---|---|
| 16 | 6.59 | 1.06 (4×8, kmax 0) | 0.88 (4×16, kmax 0) | **0.75** (1×128, kmax 0) | **8.8x** (6.2x at 32/tile) |
| 24 | 15.49 | 3.37 (4×8, kmax 120) | **2.94** (4×16, kmax 120) | 3.17 (1×128, kmax 0) | **5.3x** (4.6x) |
| 32 | 31.08 | 9.42 (4×8, kmax 160) | **8.56** (4×16, kmax 160, fact) | 11.9 (1×128, kmax 0) | **3.6x** (3.3x) |
| 40 | 62.19 | **23.11** (4×8, kmax 160, fact) | 23.11 (4×16, kmax 160, fact) | 37.5 (1×128, kmax 0) | **2.7x** (2.7x) |

P2.16 (section 3.1) best was 1.15 / 3.50 / 11.84 / 37.45 at 32 walkers/tile. The new code is 1.0-1.6x faster on top of that.
The gain comes from the device wrap matrices at small L and from the delayed flush (plus factors) at L ≥ 32.

**A30** (one process, `results/a30_sweep_b.log`; baseline = 4 walkers one after another, unbatched):

| L | unbatched | best batched (W, variant) | x |
|---|---|---|---|
| 16 | 12.60 | 0.74 (128, kmax 0) | **17x** |
| 24 | 29.38 | 3.93 (128, kmax 160) | **7.5x** |
| 32 | 62.77 | 14.49 (128, kmax 160, fact) | **4.3x** |
| 40 | 126.85 | 43.23 (32, kmax 160, fact) | **2.9x** |

### 7.4 What limits it now

- **L ≤ 24.** The per-vertex latency of the block kernel: one work-group per walker, vertices strictly in sequence. Only more
  concurrent walkers help (W = 64-128). The delayed flush costs more launches than it saves there.
- **L ≥ 32.** The rank-update GEMMs (A30: 75 % of the time at ~6.5 TFLOP/s, nsys). Total flops are set by the sum of the
  pending ranks per slice. `-fact` cuts that to the accepted vertices; padding to the largest rank in a launch gives part of it
  back.
- **Next levers, not built:**
  - per-walker pending offsets with pointer-array GEMMs (no padding, no per-block read-back): estimated 10-25 % at L ≥ 32;
  - overlapping the latency-bound kernel of one walker group with the GEMMs of another (streams / queues per group; on the Max
    1550 the 4-CCS processes already do this);
  - a faster block kernel per vertex (P2.13 territory).

### 7.5 Node projection with these numbers (Max 1550, 32 walkers/tile, method of section 4)

| L | GPU/CPU today | lower bound | upper bound |
|---|---|---|---|
| 16 | 0.24 | 0.44 | not measured |
| 24 | 0.54 | 0.79 | 1.73 |
| 32 | 0.82 | 0.94 | 1.88 |
| 40 | 1.19 | 1.35 | not measured |

- **Update share decides.** At L ≥ 32 the update is now 3-4x faster. Whether the node gains depends on how much of an ALF sweep
  the update really is (section 4).
- **The lower bound barely moves**, because it assigns everything the benchmark does not reproduce to the non-update part.

### 7.6 Runs

- **Max 1550:** jobs 570126 (variants), 570127 (tuning) -> `results/pvc_b_570126.log`, `results/pvc_c_570127.log`.
- **A30:** under `flock ~/alf-gpu/gpu.lock` (`results/a30_sweep_b.log`). All machine use is in the central machine log.
- **Not run:**
  - Ltau = 1, H100;
  - kmax tuned per L on the A30 beyond 80-640;
  - more than 16 walkers per process at 4 processes per tile.
