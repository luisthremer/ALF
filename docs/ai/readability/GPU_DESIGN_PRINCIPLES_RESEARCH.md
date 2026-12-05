# GPU design principles for ALF: research notes

Research input (2026-12-05) for `docs/ai/DESIGN_PRINCIPLES.md` and the `Libraries/accelerate` slot
design (see `GRILL_NOTES.md` Q7, Q8). Nothing here is a decision. Each claim cites a primary source.
**[unverified]** marks claims that rest on a search snippet only or that I could not check in the
source text.

---

## 1. Principles

### P1. Keep the state on the device for the whole run
- **Rule:** allocate $G$, the UDV/stabilisation stack, the $B$/$e^{V}$ factors and the auxiliary
  field on the device once. Copy back only what the host must decide or write.
- **Why:** "Data should be kept on the device as long as possible", and "Even a relatively slow kernel
  may be advantageous if it avoids one or more transfers" (CUDA Best Practices Guide §3.2,
  https://docs.nvidia.com/cuda/cuda-c-best-practices-guide/index.html). AMD says the same: move more
  computation to the device and create, use and discard intermediates in device memory
  (https://rocm.docs.amd.com/projects/HIP/en/develop/how-to/performance_guidelines.html). The QMCPACK
  AFQMC GPU paper: "high performance almost always requires the entire calculation to be performed on
  the GPU"; the CPU only manages tasks (https://arxiv.org/abs/2003.09468).
- **For ALF:** residency is a property of the state, not of one slot. A slot that is fast but
  needs $G$ on the host (for example a host QR) costs two $N_{dim}^2$ copies per call. Put residency
  in one owner (today `gpu_state_mod`). Slots take device handles. A host-only step is a slot
  variant that declares its copies.

### P2. Make every copy explicit, rare and large
- **Rule:** map with `target enter data` / `target exit data` at setup and teardown. Use `alloc` for
  outputs. Batch small copies into one. Use pinned host buffers for the copies that remain.
- **Why:** "batching many small transfers into one larger transfer performs significantly better",
  and pinned memory gives the highest bandwidth (CUDA BPG §10.1, §10.1.1, URL above). Intel recommends
  the enter/exit pair when several target regions use the same data. The runtime then finds the data
  present and does not copy it. `LIBOMPTARGET_DEBUG=1` shows every "Moving" line
  (https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2025-2/minimizing-data-transfers-and-memory-allocations.html).
  oneMKL "routines expect the arrays/matrices to be accessible on the device before the computation is
  started". If a call is not inside `omp dispatch`, or offload is off, "the oneMKL computations will be
  executed on the CPU" (https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2024-2/offloading-onemkl-computations-onto-the-gpu.html).
- **For ALF:** add a CI check that counts bytes moved per sweep, using `LIBOMPTARGET_DEBUG` or
  `nsys`/`rocprof`, and fail when it grows. A missing `dispatch` drops silently to the CPU on Intel,
  so run tests with `OMP_TARGET_OFFLOAD=MANDATORY` (same Intel page).

### P3. Know which library calls are not fully on the GPU (QR in particular)
- **Rule:** before a library routine becomes a slot default, check per vendor whether it is native
  GPU, hybrid or host.
- **Why:** the oneMKL OpenMP-offload reference lists `?geqrf` and `?gels` as "Hybrid; some computations
  on the Intel GPU (supports synchronous execution)". It also says `?getrf` runs all of its work on
  the CPU for $n \le 256$
  (https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-fortran/2026-0/openmp-offload-for-onemkl.html).
  **[unverified: from search snippets of the 2025-2 C and 2026-0 Fortran pages. Intel's server blocked
  the full page. The 2023-2 page lists geqrf without the "hybrid" label.]** MAGMA's `geqrf` and
  `geqrf_gpu` are hybrid too: the panel is factored on the CPU, the trailing update on the GPU
  (MAGMA forum, https://icl.utk.edu/magma/forum/viewtopic.php%3Fp=3816.html **[unverified: snippet]**).
  hipSOLVER's `hipsolverDnXgeev` "operates on the CPU and performs memory transfers to and from the
  device" (https://rocm.docs.amd.com/projects/hipSOLVER/en/develop/howto/usage.html). Gates, Tomov
  and Haidar found GPU-only QR "much worse than Hybrid" but GPU-only QR with column pivoting "better
  than Hybrid". Their reason: panels "lack parallelism … perform poorly on GPUs" and need custom,
  merged kernels (https://icl.utk.edu/files/publications/2015/icl-utk-826-2015.pdf).
- **For ALF:** these sources fit the owner's observation (part of Intel's QR on the host, about half
  of NVIDIA's throughput). They do not prove it. Profile `geqrf` on the Max 1550 at ALF's $N_{dim}$
  to confirm. The stabilisation slot needs variants: vendor QR, a GPU-only QR or QRP for small
  $N_{dim}$, and the QUEST pre-pivoting trick, which replaces most pivoted QRs by unpivoted ones
  without losing stability (Tomas et al., IPDPS 2012,
  https://www.cs.ucdavis.edu/~bai/publications/tomaschangscalettarbai12.pdf).

### P4. Library for the $O(N^3)$ work; fuse the $O(N^2)$ glue
- **Rule:** use vendor GEMM/QR for dense matrix–matrix work. Write one custom kernel for each chain
  of diagonal scalings, row/column updates and small-operator applications.
- **Why:** QUEST built $B_i = V_i B$ out of many `cublasDscal` row calls. That was slow: the
  kernel-management overhead outweighed the gain, and row access does not coalesce. One custom
  kernel, one thread per row, fixed both. Clustering $k$ products with one transfer came close to
  GPU DGEMM speed. Wrapping, with only two GEMMs per transfer, did not (Tomas et al., §VI, URL above).
  Gates et al.: "Merge kernels together to reduce overheads" (URL above).
- **For ALF:** the slot boundary sits at the level of "apply $e^{V}$ of one vertex block to $G$",
  "wrap $G$ by one slice" or "do a rank-$k$ update". It does not sit at single BLAS calls. The
  default variant may compose small steps (portable, testable). A fused variant replaces the whole
  step. Keep the fused per-vertex kernel as a variant of the same slot, not as a parallel code path.

### P5. Batch many small problems into one call
- **Rule:** if a step does the same operation on many small matrices (flavours, vertex blocks,
  walkers, time slices in a cluster), use a batched call or one kernel over the batch.
- **Why:** Haidar et al. run batched LU/QR/Cholesky "entirely on a GPU" as sequences of batched
  BLAS. Hybrid CPU+GPU schemes do not pay off for small problems
  (https://www.osti.gov/pages/servlets/purl/1361289). oneMKL batch routines let you "batch several
  oneMKL calls into a single oneMKL call", and larger batches use the GPU better (Intel oneMKL page,
  URL in P2). QMCPACK groups walkers into "crowds" and issues batched operations over each crowd
  (https://qmcpack.readthedocs.io/en/develop/performance_portable.html). The AFQMC GPU code works
  on "all walkers … simultaneously when possible" (URL in P1).
- **For ALF:** the natural batch dimensions are $N_{FL}$, independent vertex blocks within a time
  slice, and several Markov chains per GPU (tempering replicas or several walkers per rank). The
  last one changes the program structure, so decide early whether `Prog/` loops over walkers or a
  slot takes a batch.

### P6. Count launches: small $N_{dim}$ is latency-bound
- **Rule:** at $N_{dim} \sim 100$–$500$ many kernels take only microseconds. Cut the number of
  launches (fusion, P4) or replay a recorded sequence (graphs).
- **Why:** "For a GPU kernel with a short execution time, this overhead cost can be a significant
  fraction of the overall end-to-end execution time." CUDA Graphs set up the work in advance, but a
  graph must be reused many times to pay off
  (https://docs.nvidia.com/cuda/cuda-programming-guide/04-special-topics/cuda-graphs.html,
  https://developer.nvidia.com/blog/cuda-graphs). On Intel, immediate command lists (the default on
  Max/Linux since 2023.2) are the thin submission path for short kernels
  (https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2025-2/immediate-command-lists.html).
  Recording oneMKL calls in a SYCL Graph is not supported
  (https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-dpcpp/2026-2/known-limitations.html
  **[unverified: snippet]**). Implicit scaling over the two Max 1550 stacks adds about 3 µs launch
  latency and needs very large kernels: about 262,144 work-items to fill both stacks
  (https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2025-2/implicit-scaling-introduction.html
  **[unverified: snippet]**).
- **For ALF:** for $N_{dim} \lesssim 1000$ on the Max 1550, compare one MPI rank per stack
  (explicit scaling) with implicit scaling. This is a per-machine setting and belongs in the tuning
  configuration, not in `Prog/`.

### P7. Asynchrony: one queue/stream per state, synchronise only at decisions
- **Rule:** put all device work for one walker on one in-order queue or stream. The host waits only
  where it needs a scalar, such as an acceptance ratio, a sign or a stabilisation check.
- **Why:** oneMKL `dispatch` is synchronous by default. `nowait` plus `taskwait` lets the host enqueue
  ahead (Intel oneMKL page, URL in P2). OpenMP `interop … targetsync` exposes the SYCL queue (or CUDA
  stream), so OpenMP regions, custom SYCL kernels and oneMKL share device pointers via
  `use_device_ptr`
  (https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2025-2/openmp-interop-with-sycl.html,
  CUDA/HIP: https://snapshots.sourceware.org/gcc/docs/latest/libgomp/Foreign-runtime-support-for-Nvidia-GPUs.html).
  The Intel example still orders work with explicit waits. It does not say that OpenMP target
  regions share the SYCL queue. DCA++ (QMC on Summit) reached 73.5 PFLOPS with asynchronous copies,
  several walkers each on its own stream, and measurements on a separate stream so the walker can
  continue (Balduzzi et al., PACT 2019,
  https://conferences.computer.org/pact/2019/pdfs/PACT2019-2tEkxmW1ZYI1p1wcV5R7bj/6pAlPgt3bgEnqKl32sDAsl/4fWvw8N2MuXGeEycNXgxkZ.pdf).
- **For ALF:** the local update is sequential by nature (accept/reject per vertex), so latency
  between host decision and device kernel is the cost. Two remedies: keep the decision on the
  device (fused vertex kernel draws the random number on device, which affects the bitwise
  RNG-replay test plan in Q12), or overlap other work (measurements of the previous slice).

### P8. Layout and precision
- **Rule:** threads access contiguous memory (coalescing). Keep double precision wherever
  stabilisation or determinant ratios depend on it.
- **Why:** "Ensure global memory accesses are coalesced whenever possible". Single and double results
  "will frequently differ", so compare like with like (CUDA BPG §10.2.1, §7.3.1, URL in P1). The
  QUEST row-scaling kernel is fast only because consecutive threads touch consecutive addresses (URL
  in P3). AFQMC used single precision throughout with energy changes below 0.1 mHa/cell (URL in P1),
  and DCA++ used mixed precision (URL in P7). Neither code does DQMC with long $B$-matrix products.
- **For ALF:** Fortran is column-major. A kernel that scales rows of $G$ must map threads to columns
  (or the reverse). Treat mixed precision as a per-slot variant that must pass
  `GPU_TOLERANCE_RULE.md`. Do not use it for stabilisation without a study.

### P9. One portability layer, with an escape hatch per vendor
- **Rule:** OpenMP offload plus a standard library interface as the default. Native kernels
  (CUDA/HIP/SYCL) only as named variants of a slot.
- **Why:** QMCPACK uses OpenMP offload as its main portability layer and adds custom kernels per
  architecture through flexible dispatch (URL in P5). Intel names `omp dispatch` "the recommended way
  to offload oneMKL computations" (URL in P2).
- **For ALF:** this is the `Libraries/accelerate` idea. The four `linalg_*_mod` sets become one
  interface with backends behind it. One extra rule: a variant must declare its residency contract
  ("inputs/outputs on device, no host copies" or which copies it makes), so P1 holds whatever variant
  is chosen.

---

## 2. How other QMC codes cut their GPU code

| Code | Seam / granularity | Residency | Source |
|---|---|---|---|
| QUEST (DQMC, Fortran) | Library calls (cuBLAS) plus custom kernels for diagonal scaling. GPU only for clustering and wrapping; stratification (QRP) on CPU. Described as "preliminary"; QUEST's GPU support is off by default and uses MAGMA. | Copies in and out on every call. Fine for clustering ($k$ GEMMs per copy), poor for wrapping. | https://www.cs.ucdavis.edu/~bai/publications/tomaschangscalettarbai12.pdf, https://www.cs.ucdavis.edu/~bai/QUEST/download.html |
| DCA++ (CT-AUX QMC) | Submatrix updates group many moves into one GEMM on GPU. Acceptance logic and a small submatrix stay on CPU. Custom row/column kernels; batched small GEMMs in measurements. | Asynchronous copies; several walkers/streams hide copies; measurement on its own stream. | PACT 2019 URL in P7 |
| QMCPACK real-space QMC | Batched drivers: crowd = group of walkers, one CPU thread per crowd, batched GPU operations. Delayed Slater-determinant updates give "order of magnitude improvements" on CPU and GPU without changing sampling. | Whole crowd state on device. | URL in P5; https://arxiv.org/abs/1708.00744 |
| QMCPACK AFQMC | Dense GEMM (library) for big contractions, batched ops for small k-point blocks, custom CUDA kernels for the rest; batch size limited by memory. | Whole calculation on GPU; static integrals shared per node. | URL in P1 |
| SmoQyDQMC.jl (DQMC, Julia) | No GPU support in the abstract. **[unverified whether a GPU path exists]** | – | https://arxiv.org/abs/2311.09395v4 |
| Submatrix-update DQMC (Sun & Xu 2024) | Order-of-magnitude speedup from submatrix updates; abstract mentions no GPU. Relevant because it turns ALF's local updates into GEMMs. | – | https://arxiv.org/abs/2404.09989 |

Common pattern: **algorithmic rewrites that turn rank-1 work into GEMMs** (delayed or submatrix
updates) matter more than porting. The seam sits at the algorithmic step (update block, wrap,
stabilise, measure), not at BLAS calls. No code above runs pivoted QR stabilisation fully on the GPU
with published numbers. **[I found no recent (2023–2026) DQMC-on-GPU paper with design details; a
2025 paper cites "around an order of magnitude" GPU speedup for DQMC without naming the work in the
snippet, https://arxiv.org/html/2501.00675v1.]** I could not identify the "Lee" DQMC GPU paper the
brief mentions.

---

## 3. Choosing variants and tuning parameters

**Approaches and cost.**
- *Exhaustive / grid:* exact, but cost grows with the product of the parameter ranges.
  Kernel-tuning spaces are "discrete and non-convex" and can hold millions of configurations
  (Schoonhoven et al., IEEE TEVC 2023, https://arxiv.org/pdf/2210.01465).
- *Heuristic search* (local search, annealing, genetic algorithms): Schoonhoven et al. compared 16
  algorithms on 9 GPUs. Which one is best depends on the tuning-time budget (same source).
- *Bayesian optimisation:* Kernel Tuner's BO found configurations on average 49.7% better than the
  best other strategy in the tool. It needs special handling for invalid configurations
  (https://arxiv.org/abs/2111.14991). ytopt uses BO with a random-forest surrogate and handles
  spaces up to 6 million configurations, with libEnsemble running evaluations in parallel
  (https://arxiv.org/abs/2402.09222).
- *Ensembles:* OpenTuner runs several search methods at once and moves the trial budget to the
  methods that are doing well, using a multi-armed bandit
  (https://commit.csail.mit.edu/papers/2014/ansel-pact14-opentuner.pdf).
- *Constraint-based spaces:* ATF/pyATF and Kernel Tuner write parameter dependencies as
  constraints. The "chain-of-trees" groups interdependent parameters so the space is built without
  invalid points. A newer CSP-based construction is 1–2 orders of magnitude faster
  (https://arxiv.org/html/2509.26253v1).

**Interactions and order effects.**
- Parameters interact through constraints and through the hardware, so tuning one at a time can
  miss the joint optimum. This is the reason for constraint-aware joint search (sources above).
- Tuning a kernel in isolation can mislead. Libraries "tune … assuming GEMMs execute in isolation";
  under concurrency the best choice changes (https://arxiv.org/html/2409.02227v1).
- The best configuration depends on the input shape. NVIDIA CUTLASS advises caching tuning results
  keyed by shape and dtype
  (https://docs.nvidia.com/cutlass/4.5.1/media/docs/pythonDSL/cute_dsl_general/autotuning_gemm.html).
- **For ALF:** tune end-to-end (time per sweep), not per kernel. Key the table by
  (machine, backend, $N_{dim}$ bucket, $N_{FL}$, model class).

**Reproducibility.** Comparing autotuners is "a deceptively difficult task" with "no consensus"
(https://ar5iv.labs.arxiv.org/html/2203.13577). Willemsen's thesis proposes "a fair and reproducible
methodology" for comparing strategies
(https://scholarlypublications.universiteitleiden.nl/access/item%3A4301436/view). For ALF:
- store the chosen configuration and the measurement that picked it (with timer noise) in the
  repo, per machine;
- write the active configuration into the run output;
- a tuning choice must never change the Markov chain beyond `GPU_TOLERANCE_RULE.md`. Delayed
  updates do not change the sampling (McDaniel et al., URL in §2), so the delay rank is a safe
  tuning knob.

**ML/RL in practice.**
- Evidence of ML in production-grade tuning exists. MLKAPS builds *decision trees* (readable,
  input-aware) for Intel MKL `dgetrf` and `dgeqrf` and improved 85% of inputs (geomean ×1.30 and
  ×1.18) (https://arxiv.org/abs/2501.05811). Its abstract says many HPC libraries already pick
  kernel settings at run time with decision trees.
- BO with surrogates (Kernel Tuner, ytopt) is the common "ML" in GPU tuning.
- **I found no evidence of reinforcement-learning tuners used in production HPC numerical codes
  [not verified as absent; no source found].**
- Pitfalls reported: results that vary from run to run (an NN-based autotuner was criticised
  because "the optimal configuration could vary greatly across multiple runs", URL above),
  exaggerated claims from weak evaluation, and online tuners that get stuck in local minima
  (https://ps.ipd.kit.edu/1204.php **[unverified: snippet]**).
- **For ALF:** the space is small (variant per slot, $N_{delay}$, vertex-block size, stabilisation
  interval if allowed, async on/off, explicit vs implicit scaling). Exhaustive or simple local
  search per $N_{dim}$ bucket, run offline once per machine and stored as a table (or a small
  decision tree), is cheaper and more reproducible than BO/RL. Use BO only if a fused kernel gains
  many internal parameters (tile sizes, work-group sizes).

---

## 4. Open design questions for ALF

1. **Slot granularity:** are slots algorithmic steps (wrap one slice, update one vertex block,
   stabilise, measure one observable) or linear-algebra primitives? The findings (P4, §2) favour
   steps, with primitives only inside the default variant.
2. **Residency contract:** who owns device memory (one state module), and how does a variant declare
   host copies? A test that fails when bytes moved per sweep grow?
3. **Stabilisation on Intel:** first confirm by profiling that `zgeqrf` runs partly on the host at
   ALF sizes. Which variant comes first: GPU-only (batched) QR, pre-pivoting (QUEST), or a
   longer stabilisation interval checked against `GPU_TOLERANCE_RULE.md`?
4. **Batch dimension:** do flavours, vertex blocks or several walkers per GPU give the batch? The
   walker batch changes `main.F90`'s loop and must be decided before the readability restructuring
   freezes it.
5. **Where the accept/reject decision runs:** on device (fewer syncs, but the RNG stream moves to
   the device and affects the bitwise CPU/GPU Markov-chain test) or on host (one sync per vertex)?
6. **Queue model:** one interop queue/stream shared by OpenMP, SYCL and oneMKL per walker. Does the
   Intel runtime order OpenMP target regions on that queue, or are explicit waits needed (P7)?
7. **Stacks on the Max 1550:** explicit (rank per stack) or implicit scaling at ALF sizes? Is this a
   machine-config entry?
8. **Tuning table:** key (machine, backend, $N_{dim}$ bucket, …), format (table vs decision tree),
   who regenerates it after a compiler or driver update, and how its noise is recorded.
9. **Submatrix updates:** port the Sun–Xu submatrix scheme as a new update variant. It turns the
   local update into GEMMs, which is the pattern every GPU QMC code above relies on.
