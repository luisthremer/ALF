> Archived copy (#200, 2026-12-11) of docs/ai/phase2/WALKER_BATCHING_RD.md from tag archive/production-QCF-pinning-walker, commit 759f34f551952eb8424e1808aacdbd42532813e1, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# Walker batching on Max 1550: R&D report (branch `production-QCF-pinning-walker`, 2026-12-01)

Task: several Markov chains in one process, device kernels batched over the walkers, to beat 4 processes per tile
(`ZEX_NUMBER_OF_CCS=4`). **Result: the batched device path was not built, because the measurements say it cannot win
at L = 28.** What was done: state of the walker proven on CPU, GPU=host and the Intel device; the sweep time at
L = 28 broken down; layouts measured. Details and the open points are below.

## 1. What changed (commits on this branch; no push, no merge)

| Commit | Content |
|---|---|
| `walker: jakob_gate ...` | `testsuite/walkers/jakob_gate.py` (new identity gate for Jakob's model); `walker_gate.py` fixed (the parameter template now sets `N_walkers = 1` after the line the gate inserted, so the gate ran 1 walker and crashed); `Bin wall time` line per bin in `main.F90` (stdout only); `docs/ai/phase2/walker/` bench scripts (`wbench.py`, `wrun.sh`, `wjob.sbatch`, `qrbench.cpp`) |
| `walker: host wall timers ...` | `tm_acc` accumulators in `gpu_state_mod` (host wall of WRAPGRUP/DO, `blk_begin`, `blk_end`, stabilisation), printed as `GPU host wall s:` in `info` |
| `walker: allow N_walkers > 1 on GPU=intel` | removes the guard for `ALF_LA_ONEMKL` in `QMC_runtime_var_mod.F90` (HIP keeps it) |

Nothing else in `Prog/` changed: the single-walker path is arithmetically untouched (timers and one print only).

## 2. State of the walker (step 1) and tests (step 3)

`N_walkers > 1` already works on every path: fields and RNG state are swapped per walker (`Walker_activate/deactivate`),
the device chain state is copied per walker switch (`gpu_walker_store/load`, T12 B1). Per-chain module state that
still blocks *concurrent* walkers (not sequential ones): `gpu_lowrank_mod` (pending S/M/X/Y, block `Gb`, prefetch),
`gpu_stab_mod` scratch (`sA, sB, st_*`), `gpu_state_mod` `G_d`, `udv_*`, `udw_*`, `nsigma_d`, and the host
`Control` counters. Walker-sequential runs need none of them to move. Langevin/HMC/MALA/tempering stay refused.

Identity per walker: chain c of an N-walker run (seeds line N-c) against a separate single-walker run with that seed.
`confout_c` (fields + RNG state) must be byte-identical, observables (bin = mean over the walkers) agree to rounding
(difference relative to the largest number of the file).

| Build | Cases | N = 1 / 2 / 4 / 8 | Result |
|---|---|---|---|
| GPU=none (Mac, gfortran) | `jakob_gate.py`: L = 4, Beta = L, N_Phi = 8, N_FL = 2, Mz = F, submatrix N_delay 8, Ltau 0, {Symm T/F} x {h0 = 1/0} | all 16 | confout byte-identical; obs <= 4.8e-15 |
| GPU=host (Mac) | same 16 | all 16 | confout byte-identical; obs <= 5.8e-15 |
| GPU=host (Mac) | `walker_gate.py` (9 models, restart, W vs separate) | N = 4 | 9/9 OK |
| GPU=intel (Max 1550, SuperMUC, text build, async block path ALFSH_ASYNCBLK/BLKFUSE 5/BLKPF, device observables ACTIVE) | `jakob_gate.py` Symm T h0 1 and Symm F h0 0 | N = 1, 2, 4 | 6/6 OK, confout byte-identical, obs <= 1.3e-15 (N = 8 not run on the device) |
| ctest GPU=host (Mac, `ctest -j6`) | whole suite | | 177/179. `gpu-obs-sq2h` and `gpu-state-e2e` fail identically on the base commit 59a71e84 (device observables inactive for h0 on GPU=host; not caused by this branch). `43-prog-checks-fail-field0` failed once under `-j6` and passes alone and on the base (flaky under load) |
| Precision Green | | | unchanged for N = 1 (arithmetic path not touched, byte-identical chains). Max 1550 L = 28: mean 3.3e-14, max 7.0e-11 (4 bins, 1 walker); with 2 and 4 walkers per process max 5.5e-11 (the maximum over more chains) |

## 3. Where the sweep time goes at L = 28 (why batching does not pay)

Jakob's parameters (Beta = 28, N_Phi = 392, U = 5.25, h0 = 1, N_FL = 2, Mz F, Symm and Checkerboard T, submatrix N_delay 32,
Nwrap 10, Ltau 0), HDF5 AOT build, tile 0, `OMP_NUM_THREADS = 3`, wall time per bin from the new `Bin wall time` line.
Numbers in one table come from the same bundle job (node-to-node spread is up to 30 %: the same 4 x 3 threads layout gave
51 s and 38 s per 2 sweeps on two different nodes).

| Layout (one tile) | s per chain-sweep per process | chain-sweeps/s per tile | job |
|---|---|---|---|
| 1 process, 1 walker | 18.7 | 0.053 | 569117 gA |
| 1 process, 4 walkers (T12 B1, one after another) | 18.7 | 0.053 | 569117 gB |
| 4 processes x 1 walker, CCS = 4 | 25.6 | 0.156 | 569117 gC |
| 1 process, 1 walker, 14 host threads | 9.5 (4 walkers: 9.5 each) | 0.105 | 569117 gD, 569078 dD |

So 4 processes per tile give 2.95x over one process; N walkers in one process give exactly 1.00x (as designed in B1).

Breakdown of one chain-sweep (1 process, 3 threads):

* Nwrap 10 against Nwrap 40 (same job set 569078): 18.7 against 7.2 s. Fit `T = a + s * (Ltrot / Nwrap)`:
  **stabilisation-dependent part 15.4 s (82 %), the rest (wraps, updates, observables) 3.3 s.** At 4 processes per
  tile the same fit gives 16.4 s and 9.0 s (13.1 s at Nwrap 40, 25.4 s at Nwrap 10).
* Host wall clock of the call sites (new timers, 6 sweeps): WRAPGRUP/DO 12.5 s = 2.1 s per sweep, `blk_begin` 0.5, `blk_end`
  0.6 per sweep. The stabilisation call sites show 93 s (they also wait for the queued device work).
* `perf` of the sweep phase (job 569028 bA, 1 process): 60 % of the host cycles in MKL host kernels (`zgemm_kernel` 35 %,
  `ztrmm` 12 %, `zgemv` 6 %, `zlarft`), the call stack contains `oneapi::mkl::lapack::geqrf_wy_lookahead_hybrid` ->
  `sptr::host::geqrf_wy2`: **oneMKL's zgeqrf on the Max 1550 runs its panels on the host CPU**. About 19 % of the cycles
  are the Level Zero synchronisation spin.
* More host threads help the single process a lot (3 -> 14 threads: 18.7 -> 9.5 s) and the 4-process layout depends
  on the thread count (4 x {1, 2, 3, 6} threads: 25.6, 21.1, 19.2, 18.3 s per chain-sweep in one job, 569116).

Reading: the 3x of 4 processes per tile comes from 4 sets of host threads doing the hybrid QR panels (and the host
Metropolis work) in parallel, plus overlap of device phases, not from filling gaps between small update kernels.
Batching the update, wrap and flush kernels over walkers acts only on the 3.3 s (1 process) or about 9 s (4 processes,
contention on the tile) part; even if that part were free, one process would need 15.4 s per chain-sweep against
6.4 s for 4 processes. The stabilisation cannot be batched with the library at hand (no batched pivoted QR, the hybrid
QR needs host threads that one process does not have more of). A batched path would at best cut the non-stabilisation
part of the 4-process layout (about 9 s of 25 s per chain-sweep), i.e. up to ~15 % in node throughput, for a
rewrite of ~300 device references in 8 files plus the block-mode state of `gpu_lowrank_mod` x N_w and the SYCL
`libalfsb` kernels. It was therefore not started.

## 4. Speed table (step 4)

All HDF5 AOT builds, L = 28, tile 0 only (other tiles idle; scale by 8 only as an estimate: two tiles share a card).

| Layout | chain-sweeps/s per tile (same-job reference) |
|---|---|
| 1 x 1 walker, 3 threads | 0.053 |
| 1 x 4 walkers (and 8: not run, B1 is sequential), 3 threads | 0.053 |
| 4 x 1 walker, 3 threads, CCS 4 (current best layout) | 0.156 (0.208 on another node) |
| 1 x 4 walkers, 14 threads | 0.105 |
| 2 x 1 walker, 7 threads (job 569088) | 0.160 |
| 3 x 1 walker, 4 threads | 0.170 |

Mac (GPU=host): only run as the identity tests above, no timing (host backend, meaningless).

## 5. Open problems and what would change the verdict

1. Stabilisation on the Max 1550 is host-bound (hybrid zgeqrf). If the QR becomes pure device work (CholeskyQR2 on the
   cholqr3 branch, or a device-only geqrf), the non-stabilisation part (9 s at 4 processes, 3.3 s at 1) dominates and
   batching or walker interleaving becomes the next lever. Then the update part is the target: per block the host waits for
   the gather (`blk_begin`) and the device waits for the host steps; two walkers interleaved at block level (needs the
   block state of `gpu_lowrank_mod` per walker) would hide that, batching GEMM flushes (B0: bitwise on the H100) comes
   after. Reconsider after cholqr3 lands.
   Note: the cholqr3 session measured the device stabilisation kernels at 4-9 s of 17-24 s per sweep. My fit (15 s depend
   on the number of stabilisations) counts the whole stabilisation path including host QR panels and the waits; both
   statements can hold.
2. `geqrf_batch` on the device (does it avoid the host panels, how fast for 2-8 matrices of 784^2?) is untested: the
   standalone SYCL program `docs/ai/phase2/walker/qrbench.cpp` fails at queue creation inside the bundle step
   (`UR_RESULT_ERROR_UNINITIALIZED`, Level Zero, also without `ZE_AFFINITY_MASK`); ALF gets its queue through OpenMP interop. A
   Fortran/interop version would be needed.
3. Node-to-node variance of 30 % between identical jobs: compare layouts only inside one job.
4. N = 8 walkers not run on the Intel device (4 is); `GPU=amd` keeps the guard.
5. `gpu-obs-sq2h` and `gpu-state-e2e` fail on `production-QCF-pinning-RD` (59a71e84) on GPU=host: device observables are
   reported inactive for h0 /= 0 there (not looked into here).
6. Cheap tuning result for the main session: threads per process matters (4 processes: 1, 2, 3, 6 threads =
   0.156, 0.19, 0.208, 0.219 chain-sweeps/s per tile in one job).
