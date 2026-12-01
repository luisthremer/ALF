# GPU speed of Ltau = 1 and the projector (feature `tau1-speed`, 2026-11-30/12-01)

Owner order 2026-11-30: make time-displaced runs (`Ltau = 1`) and projector runs faster on the GPU path; target: Ltau = 1 costs
at most 2x of Ltau = 0, as on the CPU. Base: `fork/Code-modularity-GPU` 54856b62.

## Setup of all numbers below

- Helma H100 (NHR@FAU, `HELMAGPU noMPI GPU=nvidia`, nvhpc 25.7), one chain, `OMP_NUM_THREADS=1`, run directory on node-local
  `$TMPDIR`.
- Hubbard Mz, grant set: L x L square, `N_Phi = L^2/2`, U 5.25, beta 4, dtau 0.1, Nwrap 10, submatrix (N_delay 32), Symm and
  Checkerboard on, N_FL 2. Projector: Theta 2 (Ltrot 80).
- HDF5 builds and `NSweep = 1` (one bin per sweep), as in the grant benchmark (`docs/benchmarks/sng1/jobs/make_params.py`).
  So `Pr_obs` runs after every sweep.
- s/sweep = (wall(NBin = 14) - wall(NBin = 2)) / 12, median of 3 repeats (interleaved before/after). Noise is about ±5 % at
  L = 24 and Ltau = 0. Jobs 1511851 (timing) and 1511852 (profile).
- The per-phase profile uses NVTX ranges in a profiling-only build (never merged) under nsys, NSweep 1, NBin 5. It reports the
  mean over the bins in ms per sweep (= per bin).

## Result: s/sweep, H100

| L | Ltau = 0 before / after | Ltau = 1 before / after | ratio Ltau1/Ltau0 before / after | projector before / after |
|---|---|---|---|---|
| 24 | 0.450 / 0.448 | 0.760 / 0.714 | 1.69 / 1.59 | 0.746 / 0.734 |
| 32 | 0.895 / 0.905 | 1.589 / 1.442 | 1.78 / 1.59 | 1.614 / 1.622 |

So Ltau = 1 costs 1.6x of Ltau = 0 on the H100 at L = 24/32 (target <= 2x).

With more sweeps per bin the ratio is lower: NSweep = 3 gave 1.56 (L = 24) and 1.63 (L = 32) before the change (text
build, job 1511435).

## Profile per phase (ms per sweep, before -> after)

| Phase | L24 Ltau=1 | L32 Ltau=1 | L24 Ltau=0 | L32 Ltau=0 | L24 proj | L32 proj |
|---|---|---|---|---|---|---|
| Sweep_up (updates, wraps, stabilisation) | 260 -> 272 | 553 -> 553 | 295 | 511 | 475 | 969 |
| Sweep_down without tau pass | 268 -> 272 | 521 -> 522 | 248 | 544 | 460 | 946 |
| tau pass, total | 272 -> 243 | 512 -> 489 | - | - | - | - |
| - stabilisation points (WRAPUR + CGR2_2 + 4 precision reductions) x 4 | 160 -> 152 | 298 -> 298 | | | | |
| - propagation of GT0, G0T, GTT (40 slices) | 64 -> 48 * | 72 -> 72 | | | | |
| - observables incl. Symm (41 slices) | 48 -> 40 | 136 -> 116 | | | | |
| `Pr_obs` per bin | 82 -> 47 | 199 -> 87 | 6 | 13 | 6 | 12 |
| - Fourier transform (5 tau observables) | ~37 -> ~3 | ~118 -> ~7 | | | | |
| - HDF5 write (zlib) | ~40 -> ~40 | ~70 -> ~68 | | | | |
| host <-> device copies | < 2 per bin (device FT: ns x m each way per tau observable) | | | | | |

\* not changed by this feature (run-to-run spread).

Kernel time inside the tau pass, L = 24 (job 1511466, text build):
- QR panels of cuSOLVER `zgeqrf` (2N x 2N in CGR2_2 and N x N in WRAPUR): 45 %;
- LU of V1 (`getrf`): 8 %;
- the device precision reduction `k_prec`: 6 %;
- the rest are GEMM, trsm and larft.

The stabilisation points are the same algorithm as the CPU `TAU_M`. They are outside the scope of this feature (stabilisation
is not touched).

## What changed

1. **Device Fourier transform of the tau observables** (`gpu_ft_latt` in `gpu_obs_mod`, hook `Obs_FT_hook` in
   `Print_bin_Latt`, `#ifdef ALF_GPU` only).
   - One ZGEMM with the phase table per tau observable and bin, for any model.
   - The phase table uses the host formula, is built once per lattice and stays on the device.
   - `ALF_GPU_HOSTFT=1` keeps the host loop.
   - The CPU reference runs of a GPU binary (`ALF_GPU_DISABLE=1`) and GPU=none builds keep the host loop.
   - The results differ from the host transform at the rounding level only: 1e-16 relative in `57-gpu-ft`, and TOL_OBS in the
     e2e A/B.
2. **Symmetrised G00 reused in the device tau observables.** With Symm, `A G00 B` (2 GEMMs per flavour and slice) is computed
   only after `tau_begin` and after each CGR2_2, the only writers of G00. The device results change only at the run-to-run
   level (<= 2e-14 against a 1.4e-14 null, L = 8/16).

Tried and dropped (measured, not kept):
- **Symm with the per-group checkerboard kernels (`gpu_symm`) instead of the dense `A G B` GEMMs:** slower on the H100.
  L = 24 Ltau = 1: 0.744 -> 0.825 s; L = 32: 1.500 -> 1.545 s (launch-bound).
- **One formatted `Write` per k point in `Print_bin_Latt` (text builds):** byte-identical output, but only 15 % faster
  (the decimal formatting dominates).

## Findings for the owner

- **Projector (Theta 2):** no projector-specific host work shows up.
  - The GPU is busy only 27 % of the projector sweep at L = 24, and 43 % at Ltau = 0.
  - The idle time is the per-vertex launches and syncs of the submatrix update path (`gpu_lowrank_mod`). That path is
    outside this feature (update scheme); see GPU_SPEED_STATUS lever 3 (device Metropolis decision, CUDA graphs).
  - The projector costs 1.65-1.8x of Ltau = 0 because Ltrot is 80 instead of 40.
- **Text builds (no HDF5):**
  - `Pr_obs` with Ltau = 1 is dominated by the formatted output: 48 ms (L = 24) and 87 ms (L = 32) per bin on local disk.
  - On the NFS `$HOME` of Helma it was 110-130 ms more, up to 1.1 s per bin in one run.
  - Run benchmarks in HDF5 builds, and on a local or parallel file system.
- **Remaining Ltau = 1 cost:**
  - Mostly the tau-pass stabilisation (QR-bound, the CPU algorithm). In the L = 32 HDF5 runs that is 0.30 s per sweep.
  - Next is the HDF5 (zlib) write: 70 ms per bin at L = 32.
- **GPU runs are not bitwise reproducible from run to run** (team reductions in the observables, 1e-16 .. 1e-14). This is
  not new and is within the tolerance rule.

## Checks (melmac unreachable all night: jump host refused ssh; GNU checks on Helma instead)

- **GPU=none bitwise:** base 54856b62 vs this feature, GNU 11.5 + OpenBLAS (Helma), `bitwise_vs_ref.py` (the 16 serial
  scenarios of `test_branch_parameters.json`): all output files byte-identical. Also byte-identical: Start with Mz, Ltau = 1
  and L = 6 (all `_tau` files). The preprocessed GPU=none source differs only in `__LINE__` values of `observables_mod`.
- **ctest GPU=none:** 119/119 passed.
- **ctest GPU=host (GCC 11.5):** new `gpu-ft` passes. The 5 failures (`gpu-obs-bil2`, `gpu-tau-selftest-*`, `gpu-state-e2e`)
  are pre-existing: base has 15 failures on the same toolchain (KNOWN_ISSUES G13).
- **e2e H100 (`gpu_e2e.py`, all cases, final tree, job 1512175):** PASSED, among them Hubbard Mz / SU(2), Kondo, tV,
  Spin_Peierls, projector and the fault controls.
- **ctest H100 GPU tests (`-R "gpu|cuda"`, final tree):** 62/62 passed.
- **ctest H100, the other tests:** not completed. The Lowrank `compare_schemes` test ran 9 `ALF.out` processes on one GPU and
  had not finished after 80 min, so it was cancelled. Those tests are CPU-path tests covered by GPU=none above. Device vs host Fourier transform (`ALF_GPU_HOSTFT=1`, Mz, SU(2), bilayer, projector): tau files
  <= 3.1e-15 (TOL_OBS 1e-13).
- **e2e GPU=host (GCC 11.5):** fails on the device scalar observables, on base as well (G13). The Fourier-transform A/B is OK
  there (<= 2.2e-15).
- **`gpu-ft` unit test:** H100 and GPU=host, device vs host <= 4.2e-16; sign and k-order controls >= 0.76.
- **Review:** `numerics-reviewer` on the code diff, two passes. The required fixes were made: env allow-list, `Ts` guard,
  test 57, and the HOSTFT A/B check. Deferred: single-slot phase cache, host copy of X, size guard (follow-ups).
