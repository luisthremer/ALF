> Archived copy (#200, 2026-12-11) of docs/ai/phase2/MIXED_PRECISION_RD.md from tag archive/production-QCF-pinning-mixedprec, commit dc90427404d9a3902bf03e6732926e0a76195e90, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# Mixed precision in the GPU path: R&D on the Intel Max 1550 (2026-12-01)

Branch `production-QCF-pinning-mixedprec` (from `production-QCF-pinning-RD` 59a71e84). Session mixedprec, card
`4-produktion`. Nothing here goes to master; `ALFRD_MIXED` unset (the default) leaves the code path unchanged.

## Verdict

**No FP32 conversion of the wraps is usable on this model.** Any FP32 storage in the B chain or in G raises Precision Green
max from 1e-11 to 1e-5 or worse at every Nwrap, Nwrap 1 included. A smaller Nwrap cannot repair it. The FP32 rounding enters
every time slice of the stored UDV chain (or of G) however often G is recomputed: Nwrap only sets how often G is recomputed,
not how many FP32 roundings the chain carries. The 1e-8 limit is missed by 3 to 5 orders of magnitude. Even with perfect
accuracy, the speed gain would be small on the Max 1550: FP32 and FP64 vector rates are equal, so only memory traffic halves,
and in the production layout (4 processes per tile) the measured FP32/FP64 gain is about 1.2x on the converted kernels. The
converted parts are 29 % of a sweep, so the ceiling is about 5 % of the sweep time. No speed-up at equal stability exists, so
there is no speed table "at the Nwrap each needs" for mixed: mixed never reaches 1e-8.

## What was converted (and how)

`ALFRD_MIXED` is a bit mask, read once (`rd_prof_mod`):

| Bit | Part | Code |
|---|---|---|
| 1 | UDV propagation of the stabilisation interval (`gpu_wrapur_slices` / `gpu_wrapul_slices`: hopping exp + HS vertex factors on U, Nwrap slices) | `gpu_stab_wrapur/ul` |
| 2 | hopping wraps of G in WRAPGRUP/DO (`gpu_mmthr`, `gpu_mmthl_m1`, `gpu_mmthl`, `gpu_mmthr_m1`) | `gpu_wrapgrup/do` |

Stabilisation (QR, CGR), G during the updates, the update ratios and the observables stay FP64.

The conversion is **emulated**. Every hopping / Op_V kernel of `gpu_wrap_mod` rounds the matrix it has written to complex FP32
(`rd_round`) while `rd_rnd` is set, and the input matrix is rounded once on entry. This is bitwise what a real kernel with FP32
storage and FP64 arithmetic stores: the same rounding points, one per kernel write. On PVC, FP64 arithmetic on FP32 data costs
the same as FP32 arithmetic. So the emulation gives the exact accuracy of the variant that could be faster, without writing FP32
copies of `el_left_d`/`el_right_d`/`k_vslice_R`. Real FP32 kernels were not written, because the accuracy result made them
pointless. Speed was bounded instead with a micro-benchmark (below). Coefficient tables (hopping exponentials, `V_exp`) stay
FP64 here; FP32 tables would only add error.

Also added: `ALFRD_PROF=1` phase timers (device-synchronised, report at the end of the run on stdout) and `la_device_wait`
in `linalg_mod` (oneMKL: SYCL queue wait). Commit 9c42e460.

## Where the FP64 work goes (Max 1550, L = 28, 4 chains per tile)

`ALFRD_PROF=1`, jakob_params L = 28 (N = 784, Ltrot = 280), submatrix N_delay 64, device observables, 4 sweeps (job 569033).
Shares of the timed buckets (they cover about 80 % of the wall time; the rest is host work and the HDF5 bin write):

| Phase | Nwrap 20 | Nwrap 10 | Kind of work |
|---|---|---|---|
| observables (device, incl. Symm as 2 dense ZGEMM per flavour per slice) | 22.5 % | 14.3 % | GEMM + reductions; FP32-safe (no feedback to the chain) |
| CGR (G and phase from the UDVs) | 19.2 % | 32.2 % | GEMM, QR, getrf (FP64 required) |
| hopping wrap of G (checkerboard kernels) | 18.5 % | 11.9 % | memory-bound kernels, 5.8 ms per slice (2 flavours) |
| decompose (QR of the propagated U) | 16.6 % | 26.8 % | QR, unmqr, GEMM (FP64 required) |
| local updates (submatrix) | 13.0 % | 8.3 % | small sequential kernels + rank-64 flush |
| UDV propagation (Nwrap slices on U) | 10.3 % | 6.4 % | memory-bound kernels |

The wraps (hopping wrap of G + UDV propagation) are 29 % of the timed work at Nwrap 20. They are **not GEMMs** with
Checkerboard = .T.: each hopping group is one memory-bound kernel over the N x N matrix. The large GEMM classes are the
stabilisation (decompose + CGR, 36 % at Nwrap 20) and the Symm transform of the observables.

## Speed of FP32 on the Max 1550 (micro-benchmark `rd_tools/bench_prec.F90`, job 569008)

| N = 784 | 1 process per tile | 4 processes per tile (production layout) |
|---|---|---|
| zgemm / cgemm | 0.289 / 0.222 ms (13.3 / 17.4 TF), 1.30x | ~0.57 / ~0.53 ms, 1.1-1.25x (noisy) |
| checkerboard bond kernel FP64 / FP32 storage | 29.6 / 18.1 us, 1.63x | ~370 / ~300 us, 1.23x |

At N = 1568, 1 process: GEMM 1.13x, bond kernel 2.14x. In the production layout one kernel over an N x N matrix runs about 12x
slower than alone on the tile, and the gain from halving the bytes shrinks to about 1.2x.

Ceiling for the converted parts at Nwrap 20 (if they were accurate): 18.5 % x (1 - 1/1.23) + 10.3 % x (1 - 1/1.23) = **about 5 %**
of the timed work.

## Accuracy

### Precision Green max per Nwrap (worst of 8 chains, 4 sweeps, L = 28; jobs 569033)

| Nwrap | FP64 | ALFRD_MIXED=1 (UDV prop.) | =2 (G wraps) | =3 (both) |
|---|---|---|---|---|
| 1 | 4.6e-11 | 1.5e-05 | 2.0e-05 | — |
| 5 | 1.1e-11 | 1.8e-05 | 4.1e-05 | 6.0e-05 |
| 10 | 5.9e-11 | — | — | — |
| 20 | 5.4e-11 | 3.5e-04 | 1.1e-03 | — |

Limit 1e-8: FP64 passes everywhere; every mixed setting fails by at least 3 orders of magnitude.

### L = 8 (Mac, GPU=host runs the same kernels; 10 sweeps per point, Precision Green max / mean)

| Nwrap | FP64 | =1 | =2 |
|---|---|---|---|
| 1 | 7.9e-13 / 1.4e-15 | 3.0e-05 / 1.2e-08 | 5.1e-06 / 8.0e-09 |
| 2 | 2.0e-12 / 2.0e-15 | 7.5e-05 / 1.9e-08 | 5.5e-05 / 1.9e-08 |
| 5 | 8.2e-13 / 3.3e-15 | 1.9e-05 / 3.4e-08 | 2.4e-05 / 4.9e-08 |
| 10 | 3.3e-12 / 8.5e-15 | 2.3e-05 / 1.3e-07 | 2.2e-04 / 2.2e-07 |
| 20 | 2.3e-11 / 8.1e-14 | 1.2e-03 / 2.9e-06 | 2.3e-03 / 4.0e-06 |

Precision Phase max: FP64 1e-13 to 4e-12; mixed 1e-6 to 2.6e-4. The mean error of mode 1 stays at 1e-8 even at Nwrap 1, and the
max is set by rare large deviations. Neither falls below 1e-8 for Nwrap -> 1.

### Drift of observables (L = 8, Nwrap 10, same seed, `rd_tools/drift_l8.py`)

40 bins x 50 sweeps (modes 0-3) and 120 bins x 50 sweeps (modes 0, 1); first 5 bins dropped:

| Run | Trajectory vs FP64 | Energy | Delta/sigma | SpinZ_localtau chi^2/dof (64 cells x 81 tau) |
|---|---|---|---|---|
| FP64, 120 bins | — | -56.023 +- 0.173 | — | — |
| mode 1, 120 bins | bins identical to 3e-7 rel. up to bin 25 (sweep ~1250), then diverged | -55.855 +- 0.110 | 0.82 | 0.76 |
| mode 2, 40 bins | configuration bit-identical for all 2000 sweeps; bins differ by <= 2e-6 rel. | identical | 0.00 | 0.00 |
| mode 3, 40 bins | as mode 1 (diverged at bin 25) | -55.579 +- 0.171 | 0.85 | 0.41 |

No statistically visible drift at L = 8 with these errors (energy 0.3 %). This does **not** make mixed safe. A G error of 1e-5
to 1e-3 biases the weights by an amount this test cannot resolve, and Precision Green is the agreed acceptance criterion.

## Where it breaks

- **Any FP32 storage in the B chain (UDV propagation) or in G: immediately.** Nwrap 1 already gives 1e-5 at L = 8 and L = 28.
  The cause is structural: G at a stabilisation point is computed from the whole stored chain B(beta) ... B(0). An FP32 rounding
  per slice perturbs it at the 1e-7 level, amplified by the scale separation of the chain. Nwrap does not change how many FP32
  slices the chain has.
- "FP32 with FP64 accumulation" does not help: the loss is in the FP32 store of the result of each kernel (that is the
  emulated variant). Keeping the result in FP64 means FP64 bytes, and then there is no gain on memory-bound kernels.
  Two-term splitting (hi + lo FP32) recovers accuracy but moves as many bytes as FP64.
- GEMM classes (decompose, CGR, submatrix flush) feed G directly. FP32 there fails the same way, and cgemm is only 1.1-1.3x
  faster than zgemm on PVC.

The only FP32-safe large part is the **observables** (they do not feed back into the chain; a 1e-7 relative error per
measurement is far below the statistical error). There the Symm transform is 2 ZGEMM per flavour per measured slice. Its
FP32 gain is cgemm vs zgemm (1.1-1.25x in the production layout) on roughly a third of the 22 % observable share: **about 1-2 %
of the sweep**, not worth a code path. Not implemented.

## Speed at equal stability (the deliverable table)

| Setting (L = 28, 4 chains/tile) | Nwrap for PG max < 1e-8 | s/sweep/chain | PG max |
|---|---|---|---|
| FP64, N_delay 64 | 20 (also 30, earlier run) | 21.7 (job 569033) | 5.4e-11 |
| FP64, N_delay 64 | 10 | 32.2 (with timers) | 5.9e-11 |
| mixed (any bit) | none | — | >= 1.5e-5 |

Mixed has no Nwrap at which it is stable, so it gets no speed entry. Measured timings of the emulation are not FP32 speeds
(they include the extra rounding kernels): mode 1 at Nwrap 20 23.0 s, mode 2 25.5 s.

## Side check: dense hopping product (`ALF_GPU_DEBUG=1 ALF_GPU_HOPD=1`, FP64)

The hopping wrap of G (18 % at Nwrap 20) is memory-bound kernels, and the opt-in dense product `Hd` turns it into ZGEMMs, so I
tried it at L = 28 (job 569067, same node): FP64 default 22.9 s/sweep/chain, Hd 20.8 (spread 17.8-22.6), Hd with timers 23.1,
Hd Nwrap 10 28.8. In the timed run the hopG bucket did not change (12.7 vs 13.0 s). Precision Green and the L = 8 observables
(Mac) were **bit-identical** to the default path, although a debug print showed that `gpu_mmthr` takes the `hopd_left` branch
with `ALF_GPU_HOPD=1`. A different summation order should not give bit-identical results. This is not understood: **open
follow-up**, not part of this task. No speed claim from it.

## Follow-ups (not done here)

- Why `ALF_GPU_HOPD=1` gives bit-identical results and no hopG change (above), then whether Hd pays at L = 28.
- In the production layout (4 processes per tile with `ZEX_NUMBER_OF_CCS=4`), one memory-bound kernel over an N x N matrix runs
  about 12x slower than alone on the tile (bond kernel 30 us -> 370 us; 4x would be fair sharing). The hopping wrap of G and the
  UDV propagation (29 % of a sweep) are made of such kernels. Fusing the checkerboard groups of one B_T into one kernel, or
  batching the chains (walker session), would attack this in FP64.

## Files

- `Prog/rd_prof_mod.F90` (timers, `ALFRD_MIXED` reader), hooks in `gpu_wrap_mod` (`rd_rnd`, `rd_round`), `gpu_stab_mod`,
  `gpu_update_mod`, `qmc_sweep_mod`, `qmc_setup_mod`; `la_device_wait` in `linalg_mod` / `linalg_onemkl_mod`.
- `rd_tools/job_mixed.sbatch` + `rd_tools/sets/*.txt` (L = 28 settings files, run through the shared bundle runner
  `$SCRATCH/qcf_bundle/job_bundle.sbatch` with `rd_tools/sets/b_*.sh`), `rd_tools/bench_prec.F90` + `job_bench.sbatch`,
  `rd_tools/drift_l8.py`. Remote results: `$SCRATCH/qcf_rd_mixed/run_*`.

## Not done / not checked

- No real FP32 kernels (accuracy made them pointless; speed bounded by the micro-benchmark instead).
- No FP32 coefficient tables, no TF32/BF16 (XMX) paths: their error (1e-3) is far worse.
- L = 28 accuracy only over 4 sweeps per setting (8 chains); L = 8 drift only for Nwrap 10.
- Unit tests and the CI convention checks were not run (R&D branch; the default path is unchanged by construction: all new
  calls return at once when the variables are unset). Mac GPU=host build compiled and ran; SuperMUC GPU=intel build compiled
  and ran.
