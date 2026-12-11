> Archived copy (#200, 2026-12-11) of docs/ai/phase2/HOP_CHECKERBOARD_RD.md from tag archive/production-QCF-pinning-hopcb, commit 6a02f9c38e8aad80508b81228757bc3f92488276, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# HOP_CHECKERBOARD_RD — checkerboard hopping with Jakob's pin (branch `production-QCF-pinning-hopcb`)

**Verdict: works and is correct; per-sweep gain 1.0x (L=28), 1.23x (L=40), 1.39x (L=56) on the Max 1550, start-up gain large for L >= 40. Not used for the coming chi_m production**: it changes the Trotter error by O($\Delta\tau^2$) against the exact dense $e^{-\Delta\tau T}$ of all production data, and at L = 4 that shift (about 3e-4 relative at $\Delta\tau$ = 0.1) is larger than the production error bar (4.4e-5).

## What changed (commit on this branch, `Hamiltonian_Hubbard_smod.F90`)
- `ham_h0 /= 0`, `N_FL = 2`, `Checkerboard = .T.`: `Predefined_Hoppings_set_OPT` builds the checkerboard hopping; one extra element `Op_T(n+1,nf)` (last, so the GPU path accepts it) is the pin: one site `Latt%N/2 - L/2`, $-h_0$ (flavour 1) / $+h_0$ (flavour 2), `g_t(1) = -1`, 0 elsewhere. Same pin and Symm convention as the old dense branch.
- New parameter `ham_pin_dense` (`&VAR_Hubbard`, default `.F.`): `.T.` restores the old single dense N x N operator. The `info` file prints `Pin hopping   : dense = T/F`; the GPU line reads `dense element(s) in flavour 1: F` with the new construction.
- Default change: with `ham_h0 /= 0` and `Checkerboard = .T.` the new construction is now the default. Set `ham_pin_dense = .T.` to reproduce old production data.

## 1. U = 0 Trotter error (deterministic; Mac GPU=host, jakob_params, beta = L, `SpinZ_localtau`, chi = ana_tau convention)
$\chi_{cb}-\chi_{dense}$ (relative to dense):

| L | $\Delta\tau$ | $\chi_{cb}$ | $\chi_{dense}$ | difference | relative | ratio to previous |
|---|---|---|---|---|---|---|
| 4 | 0.1 | 0.80054794 | 0.80076040 | -2.125e-4 | -2.65e-4 | |
| 4 | 0.05 | 0.78481099 | 0.78487089 | -5.99e-5 | -7.63e-5 | 3.55 |
| 4 | 0.025 | 0.77909453 | 0.77911047 | -1.59e-5 | -2.05e-5 | 3.76 |
| 8 | 0.1 | 0.70913323 | 0.70975184 | -6.19e-4 | -8.72e-4 | |
| 8 | 0.05 | 0.69269684 | 0.69286432 | -1.67e-4 | -2.42e-4 | 3.69 |
| 8 | 0.025 | 0.68685240 | 0.68689603 | -4.36e-5 | -6.35e-5 | 3.84 |

Ratios approach 4: the difference scales as $\Delta\tau^2$. (The absolute chi also moves with $\Delta\tau$ because the pin itself is Trotterised in both constructions; the table is for the hopping only.)
Against error bars: production L = 4 (U = 5.25) has chi = 6.57185 +- 0.00029 (4.4e-5 relative): the U = 0 size at $\Delta\tau$ = 0.1 is 6x that. At L = 8 the production error is ~0.3 %, the shift 0.09 % is 0.3 sigma. The shift grows with L at fixed $\Delta\tau$, while production errors at large L are also larger.

## 2. U = 5.25, L = 4, beta = 4 (Mac, GPU=host, 5 seeds x 25000 bins x 10 sweeps per arm, first 1500 bins/seed dropped; errors from seed scatter)
| | checkerboard | dense | difference |
|---|---|---|---|
| chi_m(pi,pi) | 6.5643 +- 0.0027 | 6.5659 +- 0.0035 | -0.0016 +- 0.0044 (rel -2.5e-4 +- 6.8e-4) |
| energy | -12.567 +- 0.003 | -12.582 +- 0.010 | +0.0145 +- 0.0105 |

No difference seen; with this statistics a shift of the U = 0 size (~3e-4 rel) cannot be resolved, only bounded: |rel. shift| < ~1.6e-3 (2 sigma). To resolve 3e-4 one needs ~30x more bins. L = 8 at U = 5.25 was not run (owner: skip).

## 3. GPU path vs CPU path (L = 4, beta = 4, U = 5.25, same seed, 30 bins; `ALF_GPU_DISABLE=1` as CPU path)
Acceptance identical (0.33589062500), chi per bin identical to 2.8e-13 (absolute, values up to 8.4); precision lines ~1e-12. Configurations identical (same acceptance, same observables).

## 4. Speed, SuperMUC-NG Phase 2, Max 1550 (HDF5 build, job 569130, bundle runner, `ZEX_NUMBER_OF_CCS=4`, 3 OpenMP threads/process)
Time from `data.h5` modification times bin-to-bin (NSweep = 1; 3 bins after the first file write). Dense and checkerboard on two tiles each in the same node. beta short for timing (Ltrot 40 / 40 / 20), U = 5.25, Nwrap 10, N_delay 32.

| L | beta | processes/tile | dense s/sweep/chain | checkerboard s/sweep/chain | speed-up per sweep | start-up before first bin: dense / cb | Precision Green max (dense / cb) |
|---|---|---|---|---|---|---|---|
| 28 | 4 | 4 | 5.3 (4.6-6.4) | 5.2 | 1.02 | 12 s / 2 s | 2.1e-12 / 5.5e-13 |
| 40 | 4 | 4 | 26.5 (25.7-29.9) | 21.6 | 1.23 | 125 s / 2 s | 8.2e-13 / 9.7e-13 |
| 56 | 2 | 2 | 79.3 (71.3-87.0) | 57.1 | 1.39 | 740 s / 3 s | 2.4e-12 / 2.8e-12 |

Start-up = the exponentials of the dense N x N operator in `Hop_mod_init` (Kahan-summed N^3 loop, found by the profiling session; fixed bit-identically on RD `06a8b3e8`, which was not cherry-picked here, so the dense start-up column is the unfixed one). The checkerboard path removes it. Per-sweep gain comes from replacing dense N^3 hopping products in the wraps by bond products; the gain grows with N because the hopping is a growing share of the sweep. For beta = L (production) the sweep has 7-14x more slices than these timings, the ratios per sweep stay valid, the start-up does not matter any more.

## Not done / limits
- Trotter shift at U = 5.25 only bounded (L = 4), no L = 8 run.
- Speed with HDF5/GPU only at beta 2-4, 3 bins, not at beta = L, not with Nwrap 20-30.
- Dense baseline at L = 56 without the `06a8b3e8` start-up fix.
- Tools: `rd_tools/hopcb_run.py`, `hopcb_batch.sh`, `hopcb_ana.py` (Mac runs), `job_hop*.sh` (SuperMUC); data in `/private/tmp/claude-501/h` (Mac, not kept) and `$SCRATCH/qcf_rd_hopcb/run_L*_569130` (SuperMUC).
