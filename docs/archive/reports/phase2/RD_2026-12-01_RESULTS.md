# R&D results 2026-12-01: GPU speed-ups for the space-time point defect runs (Max 1550)

Owner request (1 Dec 2026): the R&D sessions of the day send their results here because they are useful for CG-ALF.
All experiments start from `production-QCF-pinning` (= `Code-modularity-GPU` + Jakob's space-time point defect) and run on
R&D branches `production-QCF-pinning-*` that will **not** go to master. The branches are local (worktrees
`~/Documents/_WORK/Projects/QCF/ALF-*`), not pushed to the fork; commits named below exist only there until pushed.
Input: `jakob_params` (Hubbard, pi flux, h0 = 1, N_FL = 2, beta = L), SuperMUC-NG Phase 2 (Max 1550) unless stated.
Reusable lessons go to `docs/ai/LEVERAGES.md` (rows 14-20) and `KNOWN_ISSUES.md` (QCF1-QCF5).

| # | Experiment | Branch | Session | Status |
|---|---|---|---|---|
| 1 | Device observables with the one-slice pin; Nwrap / N_delay / layout tuning; CholeskyQR2 | `-RD` 59a71e84, `-cholqr` 8e09efd9 | Merge Jakob backup and analysis script | results below |
| 2 | Shifted CholeskyQR3, device Cholesky, device pivot | `-cholqr3` 758face3 | Shifted CholeskyQR3, device Cholesky, device pivot | no gain worth keeping |
| 3 | Mixed-precision wraps (FP32 wraps, FP64 stabilisation/G, `ALFRD_MIXED`) | `-mixedprec` dc904274 | Mixed-precision wraps | no: Precision Green fails at every Nwrap |
| 4 | Particle-hole map: attractive U, real fields, 1 flavour | `-phmap` 26f2c7cb | Particle-hole map: attractive U, real fields, 1 flavour | exact, but no: 100-320x variance |
| 5 | Adaptive Nwrap with hysteresis control | `-adaptnwrap` ebf56351 | Adaptive Nwrap with hysteresis control | works; -15 % (defaults) to -29 % (relaxed) vs Nwrap 10 at L = 28; thresholds: owner |
| 6 | Walker batching on the GPU line (T12 / I1) | `-walker` 759f34f5 | Walker batching on the GPU line | walkers per process work (identical); batching not built: cannot beat 4 processes/tile |
| 7 | Checkerboard hopping with Jakob's pin + Trotter check | `-hopcb` 6a02f9c3 | Checkerboard hopping with Jakob's pin + Trotter check | correct, 1.23-1.39x at L >= 40, but Trotter shift: not for chi_m production |
| 8 | Exact hopping exponential by FFT (pi flux) | `-hopfft` dbc38216 | Exact hopping exponential by FFT | works, identical configurations; 1.15-1.3x per sweep |

## 1. Main session: device observables, tuning, CholeskyQR2

**Device observables with the pin** (`production-QCF-pinning-RD` 59a71e84): device `SpinZ_localtau` (Obs_local(2)) and the
time-dependent Symm half step in `gpu_obs_mod`, so Jakob's one-slice pin no longer forces the host observables. Mac: confout
identical to the CPU path, observables <= 6e-14. Cost removed: host observables 188.5 s/sweep at L = 28 (1 chain/tile).

**Tuning, L = 28** (HDF5, 4 processes/tile with `ZEX_NUMBER_OF_CCS=4`, device observables), s/sweep/chain:

| Setting | s/sweep/chain |
|---|---|
| untuned | 37.5 |
| old production tuning | 24.1 |
| Nwrap 10, N_delay 32, 3 threads | 26.9-29.2 |
| Nwrap 20 | 23.3 |
| Nwrap 20 + N_delay 64 | 21.4 |
| Nwrap 30 | 19.6 (Precision Green 3.5e-10 after 4 sweeps) |
| 1 thread | 39.5 |

N_delay 64/128 alone: no gain; 6 threads = 3 threads. `ALFSH_ASYNCBLK` / `BLKFUSE` / `BLKPF` are already on by default.

**Tuning, L = 40** (beta 40), s/sweep/chain: Nwrap 20 217, Nwrap 30 197; Precision Green already 3-7e-9 after 3 sweeps, so the
usable Nwrap is ~15-20. 4 processes/tile beat 2/tile by ~20 %; N_delay 32 is 15 % slower than 64. Cost L 28 -> 40 scales ~L^6.5.

**CholeskyQR2** in `dev_decompose` (`production-QCF-pinning-cholqr` 8e09efd9, `ALFRD_CHOLQR=1`, ported from `rd/cgalf-stab`,
`la_zpotrf` via oneMKL SYCL potrf, CGR phase from LU): Mac L = 8 confout identical to QR at Nwrap 10/20, 0 Cholesky failures.
Max 1550: 0-5 % faster at L = 28, slower at L = 40; at Nwrap 56, 99 of 100 Cholesky factorisations fail. Not worth it here
(same verdict as LEVERAGES row 5 on the H100).

**Hopping with the pin: start-up bug found and fixed.** With Jakob's pin the hopping is ONE dense N x N operator (exact
exp(-dtau T); `Checkerboard` is ignored). Its exponentials in `Op_exp` (Kahan-summed, single-threaded N^3 triple loop, 4 calls per
flavour, from `CmplxExpOpT_init` <- `Hop_mod_init`) took ~13 min at L = 56 (N = 3136) on every start: this, not the sweeps, was the
"12 min wall for 34 s CPU" seen first (`ALF_GPU_HOPD=1` changed nothing). Fix 06a8b3e8 on `production-QCF-pinning-RD` (local):
the same loop OpenMP-parallel over columns J, summation order per element unchanged, bit-identical (Mac L = 8: 1 vs 4 threads
identical, confout identical to the old code). L = 56 start-up now ~20 s (1 chain/tile). Relevant upstream: any large dense
non-diagonal operator hits this (LEVERAGES row 18).

**L = 56 timing** (job 569132, beta 4 = 40 slices, Nwrap 20, N_delay 64, device observables, HDF5), s/sweep/chain (node sweeps/s):
1 chain/tile 12 threads 50.4 (0.159); 2/tile 6 threads 75.9 (0.211, best); 4/tile 3 threads 172.5 (0.186). The best chains per
tile drops from 4 (L = 28/40) to 2 at L = 56. Scaled to beta = 56: ~12-18 min per sweep per chain. Cost per slice ~L^6 from L = 28 to 56.

**Physics fact:** with `Mz = .F.` the HS vertex factors are complex (measured, `~/Documents/_WORK/Projects/QCF/hs_phase_L4/HS_PHASE_REPORT.md`);
real arithmetic needs `Mz = .T.` (or the particle-hole map, experiment 4).

**Operational lessons (SuperMUC-NG Phase 2):**
- Never time text-output (non-HDF5) builds: at L = 28 with 32 processes the per-bin text output (confout + 12 MB SpinZ_localtau
  per bin) costs minutes per bin on GPFS. HDF5 binaries need `module load hdf5/1.14.5-intel25` at run time.
- Test partition: max 4 nodes per job, ~3 jobs per user. Bundle runner `$SCRATCH/qcf_bundle/job_bundle.sbatch`; `srun` needs
  `--cpus-per-task=224` (112 counts hyperthreads and gives only socket 0).
- Mac (gfortran, GPU=host): libgomp deadlock with `OMP_NUM_THREADS=2` (KNOWN_ISSUES QCF1).

## 2. Shifted CholeskyQR3, device Cholesky, device pivot
Branch `production-QCF-pinning-cholqr3` (commits 203a83bc device pivot sort, 30cd9655 device blocked Cholesky `ALFRD_DEVPOTRF=1`,
0e9b67e6 shifted CholeskyQR3 `ALFRD_CHOLQR=3`, c986cd15 timers `ALFRD_PROF=1`, 63df52fb, report 758face3 `docs/archive/reports/production-QCF-pinning-cholqr3/docs/ai/phase2/CHOLQR3_RD.md`).
Configurations identical to the QR path at L = 8/16 (Mac and GPU, h5diff), 0 Cholesky failures.

L = 28, s/sweep/chain (Precision Green max), 6 sweeps from a random start (not thermalised); Nwrap 10-40 ran under the old bundle
runner that saw only socket 0, so compare within a row only:

| Nwrap | QR | CholQR2 | CholQR3 |
|---|---|---|---|
| 10 | 33.5 (5.9e-11) | 30.6 (3.4e-11) | 34.0 (3.1e-11) |
| 20 | 23.2 (1.4e-10) | 23.6 (8.1e-11) | 24.0 (1.1e-10) |
| 30 | 21.7 (1.7e-9) | 21.4 (8.8e-10) | 22.7 (7.8e-10) |
| 40 | 20.0 (1.9e-8) | 19.9 (4.9e-9) | 20.8 (1.1e-8) |
| 56 | 16.9 (8.5e-7) | 17.9 (8.5e-7; 119/120 fell back to QR) | 16.7 (1.3e-6; 0 fallbacks) |

Decompose: QR 62-65 ms, CholQR2 22-29 ms, CholQR3 32-40 ms; the CGR LU phase takes 10-20 ms of it back. A free decompose would
save at most 1.8 / 3.5 / 7.3 s per sweep at Nwrap 40 / 20 / 10. Stabilisation is 4-16 s of 18-34 s per sweep; ~15 s/sweep lies
outside it (G wraps per slice, submatrix updates, measurements). Own device Cholesky: as fast as oneMKL potrf (2.9/4.2/5.5 ms at
N = 576/784/1024) but wrong on the GPU, so refused in oneMKL builds (cause: KNOWN_ISSUES QCF3).
**Verdict:** no gain worth keeping; Nwrap > 40 is limited by the wrap precision, not by the decomposition.
Lessons: profile first; shifted CholQR3 removes the CholQR2 fallbacks at large Nwrap but costs ~10 ms per decompose; HDF5 builds
write `confout_0.h5` (compare with `h5diff -q`, not `cmp`); a benchmark inside the program must save and restore the RNG seed.

## 3. Mixed-precision wraps
Branch `production-QCF-pinning-mixedprec` (9c42e460 `ALFRD_PROF` timers + `ALFRD_MIXED` emulation, 8ccac6b0 rd_tools, report
dc904274 `docs/archive/reports/production-QCF-pinning-mixedprec/docs/ai/phase2/MIXED_PRECISION_RD.md`). `ALFRD_MIXED` bit mask (0 = unchanged): bit 1 UDV propagation of the
stabilisation interval, bit 2 hopping wraps of G, both with complex FP32 storage, emulated by rounding every hopping/Op_V kernel
output of `gpu_wrap_mod` to complex FP32 (bitwise what FP32 storage + FP64 arithmetic stores). QR/CGR, G in the updates, ratios
and observables stay FP64.

Precision Green max, worst of 8 chains, 4 sweeps, L = 28, N_delay 64:

| Nwrap | FP64 | bit 1 | bit 2 | bits 1+2 |
|---|---|---|---|---|
| 1 | 4.6e-11 | 1.5e-5 | 2.0e-5 | |
| 5 | 1.1e-11 | 1.8e-5 | 4.1e-5 | 6.0e-5 |
| 10 | 5.9e-11 | | | |
| 20 | 5.4e-11 | 3.5e-4 | 1.1e-3 | |

L = 8 the same (Nwrap 1: 3e-5): every slice of the stored chain carries an FP32 rounding, independent of Nwrap.
Speed ceiling: on the Max 1550 FP32 and FP64 vector rates are equal; cgemm/zgemm 1.1-1.25x, FP32/FP64 checkerboard bond kernel
1.23x at 4 processes/tile; the wraps are memory-bound and 29 % of a sweep, so <= ~5 % even if FP32 were accurate.
**Verdict:** no (CG-ALF idea I4 on the Max 1550). The accuracy result also holds on GPUs with an FP32/FP64 gap.
Phase profile (`ALFRD_PROF=1`, L = 28, Nwrap 20, 4 chains/tile): observables 22.5 %, CGR 19.2 %, hopping wrap of G 18.5 %,
decompose 16.6 %, local updates 13.0 %, UDV propagation 10.3 %; at Nwrap 10 decompose + CGR 59 %.
With 4 processes per tile one memory-bound N^2 kernel runs ~12x slower than alone (30 -> 370 us): the lever for the hopping wrap
and the UDV propagation is kernel fusion or batching in FP64, not FP32. Device observables apply Symm as 2 dense N^3 ZGEMMs per
flavour per measured slice (only FP32-safe large part, ~1-2 % gain). Open: `ALF_GPU_HOPD=1` (needs `ALF_GPU_DEBUG=1`) takes the
`hopd_left` branch yet gives bit-identical results and no hopG time change, Mac and Max 1550; not understood.

## 4. Particle-hole map: attractive U, real fields, 1 flavour
Idea: `docs/archive/manager/IDEAS.md` (2026-12-01), `docs/archive/reports/production-QCF-pinning/docs/ai/rd_ideas/PH_MAP_REAL_8X.md` on `production-QCF-pinning` 25da99f1 (local).
Branch `production-QCF-pinning-phmap` (f833c9b2 code, 26f2c7cb report `docs/archive/reports/production-QCF-pinning-phmap/docs/ai/phase2/PH_MAP_RD.md`, scripts `docs/ai/phase2/ph_map/`).
Built: c_{i,dn} -> (-1)^i c^dag_{i,dn}; repulsive pi-flux model (U > 0, N_FL = 2, Mz = F) runs as ham_U = -U, N_FL = 1, N_SUN = 2,
real HS fields, weight det^2; pin -> -h0 n_0 for both species; SpinZ_local(tau) measures n_up + n_dn' - 1 on host and device.
Guards: N_SUN = 2, chem = 0, even square lattice, real hopping. Real arithmetic (step 6) not built.

Exact: U = 0, L = 4/8 SpinZ_localtau diff 1.6e-14 / 3.8e-14 (CPU), 2.2e-14 / 3.0e-14 (GPU=host); U = 5.25, L = 4, beta 4 energies and
chi within 2 sigma. Key fact: ALF's original model with Mz = .T. gives the bit-identical Markov chain to the mapped N_FL = 1 run,
so the map is the Mz decoupling with one flavour removed, and the variance comes from the real (Mz) channel.
Variance of chi_m (var x 2 tau_int relative to the original): L = 4 raw 1150x, flip-partner estimator 108x, h0 = 0 control variate
118x; L = 8 raw 2800x, flip-partner 320x (no bias: 12.6 +- 2.6 vs 13.04 +- 0.32), control variate 366x (exact Python DQMC).
Speed (job 569034, Max 1550, 4 processes/tile, L = 28, beta 8, s/sweep/chain): original Nwrap 10 6.23, Nwrap 20 4.89; mapped Nwrap 5
4.99, Nwrap 10 3.31: 1.9x at equal Nwrap, only 1.0-1.25x at an Nwrap the mapped model can use (Precision Green max mapped
L = 28 beta 28 Nwrap 3/4/5: 3.4e-6 / 1.8e-5 / 2.1e-4; original Nwrap 10 2.2e-10; rare spikes, means 1e-11..1e-8, not investigated).
**Verdict:** 100-320x more variance per sweep against <= ~8x speed; at equal compute (L = 8) the original's error bar is ~15-36x
smaller. Nothing for production.

## 5. Adaptive Nwrap with hysteresis control
Branch `production-QCF-pinning-adaptnwrap` (470944ec code, ebf56351 report `docs/archive/reports/production-QCF-pinning-adaptnwrap/docs/ai/phase2/ADAPTIVE_NWRAP_RD.md`, traces
`docs/ai/phase2/adaptnwrap_runs/`). New `Prog/nwrap_adapt_mod.F90`, off by default (`Nwrap_adapt = .F.`). Feedback: largest
Precision Green of one sweep (all stabilisations, flavours, walkers of the process). At the start of the next sweep, step
s = max(1, Nwrap/8): PG > hard (1e-8) -> ban that Nwrap, Nwrap -= 2s; PG > high -> -s; PG < low for k_up sweeps -> +s; else keep.
A change re-lays out the stabilisation points (`Walker_relayout`, `gpu_stab_relayout`; stacks allocated once for Nwrap_min).
Fields, G, phase, RNG untouched; one controller per MPI rank; `Nwrap_log_<rank>` per sweep + summary in info. Refused with Ltau = 1,
global moves, Langevin/HMC/MALA, tempering. Defaults low 1e-11, high 1e-10, hard 1e-8, k_up 2. Unit test 66-nwrap-adapt.
Correctness: off and on-with-fixed-range bitwise identical to 59a71e84 (Mac L = 8; Max 1550 L = 8/16 h5diff); active controller:
configurations identical to fixed Nwrap 10, observables < 1e-10.

Max 1550, jakob_params, Ltau 0, N_delay 64, <= 85 sweeps from a random start (L = 28 4 chains/tile, L = 40 1 chain/tile):

| Setting | L = 28 | L = 40 |
|---|---|---|
| fixed Nwrap 10 | 23.5 s | 77.6 s (PG 3.0e-9) |
| fixed Nwrap 20 | 17.5 s | 51.3 s (PG 1.3e-8, over the limit) |
| adaptive, defaults | plateau 16 (U 5.25), 12 (U 8, still falling); 19.5-20.4 s; PG < 1e-9 | floor 8, 85-96 s, PG <= 9.5e-10 |
| adaptive, relaxed (1e-10 / 1e-9) | plateau 24-31, 16.3-16.9 s (-29 % vs Nwrap 10); 3 hard events at U 5.25 | plateau 14-16, 61.8 s, PG 6.8e-9 |

Re-layout ~2-3 s (L = 28), 12-20 s (L = 40) per change. Noise: the single-chain sweep-max PG is heavy-tailed and not monotonic in
Nwrap (single sweeps 10-100x above typical; L = 28 U 8 fixed 28: 1.4e-7, fixed 20: 3.7e-10): a fixed Nwrap gives no guarantee either.
Open (owner): thresholds (3e-11 / 3e-10 untested), a long thermalised run with the controller, optional dropping of a bin with a
hard event. Test chains on a tile shared seeds; tail statistics need independent seeds.

## 6. Walker batching on the GPU line (T12 / I1)
Branch `production-QCF-pinning-walker` (78db7d73, c13afbb3, 10116675, 759f34f5; report `docs/archive/reports/production-QCF-pinning-walker/docs/ai/phase2/WALKER_BATCHING_RD.md`;
bench scripts `docs/ai/phase2/walker/`; an empty stray `docs/ai/phase2/walker/bench.py` is in the last commit).
Changed: `jakob_gate.py` (new identity gate), `walker_gate.py` fixed (template set N_walkers = 1 after the gate's line, so the gate ran
one walker), per-bin "Bin wall time" in `main.F90`, host wall timers of the device update path, Intel guard for N_walkers > 1 removed.
Single-walker arithmetic untouched.
Identity: confout byte-identical per walker vs separate runs, observables ~5e-15: Mac GPU=none/host N = 1/2/4/8 x Symm T/F x h0 0/1
(16/16); walker_gate 9 models with restart 9/9 (GPU=host); Max 1550 N = 1/2/4 (6/6). ctest GPU=host 177/179 (2 fail identically on
59a71e84).
Speed, L = 28, one tile, s per chain-sweep: 1 process / 1 walker 18.7; 1 process / 4 walkers 18.7 (no gain, sequential);
4 processes/tile 6.4 (2.95x); 1 process 14 threads 9.5. 4 processes x {1,2,3,6} threads: 0.156 / 0.19 / 0.208 / 0.219
chain-sweeps/s per tile. Node-to-node spread up to 30 %.
Why: 15.4 of 18.7 s depend on the number of stabilisations; oneMKL zgeqrf runs as a hybrid with host panels
(`geqrf_wy_lookahead_hybrid`), 60 % of host cycles in MKL host kernels; the 4-process gain comes from four sets of host threads.
Batching update/wrap kernels touches at most ~15 % of node throughput.
**Verdict:** batching not built. Revisit when the QR is device-only (or with `geqrf_batch` on the device, untested: a standalone SYCL
bench failed at Level Zero init). N = 8 on the Intel device not run.

## 7. Checkerboard hopping with Jakob's pin + Trotter check
Branch `production-QCF-pinning-hopcb` (057ad28c code: checkerboard hopping with the pin as the last time-dependent element;
`ham_pin_dense = .T.` restores the dense path; report 6a02f9c3 `docs/archive/reports/production-QCF-pinning-hopcb/docs/ai/phase2/HOP_CHECKERBOARD_RD.md`).
GPU vs CPU path, same seed: identical configurations, chi to 3e-13.

Trotter error at U = 0, (chi_cb - chi_dense) / chi_dense for dtau 0.1 / 0.05 / 0.025: L = 4 -2.7e-4 / -7.6e-5 / -2.1e-5; L = 8
-8.7e-4 / -2.4e-4 / -6.4e-5 (scales as dtau^2, ratios 3.6-3.8). The production error bar at L = 4 is 4.4e-5, so at dtau 0.1 the shift is
~6x the error bar (L = 8: 0.3 sigma of 0.3 %). U = 5.25, L = 4 (117500 bins per arm): chi diff -2.5e-4 +- 6.8e-4 relative, energy diff
0.0145 +- 0.0105, no difference resolved (bound ~1.6e-3); L = 8 not run.

Max 1550 (4 chains/tile, L = 56 2/tile; beta 4/4/2), s/sweep/chain dense -> checkerboard: L = 28 5.3 -> 5.2 (1.02x), L = 40 26.5 -> 21.6
(1.23x), L = 56 79 -> 57 (1.39x). Start-up before the first bin: L = 28 12 -> 2 s, L = 40 125 -> 2 s, L = 56 740 -> 3 s (against the
unfixed dense `Op_exp` start-up; with the parallel `Op_exp` of section 1 the dense start-up is ~20 s at L = 56).
**Verdict:** correct and faster for L >= 40, but it changes the Trotter error against all production data (exact dense hopping).
Keep dense for chi_m production; checkerboard only if the owner accepts a dtau extrapolation. The exact alternative is section 8
(same configurations as dense, 1.15-1.3x).

## 8. Exact hopping exponential by FFT (magnetic Bloch basis)
Branch `production-QCF-pinning-hopfft` (90ff03f8 feature `ALFRD_HOPFFT=1`, new `Prog/gpu_hopfft_mod.F90`, hooks in `gpu_wrap_mod`
dense_left/right and `gpu_obs` symm_apply; d7fe6a00 cherry-pick of the parallel `Op_exp` 06a8b3e8; b457ad83 bench switch
`ALFRD_HOPFFT_BENCH=1`; report dbc38216 `docs/archive/reports/production-QCF-pinning-hopfft/docs/ai/phase2/HOP_FFT_RD.md`).
Derivation: sites I-1 = a + L b (a = y fast); pi flux in Landau gauge: x bonds carry (-1)^y, y bonds 1, boundary phases 1 for
even L, so T commutes with translations (2 along y, 1 along x). exp(-dtau T) = F^H D F, F = DFT over magnetic cells, D = 2x2
blocks, computed at set-up from the STORED dense matrices (mat, invmat, both half steps); periods found automatically.
Applying it = 4 GEMMs with inner dimension L + 1 block kernel (32 N^2 L flops instead of 8 N^3); no FFT library.
Identity: device chain on the identity vs stored matrix <= 1.6e-15 (L = 4-16, Mac), 1.3e-14 (L = 28, Max 1550). Same seeds dense vs
FFT: configurations bitwise identical (Mac L = 8/16, 12 sweeps; Max 1550 L = 16/28/40/56), observables <= 9.4e-13 relative,
Precision Green not worse.

Per application (N x N, 1 chain/tile, Max 1550), dense ZGEMM vs chain, ms:

| L | 16 | 24 | 28 | 32 | 40 | 48 | 56 | 64 |
|---|---|---|---|---|---|---|---|---|
| dense | 0.025 | 0.124 | 0.273 | 0.45 | 1.75 | 5.5 | 13.6 | 29.6 |
| FFT chain | 0.100 | 0.153 | 0.215 | 0.25 | 0.57 | 1.1 | 2.1 | 4.8 |

Crossover L ~ 26. Per sweep (s/sweep/chain, Nwrap 10, N_delay 64, 4 chains/tile; L = 56 2/tile): L = 16 beta 4 2.49 -> 2.08,
L = 28 beta 4 4.90 -> 4.22, L = 40 beta 4 28.4 -> 21.8, L = 56 beta 2 47.3 -> 39.6 (1.15-1.3x). The hopping is only ~15 % of a sweep.
Not tested: Ltau = 1, MPI/tempering, N_walkers > 1, production-length beta = L runs.
**Verdict:** worth keeping for the pinned pi-flux production at L >= 28 after those tests (LEVERAGES row 20).

## Cross-cutting conclusions (so far)
- On the Max 1550 at L = 28 the levers are the number of stabilisations (Nwrap) and host-side parallelism (processes per tile),
  not FP32, not CholeskyQR, not walker batching. oneMKL geqrf is host-assisted, which is why 4 processes/tile win.
- Nwrap: fixed 20 (+ N_delay 64) is the safe production choice at L = 28; at L = 40 ~15-20. The adaptive controller gets -15 to
  -29 % but needs owner-chosen thresholds and a long thermalised run.
- Next candidates: a device-only QR (SYCL Householder from `-team-sycqr`, idea in IDEAS.md), kernel fusion of the memory-bound
  N^2 kernels, and the dense hopping element in the sweep (experiments 7, 8); its start-up cost is fixed (section 1).
