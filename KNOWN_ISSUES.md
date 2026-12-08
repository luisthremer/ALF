# Known issues

Open and recently fixed problems of this branch line (`Code-modularity` and the branches cut from
it). Every entry: where it applies, symptom, cause, status, and the branch or commit of the fix.
New findings of the bug hunt (docs/ai/phase2/ROADMAP.md, P2.8) are added here first.

Classes (owner rule 2026-11-26, AGENTS.md "Working mode"): **A** silently wrong results in the current code path or a
production configuration (or a guard hiding them) — fixed at once as its own feature; **B** real bug elsewhere —
fixed in a batch after each phase merge; **C** cosmetic or theoretical — fixed when the code is touched.

## Index

| ID | Issue | Class | Status |
|---|---|---|---|
| AN1 | Analysis modules with no user (found in ticket ALF#7 by searching every `use` in `Prog/`, `Analysis/`, `Libraries/`, `testsuite/`): `Analysis/maxent/fourier_mod.F90` (`Fourier`), `histograms_mod.F90` (`Histograms`), `histograms_v2_mod.F90` (`Histograms_v2`) and `log_mesh_mod.F90` (`Log_Mesh`, used only by `Histograms_v2`). Kept, not deleted; the analysis Makefile still compiles them (`OBJS_UNUSED`) so they do not rot | C (dead code) | open (decision to delete is the owner's) |
| M7 | Phase update overflow for extreme R | C | open (from code reading) |
| PO1 | `Predefined_Obs_{eq,tau}_SpinMz_measure`: the file-name check stops only if all three names (`SpinZ`, `SpinXY`, `SpinT`) are wrong (`.and.` where `.or.` is meant), so one wrong name passes silently | C | open (found in ticket #13; behaviour kept on purpose, the refactor must not change it) |
| HE1 | HMC alone (no Global_moves, no Sequential) on the continuous-field Hubbard model is not ergodic: melmac check 4x4, U = 4, beta = 4, dtau = 0.1, Leapfrog 5, Delta_t 0.1, 6 seeds: energy z = 5.3 against a sequential-update reference, per-seed kinetic energies -20.72 .. -21.07 at +-0.015, one seed aborted "unstable". Since `cm/feat/small-bugs-2` a start-up warning (stderr and info file, no stop) when HMC runs without Sequential and without Global_moves. Data on melmac: `~/work/lforces_check`, `S_seq_*` against `A_fix_*`. **Cause confirmed (#106, 2026-12-08, MacBook GNU noMPI):** Mz decoupling at mu = 0 on a bipartite lattice has weight det_up^2 / det(B_up) > 0 with det_up = det(1 + B_up) real, so det_up = 0 is a wall of codimension 1 and MD cannot cross it. An instrumented build (sign of det_up after every HMC step) at the HE1 point (4x4, U = 4, beta = 4): HMC alone 2 x 5000 steps and HMC + Sequential (Amplitude 1) 5000 steps always det_up > 0; HMC + Global_moves (world-line flip of one site) 26 sign changes, det_up < 0 on 2.9 % of the steps. Ring of 4 sites, U = 4: no det_up < 0 at beta = 1 and 2, 3.4 % at beta = 5, 4.1 % at beta = 10. So the advice "Sequential" in the warning is not enough on this evidence; Global_moves is what crosses. **Effect is small and HE1's first z was too large:** with errors from 20 blocks (bin-level errors are 3-4x too small here) HMC alone at the HE1 point, 3 x 40000 sweeps: Ener -12.814 +- 0.013, Kin -21.019 +- 0.019 against the discrete-field run (type-2 HS, same Trotter, differs from the Gaussian by 7e-5 in the effective U) -12.868 +- 0.007, -21.014 +- 0.004: Ener 3.7 sigma high, Kin fine. The HE1 reference itself was unreliable: continuous-field Sequential alone, 3 x 10000 sweeps, Ener -13.13 +- 0.11, -13.14 +- 0.12, -12.65 +- 0.05. On the 4-site ring the bias is below the noise of 20000 sweeps (beta = 5: HMC alone -1.975 +- 0.026, -1.979 +- 0.024 against exact -2.025). Test: `testsuite/Exact.tests/hmc_vs_exact.py` (ctest `exact-hmc-vs-exact`, control `exact-hmc-control-U`) against the Fock-space reference `ref_hubbard_fock.py`: HMC alone where no wall is in the way (beta = 1) and HMC + Global_moves across the wall (beta = 5) are exact. No test that fails on today's code: the HMC-alone bias needs ~1e5 sweeps of a 4x4 lattice to show at 4 sigma, too long for ctest and the gate | B until the owner decides | open, cause confirmed in `cm/fix/106-hmc-ergodicity` (b16a37b7); owner decision: (a) warn also for HMC + Sequential without Global_moves and advise Global_moves, (b) stop, or (c) add a wall-crossing move to HMC; use HMC with Global_moves |
| T15-1 | Hubbard on the periodic 2-site chain (`N_leg_ladder`, `L1 = 2`, `L2 = 1`): `Kin_scal` (and so `Ener_scal`) is twice the free-fermion value. At U = 0, beta = 1, mu = 0, t = 1: `Kin_scal` = -1.8485, exact for the hopping matrix of the code (one bond, eigenvalues +-1) -0.9242. The observable sums the bond list over both lattice sites, and for L1 = 2 the bond I -> I + a1 appears twice (I = 1, 2); the hopping matrix has the bond once. Found by the T15 enumeration test (a 2-site chain was the first reference; the test uses a 4-site ring instead). **Upstream: same** (checked 2026-11-30: `Predefined_Hoppings_Compute_Kin`, `Prog/Predefined_Hop_mod.F90:1930-1944` on master 224d0aa1, is identical code; master's Hubbard at L1 = 2, L2 = 1, U = 0, beta = 1, Checkerboard F gives `Kin_scal` = -1.84846863, the same as this line); issue text in `docs/ai/phase2/upstream_issues/small-bugs-2.md`, not filed | C (unphysical size, L = 2 periodic) | open (not fixed, class C) |
| M8 | Code-modularity not bitwise identical to master (1e-14); global-tau threshold changed | B | threshold fixed in `cm/fix/107-m8-master-equivalence` (6dccb12b); the 1e-14 differences are rounding, cause found, kept by decision (ticket #107, see detail) |
| Z9 | Size limits: Ndim^2 in default integers, O(N^2) lattice tables | C | partly fixed in `cm/feat/cbugs-1` (fb71281d: Green function guard, UDV MPI exchange); lattice tables and `N_op*Ltrot` MPI count open, see the entry |
| MAC1 | macOS: Homebrew reference LAPACK/BLAS 3.12 aborts Kondo 12x12 (G difference 107, Accelerate and OpenBLAS fine) | C | investigated in `cm/feat/cbugs-1`: **not an ALF bug**. Homebrew `lapack` 3.12.1_1 (gfortran 16.2) ZGEQR2 (so ZGEQRF, small-n ZGEQP3) returns a non-unitary Q for a random 4x4 matrix in a stand-alone Fortran program (`docs/ai/phase2/mac1_zgeqr2_repro.f90`, no ALF code): Q^H Q - 1 ~ 0.5 instead of 1e-16, and the library routine differs from the same sequence of its own ZLARFG + ZLARF calls, which are correct. Accelerate and OpenBLAS give 1e-15. Open as an environment problem: use Accelerate (default) or OpenBLAS on the Mac. Cause inside the Homebrew build not analysed (no LAPACK source rebuilt). See `docs/ai/phase2/MAC_ACCELERATE.md` |
| G4 | `stp/production-mpi-intel-*` tags (Intel production on gpu-port): raw-product LU determinant phase at every CGR | C | open, tags only (production L <= 44); not on the CM line |
| R2 | GPU=amd (gfortran 14 amdgcn offload): CM's OpenMP target kernels give wrong results in full runs, depending on layout and timing (OpenMP permutation kernels of gpu_stab_mod at 6x6; device `la_zgetrf` in the CGR of the LU check mode: wrong tau observables (Precision tau 2e-3, silent), NaN G, libgomp mapping fatal, GCN queue error); correct in isolation | A (GPU=amd only; CUDA and GPU=host not affected) | open, investigating, root cause unknown. Mitigation in feature `gpu-amd`: HIP replacements mandatory on GPU=amd (`generic_kernels = .true.` debug only), CGR-phase LU of the debug modes on host LAPACK, broad default-path verification |
| R4 | GPU=amd, `STABLOG` (`LOG`) build, SU(2) Hubbard (`N_SUN = 2`, `Mz = F`) with `Ltau = 1`: `SpinZ_tau` is written with NaN (1632 of 1668 lines) on the device path, exit code 0; `Green_tau`, `Den_tau` and every equal-time file are clean; the same binary with `ALF_GPU_DISABLE=1` is clean. 10 of 10 SU(2) / N_SUN-2 cases of the LOG table (4x4, 6x6, ladder, bilayer, complex hopping, symm F, delayed 16, continuous) fail the same way; Mz (N_FL 2) LOG cases and the default (non-LOG) build pass. Found by P2.5 run `p25_runs/results_amd.tsv` (`LOG/hub-su2-4x4`, tip 1d4951bd, MI210); reproducer `p25_runs/repro_amd_log_su2.sh` | A (GPU=amd only, silent) | open; not fixed in P2.5 (docs/harness only); family of R2 |
| R5 | GPU=amd, `STAB3` build, Hubbard (`Mz = T` and `Mz = F`, 4x4, `Ltau = 1`, standard / delayed / submatrix): `Green_tau` is written with NaN (1634 of 1668 lines), the run ends normally; `ALF_GPU_DISABLE=1` is clean; Kondo, tV, Spin_Peierls under STAB3 pass (also tV with `Ltau = 1`). Found by feature `rf-amd` (`stab3/hub-mz-4x4`, `stab-mz-4x4`, `stab-su2-4x4`, MI210, `~/p2_amd/rf/out`); same family as R4 | B while GPU=amd refuses STAB3 (A if it is lifted) | open; STAB3 stays refused on GPU=amd (reason names R5) |
| R6 | GPU=amd, global tau moves, Hubbard `Mz = T` 4x4 (`mz-gtau-N3`, `mz-gtau-range`, `-delayed-N4`, `-submatrix-N4` of `p26_runs/cases_rf_intel.py`): the run stops with "This calculation is unstable and therefore aborted" (G difference 21 > 10), exit code 3; `ALF_GPU_DISABLE=1` and GPU=host/nvidia/intel pass; Z2_Matter global tau and `mv-global-tau` (N_Global_tau 1) pass, so the failure is in the random-update / placement path with several moves, not reproduced further | B (stops, no wrong data; GPU=amd refuses global tau moves) | open; global tau moves stay refused on GPU=amd (reason names R6) |
| G7 | GPU line: the device stabilisation (column-norm pre-pivoted QR, all device paths and GPU=host) moves Mz SpinXY/SpinT equal-time correlations at L >= 24 by ~1e-8 relative against the CPU path (ZGEQP3); CPU with -DQR_PREPIVOT 4.3e-9, GPU=host 6.6e-9, CUDA/AMD/gpu-port of the same order; not a backend bug. The e2e tolerance (100 x Precision Green mean) is too tight there: it needs size scaling for Mz | C | open (property of the algorithm; tolerance rule to be scaled in step 3). Interim rule since feature `p26-g10`: `gpu_e2e.py` accepts max(1e-11, 100 x Precision Green mean, Precision Green max) of the CPU run (only the CPU run's max: with the GPU run's max G10 would have passed). Case `sp-standard` (Spin_Peierls 12x12) has an absolute floor of 5e-10: CI runners give Part_scal 2.2e-10 where melmac gives 2e-11 (run 46033748753, tolerance 1.5e-10; `confout` identical): round-off at the tolerance edge, not a defect. Ratio rule (found in `p26-langevin`): the Precision Green GPU / CPU ratio of `pgratio.py` needs an absolute floor too: lang-mz-12x12 2.31 (8.9e-13 vs 3.9e-13) and lrc-lang-12x12 2.68 (1.2e-14 vs 4.6e-15) are ratios of numbers near machine precision, not G10; ignore the ratio when both means are < 1e-12 (with the P2.4 step 3 tolerance rule) |
| G9 | GPU line, H100 (GPU=nvidia): Kondo 8x8 bilayer (Ndim 128), every scheme: Dimer_tau of the GPU path differs from the CPU path by 1.26e-11, above the floor 1e-11 of the e2e rule (confout identical, Precision Green mean 7e-14); GPU=host and the 4x4 cases are within it. Max 1550 (GPU=intel, job 566852): 6.61e-10, every scheme (Den_tau, Greenf_tau 3.9e-11). Cause found (gpu-intel, 2026-11-27): the column-norm pre-pivoted QR itself, not the device or the vendor BLAS: CPU only, GPU=none -DQR_PREPIVOT vs default ifx 5.99e-10, ifx GPU=host 3.28e-10, CPU floor (MKL_CBWR AUTO vs COMPATIBLE) 6.95e-12 (docs/ai/phase2/p26_runs/floor_max1550.txt). The size of the shift depends on the BLAS/compiler (nvfortran 1.26e-11). Same family as G7. GPU=amd (MI210, feature `gpu-amd-p26`): the same Kondo 8x8 cases 1.48e-11; tV 12x12 delayed 16: Pot_scal 1.67e-11 against tol 1.66e-11, while the CPU-only null (same binary, submatrix 16 vs delayed 16, `confout` identical) gives 1.88e-11 (round-off at the tolerance edge); Langevin `lang-su2-4x4` (SU(2) 4x4, continuous fields, `p26-langevin`): round-off enters the next fields and grows with the chain, so the GPU diff reaches 1.5e-10 (H100: Den_eq, Ener_scal; MI210: Pot_scal 5.3e-11 against tol 1e-11) at NSweep 4. CPU-only nulls of the same binary and seeds (Nwrap 10 -> 5): H100 Den_eq 3.6e-10 (GPU 1.6e-10), Ener_scal 1.4e-9 (GPU 6.2e-10), confout 4.0e-10 (GPU 1.8e-10); MI210 Pot_scal 4.4e-11 (GPU 5.3e-11), Ener 2.1e-11, confout 8.1e-12 (GPU 9.8e-12), so the null is as large as the GPU difference: round-off amplification, not a device error. The case runs with NSweep 2 in `cases_langevin.py`; **P2.4 step 3** (campaign `rd/sim-campaign` 828c3cbd, 396 cells, rule `max(1e-11, 100 x PG mean, 30 x null)`, `docs/ai/phase2/GPU_TOLERANCE_RULE.md`): 12/396 cells stay above the rule (worst 2.6x), not hidden by a wider constant: H100 hub-su2 L24 scal 6.7-7.6e-11 against tol 2.9e-11 (2.3-2.6x, std/dly16/sub16), H100 Kondo L8 scal 1.7-1.9e-11 against 1e-11 (1.7-1.9x, 3 schemes), H100 Spin_Peierls L12 scal sub16 1.3e-9 against 9.2e-10 (1.4x), melmac GPU=host Kondo L8 scal 1.1-1.2e-11 (dly16, sub16; 1.1-1.2x), MI210 hub-mz L32 eq 5.4e-9 against 3.1e-9 (1.75x, 3 schemes); GPU-CPU is 43 .. 216x the CPU null in these cells; cause = the pre-pivoted QR (as above, G7 family), list in `docs/ai/phase2/campaign/tol/rule_check.txt` | C | open (the e2e rule is now size-independent; these 12 cells await a QR-level fix or a decision to accept the pre-pivot shift) |
| G12 | GPU=nvidia (A30, nvfortran 26.11), e2e case `sp12-precision` (Spin_Peierls 12x12, standard): Precision Green mean device / host-path = 2.7e-11 / 8.5e-12 = 3.2 against the limit 2.0 of `gpu_e2e.py` (PREC_RATIO); max scaled file difference 1.74e-09, "not decisive". Identical numbers on the base `9ed9918c`, so not caused by `cm/feat/small-bugs-3`; `gpu-state-e2e` fails on the A30 because of this case only (all other cases pass; passes on GPU=host). Same family as G7/G10 (precision ratio floor of the Spin_Peierls type-4 vertices, G10 was 1.1 after its fix), not investigated. Spec #2 (PR #34 review, production builds on the A30): the ratio is 4.17 (3.5e-11 / 8.5e-12) at the integration tip c019aa12; 3.2 at the base 85f38c36 and at every merge up to ced94cff, 4.17 from the #23 merge a75f34dd on; SuperMUC SYCL 0.8 (passes). The ratio is the mean deviation of the wrapped from the recomputed G at the stabilisation points ("Precision Green mean" of the info file), device path over host path of the same binary. Real, not noise: 3 runs each of ced94cff and the tip, interleaved on the same GPU, give 3.2, 3.2, 3.2 and 4.17, 4.17, 4.17. Cause: #23 left the device kernels unchanged (k_site_wrap, k_upd_prep/geru, k_rk_prep/upd identical) and the arithmetic of the ratio and of the accept factors is the same text, but it moved from `site_update` into the new routines `Gpu_local_ratio` / `Gpu_local_accept` (gpu_update_mod), called through the host control flow of Wrapgr_mod; nvfortran `-fast` contracts (FMA) the host scalar expressions there differently (Mat = myexp - Z G(P,P), xv = Delta/(1 + (1 - G(p,p)) Delta), the rank-r factors of `rk_xtri`), so the update factors differ in the last bits and the Spin_Peierls 12x12 type-4 vertices amplify that. Check: with host FMA off (`ALF_FLAGS_EXT=-Mnofma`) both ced94cff and the tip give 1.6e-11 / 1.5e-11 = 1.05 (passes). Round-off of reordered (contracted) host arithmetic, same class as T22-1 Cost of `-Mnofma` (#42, 2026-12-07, A30 production builds PGI MPI HDF5 GPU=nvidia cc80, one rank; PR 65 not merged when measured, so "with" = 73167d6f plus the configure hunk of aebc17df from cm/dev/warp-a30gate (the hunk merged later in ddc7566d), "without" = 73167d6f): Nwrap 10, 5 alternating rounds (base, nofma), s/sweep by the difference of two run lengths, load average 0.8-1.2 (A30 shared; every run held the GPU lock). Host variant (accel `gpu_disable`, whole sweep on the host, same binary): Spin_Peierls 12x12 0.8934 -> 0.9667 s/sweep (+8.2 %), Hubbard 24x24 11.414 -> 11.916 (+4.4 %); device path: Spin_Peierls 12x12 0.3906 -> 0.3908 (+0.0 %), Hubbard 24x24 0.7479 -> 0.7473 (-0.1 %). So on the device path the host part does not change measurably; the cost lands on the host variant only. Data: docs/benchmarks/warp_baseline/README.md, results/a30_fma.log | C | fixed in ticket #53 (Warp): `configure.sh GPU=nvidia` adds `-Mnofma` to ALF_FLAGS_PROG (program sources only; GNU, Intel and PGI GPU=none flags byte-identical to the base). A30 production build: ratio 4.17 -> 1.05. `-Mnofma` on `gpu_update_mod` alone gives 1.8, on every `gpu_*_mod` + Wrapgr_mod 1.85 (the host reference path contracts too), so all of Prog/ is built without FMA. Clean checkout of code commit aebc17df, production build, A30, gpu.lock: 1.05 PASSED; full `gpu_e2e.py` 65 OK, 0 FAILED. `-Mnofma` also changes the host reference (8.5e-12 -> 1.5e-11) and the offload kernels of Prog/ (SASS DFMA 22412 -> 1632), so the pass is not a device-only improvement; planted defect (xv x (1+eps) in Gpu_local_ratio) still FAILS from eps 1e-13 on: 5.28 (1e-13), 35.9 (1e-12), 346 (1e-11); GPU-path wall time unchanged (18.06 / 17.96 s); the clean host-time comparison with and without -Mnofma on the A30 is done in #42 (owner's condition; the +5 % under load 11 of #53 is inconclusive). Scope for all of Prog/ approved by the owner 2026-12-07 (Q20) (found 2026-11-30 in the small-bugs-3 A30 check) |
| G13 | GPU=host built with the system GCC 11.5 (RHEL 9, Helma login node, GNU noMPI GPU=host, OpenBLAS 0.3.28): the device scalar observables come out as 0 (e2e `mz-standard`: `Part_scal` active 0 against 16 disabled, Ener/Kin/Pot scaled diff 1; `su2-*` likewise), while the tau files and every other check agree. Identical on the base 54856b62, so not caused by `tau1-speed`; Kondo (host observables) passes. ctest of the same build: base 15/177 GPU tests fail (gpu-stab-selftest*, gpu-obs-*, gpu-tau-selftest*; job 1512048), the tau1-speed tree 5 (a subset). Suspected: GCC 11 host fallback of the device scalar reduction in `gpu_obs_mod` (melmac and CI use newer GCC and pass). Not investigated | B | fixed in cm/fix/108-g13-host-gcc11-scalars (a97d0aee): cause confirmed, GCC 11 follows OpenMP 4.5 and keeps the reduction variable of a combined `target ... reduction(...)` construct firstprivate (OpenMP 5.0 maps it tofrom), so the host kept the 0 from before the construct; a 15-line program gives 0 with GCC 11.5 and 5050 with GCC 12.5 / 16.2. Six such reductions (`gpu_measure_mod` k_terms, k_wsum, the Z2 parity background; `gpu_stab_mod` three self-checks) now carry `map(tofrom: ...)`. Machine gate GNU noMPI GPU=host with GCC 11.5 (AlmaLinux 9 container, as RHEL 9): parent 7f8e066a 44 failed (gpu-obs-*, gpu-stab-bgs-*, slot-stab-*, gpu-state-e2e, exact-u0-free-fermions, exact-enum-vs-qmc, exact-hmc-vs-exact), fix 310 passed + `gpu-state-e2e` failed only in `timed-N-1` (CT2) and passed alone. CI/ctest check `check_target_reduction.py` (`target-reduction`) (found 2026-12-01 in the tau1-speed checks; job 1511991) |
| TU98-1 | macOS, Homebrew MPICH 4.x with its default libfabric provider `sockets`: `MPI_Finalize` hangs (spins in `MPIDI_OFI_mpi_finalize_hook`) in programs linked with `-fopenmp`. A 6-line program (`MPI_Init`, `MPI_Finalize`) built with `mpif90 -fopenmp` hangs, the same without `-fopenmp` ends; `MPI_Barrier` / `MPI_Allreduce` before it do not help; `FI_PROVIDER=tcp` ends normally. Some unit tests (`36-lowrank-unit`, `40-walker`) happen not to hang, the new `upgrade2-dense` did (found in #98, GNU MPI LOG build) | C | worked around for `upgrade2-dense*` (`FI_PROVIDER=tcp` on Apple MPI builds, `Lowrank.tests/CMakeLists.txt`); not an ALF bug; the other MPI unit tests unchanged |
| CT1 | Flaky ctest under `ctest -j6` (Mac, GNU noMPI GPU=host): `43-prog-checks-fail-field0` missed its message once; the five `43-prog-checks-fail-*` cases share one working directory (`43-prog-checks-fail.run`), so parallel cases can race. Passed alone and in the GPU=none `-j6` run. Seen again in ticket #4 checks (GNU noMPI and STAB3, `-j6` while other builds loaded the Mac); passed alone and on rerun | C | fixed in the spec #2 code review (cm/dev/readability-review): cause confirmed, cases `field0` and `fieldnan` both write `seeds` (status='replace') and `Fields%in` reads it back, so a parallel case could read a truncated file; each case now runs in `43-prog-checks-fail.run/<case>`. Also seen once in an MPI build under `ctest -j6` (found 2026-12-05 in ticket #16 checks) |
| T19-1 | GPU=nvidia (A30, nvfortran 26.11, DEBUG build): the `hmc-su2` replay run of `gpu_replay.py` is not always reproducible when 8 harness groups share the GPU. Once in ticket #19 (merge 12c2aa3a) one bin of `Ener_scal` differed in the last digit (2 ulp, -0.96229060828801938E+001 vs ...956E+001) between two builds whose code is the same for this path; replay still PASSED. Run alone, the same case was byte-identical in 4 of 4 runs (ref twice, new twice) and equal to the reference of the shared run. Cause not checked (suspected: a library choice that depends on free device memory or timing). Byte-identity checks of device output should run a differing case again alone before concluding. Seen again in ticket #20 (a02a285c vs ecf1cfd1): one bin of the `proj-su2-delayed-N4` replay `Ener_scal` (2 ulp, -0.11536823074827767E+002 in the shared reference run vs ...765E+002); alone, ref twice and new twice gave ...765 with identical data files, so the shared reference run was the odd one | C (last digit, results and gates not affected) | open (found in ticket #19, again in #20) |
| T19-2 | ctest `cgr-phase-e2e` (MPI build, 2 ranks) is flaky under load: its `invalid-mode` case (`ALF_CGR_LU=7`) exits 1, but the stop message of rank 1 is sometimes missing from the captured stdout (MPI_Abort ends the output forwarding before it is flushed), so the test reports "NOT stopped". Seen once in a full `ctest -j6` of ticket #19 (merge 12c2aa3a, macOS MPICH loopback); the same test passed alone with ctest and 3 of 3 direct runs. The program stops correctly; only the test's text match fails | C (test only, results not affected) | open (found in ticket #19) |
| CT2 | Flaky ctest `gpu-state-e2e` case `timed-N-1` under load (`ctest -j6`, Mac GPU=host): the timed automatic `N_delay = -1` picks its block size from timings, so two runs of the same case can differ, but the case requires byte-identical files (INACTIVE path). Passed alone, on this branch and on the reference 2627a096 | C | open (found 2026-12-05 in ticket #16 checks; the case should compare under the tolerance rule or fix N_delay) Seen in CI on 2026-12-07 (run 47831691662, job GPU=host LOG optimized, PR #74; passed on rerun): it now reaches CI, so it needs a fix (compare within tolerance instead of byte-identical, or drop the case) |
| CT3 | Flaky ctest `cgr-phase-e2e` under `ctest -j6` (Mac, MPICH on loopback, GNU MPI and GNU PP builds): failed once in each build during the ALF#9 checks (2026-12-05), passed alone and in a full `ctest -j6` rerun of the same build; the failure output was not captured (cause not traced; the test starts several MPI runs of ALF.out next to the other e2e tests) | C (test only, no code path changed) | open |
| CT4 | Flaky ctest `lowrank-compare-schemes` (81) in CI job `bookworm-intel-2024.2 · PARALLEL_PARAMS · Devel · HDF5`: run 47607404556 at 97f8e59d, 3 of 38 combinations stopped with exit code 255 (`Kondo_mpi_2ranks` delayed and submatrix, `Z2_Matter_mpi_2ranks` standard; 2 MPI ranks, one parameter set, several mpiexec runs at the same time). The rerun of the same job on the same commit passed (42 combinations, 0 failed), the job was green at aa30cba2, and the three scenarios and the full `--quick` set passed locally (gfortran + MPICH, PARALLEL_PARAMS Devel). The Fortran changes in between (Accel_check default variant, moved env value) are deterministic and would stop every run, not 3 of 42. The error text was lost: CI keeps no run directories and the script printed only the exit code. Since cm/dev/readability-ci81 `compare_schemes.py` prints the last 20 stdout lines of every stopped run, so the next occurrence shows its message. Investigated in #54 (2026-12-07), not reproduced: (1) CI history: in the last 200 `Tests` runs on the fork (125 ran the job) `bookworm-intel-2024.2 · PARALLEL_PARAMS` failed 9 times, none of them this flake (6 x 2026-12-04 `t_qr`/`t_qrpp`; 3 x 2026-12-03 on the separate `production-QCF-pinning-*` line, where `Z2_Matter_mpi_2ranks` exit 255 and `Spin_Peierls` exit 152 failed identically on every commit, i.e. deterministic, not this flake); 12 green runs of the job since 2026-12-06 04:16 (the stdout tail of 63e0d96b in place), no recurrence. (2) Local stress, GNU 16 + MPICH 5, `PARALLEL_PARAMS Devel` (`-fcheck=all`), at f5e3a89e: `compare_schemes.py --build parallel_params --quick --max-bins 1 --n-delay 0 --only Kondo_mpi_2ranks Z2_Matter_mpi_2ranks --jobs 8`, 4 instances at once x 150 passes on 10 cores (3600 two-rank runs, oversubscribed): 600 of 600 passed; the full `--quick` set with `--jobs 10`, 15 passes: 15 x 42 combinations, 0 failed. Not tried: the Intel 2024.2 image itself (x86 only; a throwaway stress workflow on the fork was not run). So no fault of the ALF code in these scenarios shows under GNU; the Intel MPI launch remains the suspect | C (test flake, no result affected) | open: not reproduced (evidence above, #54); read the printed stdout when it recurs |
| T20-1 | The testsuite CMake cannot build with `ALF_INTEL_AOT=pvc` (SuperMUC-NG Phase 2, `configure.sh SUPERMUCNG2 ... GPU=intel`): the build of every test stops with `ifx: error #10236: File not found: 'pvc'`. `testsuite/CMakeLists.txt` splits `ALF_FLAGS_PROG` at spaces into a list of compile options, and the AOT flags `-Xopenmp-target-backend -device -Xopenmp-target-backend pvc` repeat one option; suspected cause: CMake removes the repeated `-Xopenmp-target-backend`, so `pvc` is passed as a file name (fix would be `SHELL:` groups; not checked). Production builds (Makefile) are not affected; the JIT build (no repeated option) was not tried. Workaround in ticket #20: the GPU test was compiled by hand with `ALF_FLAGS_PROG` and the link line of `ALF.out` | B (test build only, results not affected) | open (found 2026-12-05 in ticket #20 device checks) |
| T23-1 | GPU=nvidia (A30, nvfortran 26.11, DEBUG build), device variant `submatrix` (N_delay = 4) of the slot `local_update`, direction down: when the first N_Type 1 wrap of the first vertex is deliberately given the wrong direction (the negative control of the first version of `testsuite/GPU.tests/62-slot-local-update-device.F90`, mz Hubbard 4x4 checkerboard, Ndim 16), the run ends with a segmentation fault right after the control starts, instead of finishing with a wrong G that the test detects. GPU=host and SuperMUC (Intel) finished the same control with a wrong G (G err 0.88, 99 instead of 102 accepts on GPU=host). Cause (ticket #54): in submatrix block mode (`gpu_lr_blockmode`, every model with single-site vertices) the wrong-direction wrap called `gpu_lr_blk_enter` instead of `gpu_lr_blk_leave`, so the block counter lagged one vertex, the block stayed open past its `N_delay` vertices and the host block index ran past `Gb(nd,nd,2)`: reproduced on GPU=host with `Devel` bounds checks (`Index '5' of dimension 2 of array 'gb' above upper bound of 4`, gpu_lowrank_mod.F90:1608); without bounds checks GPU=host and Intel read past the array silently, the A30 crashed. Fix: `gpu_lr_blk_enter` / `gpu_lr_blk_leave` check that the call is the next vertex of the open block (`blk_next`) and otherwise close it with a regular block end first; correct runs never take that branch. Real runs never give a wrap a wrong direction, so no production path is known to reach this state; the test control had been changed to a wrong input G (f686bf4a); #54 restored the wrong-wrap control, which now ends with a wrong G (8.3e-5, the same as the standard and delayed variants) on GPU=host. Found in ticket #23 | B (a wrong internal state crashes instead of being detected; results of correct runs not affected) | fixed in #54 (2026-12-07) |
| T21-1 | The G14 pattern (KNOWN_ISSUES G14 of `cm/feat/p2-18-all-models-v2`: with nvfortran 26.11 a `target update` of an array use-associated from another module, in a module whose target regions do not name it, does not reach the device copy; stale data, no error) is on the integration base 17b34b7c too: `check_target_update.py` of p2-18 reports 34 sites (gpu_langevin, gpu_obs, gpu_stab, gpu_tau, gpu_update, `qmc_setup_mod` walker load of nsigma_d, tests 53 and 58). The replay of ticket #20 on the A30 passed, so the replay cases did not hit a stale copy; not checked case by case | B (device path, CUDA) | fixed by construction in ticket #21: every device array lives in `Libraries/accelerate/device_memory_mod.F90`, every copy is a call of its synchronisation points, which update an explicit-shape dummy; CI check `check_device_memory.py`; unit test `device-memory-unit` (round trip of an owner array from another program unit) and replay case `stale-field` (one point skipped: a device must reject it) |
| T22-1 | Ticket #22 (local update through the slot `local_update`, one shared Upgrade2) is not fully bitwise against the integration tip under the production flags `-O3 -ffast-math`, because gcc contracts (FMA) and reassociates by the code around an expression. **Start "Precision Phase" line (and Kondo standard):** the old Upgrade2 reassociated `(R**N_SUN * Gama'/Gama) * Prev_Ratiotot` within one routine (2 ulp in the ratio); fixed by doing the product with `Prev_Ratiotot` inside the ratio operation (`Local_ratio(..., prev, ratio)`): Start, Kondo standard, MALA, Langevin, global tau and every Hubbard low-rank case are now byte-identical in noMPI, MPI, GPU=host, STAB3 and LOG. **Kondo with delayed / submatrix / auto (also Propose_S0):** the phase update `Phase = Phase * Ratiotot/sqrt(Ratiotot*conjg(Ratiotot))` computes `Im(Phase*Ratiotot) = Phr*Ri + Phi*Rr` as fma(Phr, Ri, Phi*Rr) in the old Upgrade2 but fma(Phi, Rr, Phr*Ri) in the old Upgrade_lowrank (arm64 assembly); the shared Upgrade2 compiles it the first way, so the low-rank paths change: only the round-off imaginary parts of the observables (about 1e-13, differences 2e-29 of the file scale) and the last digit of "Precision Phase"; real parts, configurations and decisions identical. With `-fno-fast-math -ffp-contract=off` on both builds S1 is byte-identical (ADR 0009 amendment 2026-12-05, CI job `strict_s1`) | C (round-off, decisions identical, accepted under the ADR 0009 amendment) | open (found 2026-12-05 in ticket #22) |
| T28-2 | Ticket #28 (device measurement through shared `Predefined_Obs` helpers, option C) is not fully bitwise against the integration tip under the production flags `-O3 -ffast-math`: in the host S1 of 31 cases, 10-11 cases differ by at most 3.6e-15 relative. Cause: the observable loops of the models moved into the shared helpers (Hubbard_Plain_Vanilla spin/density in one pass `Predefined_Obs_{eq,tau}_SpinDen_measure`, Kondo and Spin_Peierls dimer loops in `Predefined_Obs_Dimer_lattice`, LRC density interaction), so the same sums are split or ordered differently and gcc contracts (FMA) and reassociates them by the code around them, as in T22-1. Figures: Plain_Vanilla Den/Spin/Ener_scal <= 3.6e-15, Spin_Peierls Dimer/Pot/Part/Phi <= 8.9e-16, LRC Langevin <= 3.7e-16, Kondo only the round-off imaginary parts of Dimer_eq/Dimer_tau (2e-28); Hubbard, tV and Z2 byte-identical. With `-fno-fast-math -ffp-contract=off` on both builds S1 is byte-identical in all 31 cases, and confout (the accept/reject decisions) is identical in every case. Recorded in the #28 closing comment, commits 1947a9c0 and 40c4b63a of the #28 branch ("host S1 vs ... strict 0/31 differ") and the model commits (d774affb, 8d89d12b, 9a2cfe08, 712057e2), docs/ai/readability/notes/measure-device.md (Figures); End to end, base 85f38c36 against the integration tip c019aa12 (PR #34 review; 6 cases per variant: Start standard/delayed/submatrix/auto, Kondo standard/delayed). Strict flags: noMPI, MPI, STAB3, LOG and Tempering byte-identical. GPU=host differs in Kondo `Constraint_scal` only (<= 8.9e-16 relative, last digit), first at the #28 merge f187139a (28c85c01 identical to the base). That number is computed by the device variant of the slot measure, not by host-path code: in a GPU=host build with the device path active, `Predefined_Obs_onsite_ph` (Prog/model/predefined_obs/Predefined_Obs_Scal_mod.F90, `obs_mode /= OBS_HOST`) only records the plan terms Z GRC(i,i)^2 - Z GRC(i,i) + Z/4 + GRC(i,i) GR(i,i) (`Obs_dev_term`, `Obs_dev_const`), and `gpu_measure_mod` sums them as one device reduction (`Obs_dev_scal('onsite ph')`), while the host form is sum Z (GRC(i,i) - 1/2)^2 + GRC(i,i) GR(i,i); before #28 the old device module gpu_obs_mod had its own Kondo scalar kernel. Accepted under ADR 0009 (device variants are checked by tolerance; steering 2026-12-06). Device against host variant of the same binary (tip, GPU=host, Kondo standard, `measure = host` in the acceleration file): `Constraint_scal` 1.5e-16 (strict) and 1.0e-15 (production) relative, every other file <= 6e-13 relative (Den_eq, SpinZ_eq; <= 1.2e-15 of the file scale), confout identical. The #28 strict S1 (31 cases) did not see it because it built GPU=none only (the host path, which is what S1 checks); the GPU=host comparison of #28 did see it (Kondo <= 6.7e-16, measure-device.md), so no case is missing. Production flags: Start (Hubbard) byte-identical in noMPI, MPI, STAB3, LOG and Tempering; Kondo differs in the round-off imaginary parts only (Dimer_eq/_tau, Constraint/Ener/Kin/Pot_scal, SpinZ_eq: <= 2.5e-29 of the file scale, every entry above 1e-10 of the scale identical) and the last digit of "Precision Phase" (T22-1); GPU=host <= 1.6e-15 relative (Constraint_scal). Accept/reject identical: confout byte-identical in every case of every variant, and ALF_TRACE_UPDATES traces (noMPI, 6 cases, 15360-43200 decisions each) identical | C (round-off, decisions identical, accepted under the ADR 0009 amendment) | open (found 2026-12-06 in ticket #28) |
| T30-1 | CI jobs Intel 2024.2 noMPI, Intel 2024.2 MPI, current Intel noMPI, PGI 24.9 noMPI and PGI 24.9 MPI: ctest `accel-startup` case old-key-in-VAR_QMC failed. ifx and nvfortran do not name the unknown key in the `iomsg` of a failed namelist read, so the hint 'Sequential_scheme and N_delay moved to the acceleration file' (checked against the message text) was never printed there. Fixed in ticket #30 (1778c738): `QMC_runtime_var_mod` scans the parameters file itself (`Old_accel_key_in_file`) after a failed read of VAR_QMC | B (wrong hint only, the run stops either way) | fixed (found 2026-12-06 in ticket #30) |
| T30-2 | CI jobs PGI 24.9 noMPI and MPI: ctest `69-stab-dispatch-abort/warn/clean` segfault. nvfortran 24.9 crashes when an internal procedure (of the test program) is the target of a procedure pointer and is called through it. Fixed in ticket #30 (1778c738): `perturbed_step` moved into the module `stab_dispatch_perturbed` of the test; production code has no internal procedure as a pointer target | C (test only) | fixed (found 2026-12-06 in ticket #30) |
| T30-3 | CI job GPU=host (GNU Tempering, 2 replicas): (a) `docs/ai/phase2/p25_runs/p25_run.py` still unpacked two values from `gpu_e2e.debug_namelist` and wrote Sequential_scheme/N_delay into VAR_QMC (they moved to the acceleration file); fixed in 1778c738 (accel file written next to each parameters file). (b) The tempering replay byte records (HOST, ONEMKL: tp-mz-standard, tp-mz-submatrix-N4, tp-swap) were not updated when ticket #28 (96368748) added 451 bytes per sweep to every case (plan tables); the reference cefa3993 gives the same counts. Records updated in 8f0a14bf (HOST from macOS GPU=host DEBUG, ONEMKL from SuperMUC job 572463). There is no CUDA tempering record | C (test only) | fixed (found 2026-12-06 in ticket #30) |
| CR2-1 | Acceleration file reader (`Accel_load`, `Libraries/accelerate/config/accel_config_mod.F90`): a line is read into 256 characters, so a longer line is cut without a message (a cut value then fails its type or variant check; a cut comment is harmless). The strict one-setting-per-line format (`&ACCEL` and `/` on lines of their own) is documented in `Libraries/accelerate/config/README.md` and every other form stops with a message. Found in the spec #2 code review | C | fixed (ticket #51): a line longer than the buffer stops the run with a message naming the line (`accel_startup.py` cases `long-line`, `long-line-value`, `line-at-limit`) |
| CR2-2 | `QMC_runtime_var_mod` `Old_accel_key_in_file`: after any failed read of `&VAR_QMC` it prints the hint "Sequential_scheme and N_delay moved to the acceleration file" if a line anywhere in the parameters file sets `Sequential_scheme` or `N_delay`, not only inside `&VAR_QMC`. The read error itself is always printed (`Check_namelist_read`), so only a spurious extra hint is possible, and no model namelist has these keys today. Found in the spec #2 code review | C | fixed (ticket #51): only the `&VAR_QMC` group is scanned (`accel_startup.py` case `no-hint-other-group`) |
| T35-1 | GPU=amd: the S3 test `56-kernel-table` compares 11 of the 34 HIP kernel-table entries with their generic body on a device (`phase`, `det_phase`, `cgr_phase`, `scale_cols`, `rowdiv`, `colinv`, `tpup`, `perm`, `triu`, `testscale`, `corr`). Not tested on a device (MI210 is compile only): `copyz`, `ident`, `setd`, `setl`, `diagabs`, `divrows`, `scale_row1`, `scale_col1`, `perm_vec`, `ct`, `prec`, `scatter_rows`, `vslice_r`, `blk_gather`, `blk_scale`, `sub_flush_gather`, `cb_left`, `cb_right`, `dly_gpp`, `dly_wrap`, `nd`, `rk_gpp`, `rk_accept` (23). Test `56-kernel-table` is the one to extend | B (a wrong HIP kernel would go unnoticed outside full runs; R2 shows gfortran amdgcn is fragile) | open, [luisthremer/ALF#36](https://github.com/luisthremer/ALF/issues/36) |
| T38-1 | Ticket #38: Z2_Matter with Ltau = 1 is slower per sweep on a device run, because its tau pass now runs on the device (needed to measure its time-displaced observables there). Device tau pass vs `time_displaced = host` in the same binary (s/sweep; Beta 4, Nwrap 10): Max 1550 L12 19.5 vs 16.1 (+21 %); A30 L12 9.74 vs 8.30 (+17 %), L16 17.6 vs 16.0 (+10 %), L20 29.9 vs 27.5 (+9 %), L24 45.1 vs 43.3 (+4 %), L28 64.5 vs 68.6 (-6 %: from L28 on the device tau pass is faster). Measured cause: the device tau pass in shared code (`gpu_tau_mod`, `gpu_wrap_mod`: time-dependent hopping, non-diagonal operator segments, CGR2_2 at N = 144 to 784), not the observable kernels: Ltau 0 device measurement 16.20 vs host 16.12 (Max 1550), 8.25 vs 8.14 (A30); field weights about 13 MB per sweep. Disjoint operators are already one launch per segment. The other changed models are faster (pv16 4.74 -> 3.74, kondo12 6.38 -> 5.95 s/sweep, sp12 wall 100.8 -> 99.2 s). Opt-out for a user: `time_displaced = host` in the acceleration file (the tau pass and the time-displaced observables then run on the host variant; equal-time observables stay on the device) | C (performance, results unchanged) | open: kept on the device by steering (owner goal "fully on the GPU" over "nothing slower" for this cell, recorded on #38); slot shares in the baseline of #42 |
| T38-2 | `Hamiltonian_Z2_Matter_smod` `Obser`: with `Ham_T = 0` the arrays `Isigma`, `Isigmap1` are not allocated but passed to `tau_x` (assumed shape), which reads them only if `Ham_T /= 0`. Non-conforming Fortran, works with the compilers in use; found in #38, not changed (bitwise refactor rule) | C (theoretical) | open: allocate them (size 0) or pass them only when `Ham_T /= 0` |
| T38-3 | `gpu_e2e.py` case `timed-N-1` (timed automatic N_delay, which the device path refuses) is not reproducible: locally on GPU=host with a debug build it FAILED at the integration base c64c3cba and at 3f115146 (every data file "not within the rules" between the active and the disabled run, empty energy comparison) while other jobs ran on the machine, and passed at 7620e268 (both runs identical). The timed variant picks N_delay by wall time, so the two runs of the case can differ under load | C (test flake) | open: give the case a fixed N_delay choice or compare only what does not depend on it |
| T38-4 | Ticket #38 limits of the device measurement. Plans that go to the host variant (the info line names the reason): dimer and cotunnelling only in the cases of the host formulas (N_FL = 1 with N_SUN = 2, 4, 6, 8; dimer also N_FL = 2; since #44 all of them on the device; cotunnelling with N_FL = 2 stays on the host, no model measures it; other N_FL / N_SUN have no host formula either); Langevin/HMC/MALA with Ltau = 1 (GTT propagated by the forces: `Tau_dev_slice` refuses gtt = .false., `Measure_tau_dev` refuses with_eq; needs a device `Wrap_Forces` on the tau pass; issue #37 comment). Inside a device plan, formulas of the bosonic fields only (no G) stay host loops of the model: the Spin_Peierls phonon observables; no report names them yet (note for #40). Sequential updates of all seven models measure G-dependent observables on the device | C (coverage limit, results unchanged) | open: Langevin/HMC in a later coverage step of spec #37; field-only formulas in the coverage report of #40 |
| T38-5 | What the device-plan checks of #38 see and what not. Seen at recording (host variant with a reason): a helper without a device form, a formula of `Obser` / `ObserT` that reads G (or GRC) outside the helpers (two recordings on two different G give different observables), a reconstruction that writes G outside the helpers, weighted correlations in `ObserT`, field weights not of the lattice size; at run time (stop): another weight count, another sign table X. Not seen: a helper call removed outright (nothing is measured, on the host variant either: S1 host bitwise sees the changed output), and a formula outside the helpers whose result does not depend on the G values (e.g. reading only the shape of G) | C (check limit) | open: the coverage report of #40 can list the helpers a model calls |
| T44-1 | The plan probe of `Device_setup` (main.F90: after `Alloc_obs`, before the first `Init_obs`) ran `Obser` / `ObserT` on unset observable accumulators. On the Max 1550 (DEBUG builds of 7dfa0130 and of #44, job 572786) the Spin_Peierls accumulators held NaN and denormals: identical raw memory in both probes, but `NaN /= NaN` made the probe report a formula reading G, the plan went to the host variant and `gpu_e2e.py` sp-* failed there. Fixed in #44: the probe zeroes the accumulators (`ham%Init_obs`) before each probe run (they are restored afterwards) and compares by value; a NaN or Inf in a probe never counts as the same twice (conservative: host variant). The non-finite check is on the bit pattern (`nonfinite` in gpu_measure_mod): with gfortran -O3 -ffast-math (CI, gfortran 13 on Linux) the compare by value alone let a NaN probe pass (CI run 47686148435, `spnan` red; reproduced on amd, fixed in PR 47 v3). The main recording run starts from zeroed accumulators too. Tests: 53-gpu-obs `spgarb` (accumulators NaN at setup: device) and `spnan` (fields NaN: host variant). Since #50 the arrays are also zero at allocation (`Obser_*_make`; test `kondoheap` / `spheap`: heap NaN before `Alloc_obs`), so nothing reads garbage before the first `Init_obs`; the R&D night's A30 numbers (Kondo K1152 10.0 -> 2.0 s/sweep, Spin_Peierls 26.1 -> 16.0 s) were measured on a base before #44 and are the effect of the #44 probe fix: with #44 in, #50 changes no time (K1152 2.01 -> 2.02, S576 2.155 -> 2.142 s/sweep, A30, Nwrap 10) | C (coverage, results unchanged) | fixed |
| T44-2 | Ticket #44: Kondo with N_SUN = 4 and Ltau = 1 is slower per sweep on a device run than before #44, because its tau pass now runs on the device (before, the N_SUN = 4 observables kept the whole tau pass on the host). Max 1550, Kondo 12x12 bilayer, Beta 4 (jobs 572779, 572791): 14.75 / 14.83 / 14.82 -> 16.21 / 16.22 / 16.29 s/sweep (+10 %); the same new binary with `time_displaced = host` 14.61. Cause: the device tau pass in shared code, as in T38-1, not the new dimer and cotunneling kernels: with Ltau = 0 the equal-time device measurement is faster (13.98 / 13.94 -> 13.69 / 13.69). N_SUN = 2 unchanged (four pairs, medians 5.955 -> 5.970, within the spread). Opt-out as in T38-1 | C (performance, results unchanged) | open: accepted by the owner 2026-12-06 (device coverage first); the cause of the slowdown is not understood yet and is to be found with the slot shares of the tau pass in the baseline of #42 |
| T37-1 | Langevin, HMC and global MALA are not fully on the device (out of spec #37, owner decision 2026-12-06: left out of V1). On the device: the force computation. On the host: HMC/global MALA determinants and storage rebuild each step; sequential MALA sweeps; with Ltau = 1 the whole tau pass of a Langevin run (it propagates with `Wrap_Forces` and measures the equal-time observables inside it). Results are correct; the start-up coverage report lists these steps as host variants. Needed: a device `Wrap_Forces` in the tau pass with equal-time measurement inside it, and device determinants for HMC/global MALA (manager's estimate, not measured: 2-3 and 3-5 days) | C (coverage) | open: own coverage spec after V1 |
| T22-2 | Delayed update about 1.7 % slower since ticket #22 (Hubbard 6x6, noMPI, 1 thread, N_delay 4, median of 5: instructions 1.0165x, cycles 1.017x; standard update 0.992x, i.e. not slower). Cause: every low-rank operation of an accepted flip goes through the slot wrapper (a procedure-pointer call, which the compiler cannot inline) with its own eligibility test. Owner decision 2026-12-07: accepted for now; fix in the speed spec by (i) one test per vertex or (ii) choosing the variant once at start-up and calling it directly in the inner loop | C (speed) | open: speed spec #45 |
| T39-1 | Z2_Matter and LRC have no fast (vertex-block) device update: their bare action S0 couples fields of the same time slice (Z2_Matter: the other links of a plaquette and the matter field, `Hamiltonian_Z2_Matter_smod.F90:447,470-490`), so the slice-start S0 ratios of the vertex block would be stale (ADR 0010, accepted by the owner 2026-12-07). They run the correct per-vertex device update. Ways to a fast variant: compute the S0 ratio inside the sequential device loop, or speculate and verify with roll-back. The guard is in (ticket #51): the vertex-block gate refuses sequential MALA by itself (`Vxb_refusal` in `gpu_vxblock_mod.F90`, ctest `vxb-mala-gate`), not only through the routing of the MALA sweeps to the host | C (speed) | open: speed spec #45 / CG-ALF |
| CI-1 | CI has no GPU runner: GPU code is tested in CI only in the host build of the device variants (GPU=host); real-device checks (replay, gpu_e2e) run by hand on the Max 1550 and the A30. Needs a machine with a GPU and someone to host the runner (question for the ALF group) | C (testing) | open (owner 2026-12-07) |
| CI-2 | The MALA integration tests (`testsuite/MALA.tests/integration.py`, from upstream, added 2026-10-30) check that MALA runs finish and stay self-consistent, but compare no reference values, so wrong MALA physics would pass. Planned: our own check of the MALA energies against the exact-diagonalisation values of `test_vs_ed`, next to the upstream tests (owner 2026-12-07). **Fixed (#102):** `testsuite/Exact.tests/mala_vs_ed.py` (ctests `exact-mala-sequential`, `exact-mala-global-tau`, `exact-mala-global`, control `exact-mala-control-bias`; in the gate's exact tests) compares the MALA energies with a Fock-space exact diagonalisation at the run's dtau (`ref_mala_trotter.py`; its dtau -> 0 value reproduces the ED energy of `test_vs_ed`), limits \|E - E_ref\| <= 4 sigma and 4 sigma <= 0.5 % of \|E_ref\|: a 1 % bias fails; planted sampler defects (proposal ratio dropped in each variant, sequential weight x 1.1) are detected. A30 gate (PGI noMPI GPU=nvidia): sequential and global-tau pass on the device build. **Open part:** global MALA is not checked on a device: one global MALA move of the 4-site test run takes about 0.25 s on the A30 against 0.2 ms on the CPU (host determinants and storage rebuild per move, T37-1), so the 500 000 moves for the 1 % resolution do not fit (timeout at 900 s); `exact-mala-global` is therefore not registered in device builds (CUDA, oneMKL, HIP) and the gate does not require it there (`HOST_ONLY_EXACT` in `release_gate.py`) | B (test does not test the physics) | fixed in `cm/fix/102-mala-vs-ed` (de5497d6) for the CPU and for sequential / global-tau MALA on the device; global MALA on the device open until its device path is fast (T37-1) |
| CI-3 | CI schedule (cron, added 2026-12-05 in #3 step 1) never ran: GitHub runs scheduled workflows only from the default branch (`master`, whose workflow has none), and would run them daily whether or not anything was merged. The macOS jobs were limited to that schedule, so macOS was untested from 2026-12-05. Fixed on `cm/dev/coverage-integrate` 2026-12-07: no schedule; the full matrix with macOS runs on every merge to an integration branch or to `Code-modularity-GPU-luis`, and by hand. Still in the old form on `Code-modularity-GPU-luis` and the other fork branches until they take this change (owner 2026-12-07: the rule holds for the whole fork) | B (tests not run) | fixed on coverage-integrate; open on the other branches; suspended until the release candidate (CI-4) |
| CI-4 | Deliberate exception to the CI-on-every-merge rule (owner, spec #82, 2026-12-08): from the alpha merge of `cm/dev/coverage-integrate` into `Code-modularity-GPU-luis` (ticket #85) until the release candidate (spec #82, planned 2026-12-11), merge commits carry `[skip ci]` and GitHub CI is not used as the gate; CI-3 (full matrix on every merge) is suspended for that time. Instead the full testsuite runs on the owner's machines (local full ctest of the tip, later the machine gate through the pipeline manager), summarised in the text of each pull request | C (process; tests run locally, not in CI) | open: **ends at the release candidate**, when CI-3 comes back and merge commits run the full matrix again |
| RG1 | `54-fuzz-baseline` fails with ifx (Intel CPU, Max 1550 ctest) and with nvfortran (A30): the run goes through 4 inputs instead of stopping; found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08) | B (a check that fails on two compilers; cause not looked at: code or test) | open: spec #82 (A30 failures) |
| RG2 | ctest `exact-enum-vs-qmc` runs into its 300 s timeout on the A30 (the whole A30 ctest took 2928.8 s, 265 of 267 passed); found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08) | C (test too slow on this machine) | open: spec #82 |
| RG3 | `test_vs_ed` on the A30 at full statistics was not run: `max_delta` 1e-3 needs about 30-46 h of exclusive A30 time; idea: several MPI ranks on one GPU under the lock; found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08). Tried in #90 (2026-12-08, commit 5a8edf4a, PGI MPI GPU=nvidia build): 8 MPI ranks on the one A30 (no MPS), `ed --plant ed-shift-U --nbin-scale 0.01` (10 bins x 1000 sweeps per rank), first point (dtau 0.05, Ltrot 40): the first bin was written after about 57 min (21:34 to 22:31) with all 8 ranks at 100 % CPU and the GPU at 100 %, so about 2.4 sweeps/s for all ranks together. One rank alone on the RTX 4060 (maksim, same commit) runs the same point at 25 ms/sweep (20 and 40 sweeps in 0.9 and 1.4 s), about 40 sweeps/s. Several ranks on one GPU without MPS are therefore much slower than one rank (context switching), and the idea does not help. Full statistics are 5 points x 1000 bins x 1000 sweeps = 5e6 sweeps, about 20 h for one rank with exclusive use of one GPU (shorter Ltrot at the other points). Not run: the A30 is shared with the night's other tickets. The 8-rank run holds the A30 lock until the gate's 7200 s timeout per ALF run (owner informed) | B (test not run) | open: needs about 20 h of exclusive GPU time with one rank, or MPS on the A30 (owner) |
| RG4 | The release gate script changed after round 6 (v2, review of PR #78): every result counts only for the same gate sha256, so the planted-defect runs of the earlier version do not count and must be repeated; found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08) | B (test not run) | partly done in `cm/fix/87-gate-skips-planted` (89158d57, gate sha256 5b9b2b33ffe7, MacBook GNU noMPI GPU=host, ticket #87): seen failing `build` syntax, `ctest` no-exact, cpu-weight and the new skip-test, `coverage` host-backend, `clean` process-file; open: `coverage` global-moves, `stats` shift-coupling, stale-seeds, device-update and `ed` ed-shift-U need a device build (GPU machines, #90) |
| RG5 | Release gate `run_alf` does not catch `subprocess.TimeoutExpired`: a timeout gives a traceback and the report shows MISSING (the gate stays closed, so no wrong pass); left as is because a change needs all planted runs again; found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08) | C | fixed in `cm/fix/87-gate-skips-planted` (89158d57): a run at `--timeout` is stopped with rc 124 and fails its check with the reason (self-test `run: a timeout gives a failed result`) |
| RG6 | Process words in kept files: `gpu_stab_mod.F90` lines 189 and 787 ("rd-night"), `householder_qr/README.md` line 20 and `Accel_SuperMUC-NG-Phase2` line 18 ("R&D night"). On a release export `warp_release.py check` gives 2 findings and the gate's clean check fails (1 by content); found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08) | C (blocks the release cut, not the alpha) | open: before #63 |
| RG7 | Release gate statistics on the Max 1550 passed with small p-values: Hubbard_Plain_Vanilla p 0.00695, LRC p 0.00432 (threshold 0.0027). Fresh device replicas gave p 0.049-0.622 (job 573404), so a fluctuation made larger by one CPU reference shared by both GPUs; follow-up: one CPU reference per GPU; found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08) | C | open: spec #82 |
| RG8 | The docstring of `release_tools/warp_release.py` names a self-test `test_warp_release.py` that is not in the tree (`git ls-tree` of `cm/dev/coverage-integrate` at afbb05fa lists only `warp_release.py`), so the planted cases of the cleanup script have no runnable test here (found by the testsuite audit 2026-12-08, not run) | C (test missing) | open: spec #82 |
| RG9 | Z2_Matter on the GPUs about 60x slower than one CPU core: 0.58 s/sweep (A30), 0.74 s/sweep (Max 1550) against 0.009 s/sweep; consequence of the per-vertex update, see T39-1; found in release gate round 6 (ticket #59, PR #78, 2026-12-07/08) | C (speed) | open: speed spec #45 / T39-1 |
| MG1 | Machine gate on the GPU machines (#90, `release_gate.py machine`, ctest -j4 sharing one GPU, commit 5a8edf4a): tests run into their ctest timeout on all three GPUs. A30: `gpu-state-e2e` (1200 s), `walkers-gate` (900 s), `exact-enum-vs-qmc` and `exact-enum-control-U` (300 s; RG2); RTX 4060: the same four; B580: `gpu-state-e2e`, both exact-enum tests. On the RTX 4060 every e2e case printed before the kill was OK (confout byte-identical), so the cases are slow, not wrong. Whole A30 ctest 1726 s, gate run 2095 s. At the merged tip f5b2770c (RTX 4060 and B580) also the new `exact-hmc-vs-exact` and `exact-hmc-control-U` (300 s). Not tried: ctest -j1 or longer timeouts on the GPU machines | C (tests too slow for their timeout on these GPUs) | open: spec #82 |
| MG2 | `fuzz_inputs.py` on the RTX 4060 (maksim, nvhpc 25.5, cc89, #90): 54/55/56/57/60/62-fuzz-* fail before any case, `AssertionError: reference run .../ref: hang`: the reference ALF run of the fuzz harness takes longer than its hang limit (60 s) on this GPU (FP64 at 1/64 rate). On the A30 and the B580 only `54-fuzz-baseline` fails, with the cases of RG1 (A30: `par_no_slash_QMC`, `par_L1_real`, `par_Mz_int` run instead of stopping; B580/ifx: `par_no_slash_QMC`) | C (test limit too short on a slow FP64 device) | open: spec #82 |
| MG3 | GPU=intel on the Arc B580 (host `intel`, ifx 2026.2, oneMKL 2026.2, REPLAY build of 5a8edf4a): ctest `13-linalg` fails 7 device checks: `FAIL: device zgemm`, `zgemm_cr`, `ztrsm`, `zgeqrf`, `zunmqr`, `zgetrf/zgetri`, `zqrpp` (`linalg_mod test: 7 failure(s)`). Same in two runs (19276961, 5a8edf4a). Whole runs on the same build pass: coverage 14/14 with the ONEMKL backend, GPU against CPU statistics of Hubbard p 0.828, gpu-replay passed. Level Zero device 0 is the B580 (the UHD 730 is device 1). Cause not looked at | B (device check fails on one GPU) | open: spec #82 |
| MG4 | GPU=intel on the Arc B580 (#90): N_walkers > 1 is not refused: `42-QMC-runtime-checks-fail-walkers_gpu` prints `ERROR: invalid value did not terminate` (expected `N_walkers > 1 is not supported (yet) in GPU=amd/intel builds`), and `walkers-gate` stops with `FileNotFoundError: .../walkers_gate_runs/Hubbard_N_Leg_Ladder/W/confout_1` (the walker run wrote no confout of walker 1). On the A30 and the RTX 4060 the refusal test passes | B (a guard that does not stop the run on GPU=intel) | open: spec #82 |
| MG5 | GPU=intel on the Arc B580 (#90): `accel-startup` fails 2 cases: `unknown-name` (rc 1 and the stop as expected, but the expected message is missing: the list of known settings of a GPU=intel build begins with `sycl_obscorr, sycl_asyncblk, sycl_blkfuse, sycl_blkpf`) and `walker-group-gpu-off` (`FAIL (rc 1, expected run, message found)`) | C (test expectations of a GPU=intel build) | open: spec #82 |
| MG6 | `gpu-replay` on the RTX 4060 (#90): bytes per sweep above the CUDA record in `kondo-auto` (1414233 against 1406633) and `sp-auto` (517789 against 517309), so the test fails although decisions, flips and scaled differences are within the tolerance. The CUDA record (`testsuite/GPU.tests/sync_bytes.json`) was taken on the A30, and the `auto` scheme choice depends on the device; on the A30 the same build passes | C (record per backend, not per device) | open: spec #82 |
| MG7 | `pipeline-selftest` inside the A30 ctest (#90): `different GPUs, two workers: they overlap` FAIL (`['start', 'end', 'start', 'end']`). The pipeline worker takes `release_gate.GpuLock` for device GPUs, which waits while nvidia-smi lists a compute process; with ctest -j4 on the A30 the other GPU tests are on the GPU, so the two stand-in workers run one after the other. Passes on machines without nvidia-smi | C (test depends on an idle GPU) | open: spec #82 |
| MG8 | `72-ham-weights-LRC` and `72-ham-weights-LRC-control` on the RTX 4060 (maksim, nvhpc 25.5, PGI noMPI REPLAY GPU=nvidia cc89, merged tip f5b2770c of #90): the test stops at once with `0: Unsupported type 7542488 for norm2` (nvfortran runtime message), the other six models of the same test pass. Not run on the A30 (nvhpc 26.11) at that commit, so whether it is the compiler version is not known | B (a check that fails on one compiler) | open: spec #82 |
| TA1 | ctest `18-ul-update-matrices` and `19-ur-update-matrices` (`testsuite/Prog.tests/`) cannot fail: every `STOP` (and the message) of their comparisons with the old code is commented out, so they pass whatever the update matrices are. Not in the list of #92 (which names `24-udv`, `13-Op-Wrapup`, `27-Op-mmultL-m1`, `17-solve-extended-system`). Found by the testsuite audit 2026-12-08 (`testsuite/AUDIT.md`, #103), from the source; not run with a planted defect | B (test does not test) | fixed in `cm/fix/92-unit-tests-can-fail` (95e607f6): product, unitarity and largest-scale checks with STOP; planted defect (missing phase rescale of U in `decompose`) fails both tests, the old tests passed it (#92) |
| TA2 | Test files in no build: `testsuite/Prog.tests/1-*` .. `8-*` and `12-get-matrix-blocks.F90` (commented out in `Prog.tests/CMakeLists.txt`), the stand-alone Makefile tests `Prog.tests/16-UDV/` and `18-UDV/` (byte-identical copies) and `mat_mod/11-ct/`. They look like tests but run nowhere. Found by the testsuite audit 2026-12-08 (`testsuite/AUDIT.md`, #103) | C (dead tests) | open: register or delete (owner's decision) |
| TA3 | GPU=host build (GNU, macOS, cb4d21dc), device path active, `compare_schemes.py --quick --max-bins 1`: with `Sequential_scheme = "delayed"` (static N_delay = auto, giving 1) or `"submatrix"` (auto and N_delay = 3) the device path made no low-rank proposal for tV, Z2_Matter and LRC_alpha (`GPU low-rank update counts: proposals 0, accepted 0`; LRC_alpha also delayed N_delay = 3), while the info file says `GPU delayed update` / `GPU submatrix update`: these runs took the standard per-vertex update, and the comparison with the standard scheme compared the standard update with itself. Hubbard, Kondo, Spin_Peierls and tV/Z2_Matter delayed N_delay = 3 did use it. The host path (`gpu_disable = .true.`) uses the low-rank update in every one of these runs (e.g. tV submatrix: 224000 proposals, 86684 accepted). Found by the low-rank count check of #93; cause in the device path not checked (no fault: the results are those of the standard update). Since #93 `lowrank-compare-schemes` runs with the device path off in GPU builds (`--gpu-build`) and checks the host counts; the device low-rank update is compared with the host by `gpu_e2e.py` | C (a scheme setting is silently not applied on the device; results correct) | open: the device path should use the scheme it reports, or report that it took the standard update |
| MAC2 | macOS arm64, gfortran debug flags of the CI debug job (`-ffpe-trap=invalid,zero,overflow`): every ALF run stops with SIGILL inside Accelerate's libBLAS (trap on an FP exception raised inside the vendor BLAS); same on the reference 2627a096. Without `-ffpe-trap` (`-O0 -fcheck=all`) the runs pass. Environment, not ALF code (Linux CI uses another BLAS) | C | open (found 2026-12-05 in ticket #16 checks) |
| QCF2 | Performance: with Jakob's pin the hopping is one dense N x N operator; its exponentials in `Op_exp` (single-threaded Kahan-summed N^3 loop, 4 calls per flavour, `CmplxExpOpT_init`) took ~13 min at every start at L = 56 (N = 3136); first seen as "12 min wall for 34 s CPU". Any large dense non-diagonal operator hits it (also upstream) | C (speed) | fixed on `production-QCF-pinning-RD` 06a8b3e8 (OpenMP over columns, bit-identical, start-up ~20 s); not on the lines yet |
| QCF3 | ifx 2025.3 on the Max 1550 does not keep `single` / `do` barriers inside `!$omp target parallel` (`num_threads(256)` does not help): a hand-written blocked device Cholesky gave wrong results. Rule: split such kernels into separate target regions. Check existing GPU-line kernels of that shape | B (wrong results in new kernels of that shape; none known on the line) | open (found 2026-12-01, `production-QCF-pinning-cholqr3` 63df52fb refuses that kernel in oneMKL builds) |
| QCF4 | `ALF_GPU_HOPD=1` (needs `ALF_GPU_DEBUG=1`) takes the `hopd_left` branch yet gives bit-identical results and no change of the hopping-wrap time, Mac and Max 1550 | C until understood (the opt-in may not take effect) | open, not understood (found 2026-12-01, mixed-precision R&D) |
| QCF5 | Test `walker_gate.py`: the parameter template set `N_walkers = 1` after the gate's own line, so the gate ran one walker only (identity for N_walkers > 1 untested); the generated parameter file has a duplicate `N_walkers` (ctest `walkers-gate` fails on 59a71e84) | B (test does not test what it claims) | fixed on `production-QCF-pinning-walker` (local, not on the line); to port to `-GPU` |
| L3 | Default-integer overflow at very large Ndim | C | partly fixed in `cm/feat/small-bugs-1` (7d0eb7d7: COMPARE mean, tempering GR count); Z9 tables open |
| BT1 | `testsuite/Build.tests/CMakeLists.txt` (ticket ALF#4) had no `enable_testing()`, so its ctest `gen-deps-subfolders` was never registered: `ctest` in `testsuite/tests` did not run it (the folder was built, the test list stayed empty). Found 2026-12-05 in ticket ALF#9 when its test there did not appear | C (a test that did not run; gen_deps.py itself unchanged) | fixed in `cm/dev/readability-9` (commit "testsuite: Build.tests registered with ctest") |
| BT2 | ctest `43-prog-checks-fail-fieldnan` failed once in a parallel `ctest -j6` (noMPI, Devel build, first run after the build) and passed alone and in two reruns; `cgr-phase-e2e` (Tempering build) failed once the same way while two builds ran in parallel on the machine; not reproduced, cause not found (a test sharing a file with a parallel one is likely). Seen 2026-12-05 in ticket ALF#10 | C (test flake, no result affected) | open for `cgr-phase-e2e` (not reproduced); the `43-prog-checks-fail` part is fixed with CT1 (same cause: shared `seeds` file) |
| T44-3 | Spin_Peierls parameter check (`Hamiltonian_Spin_Peierls_smod.F90` lines 287 and 293) uses `.and.` where `.or.` is meant: with SU(2) symmetry it accepts N_FL /= 1 if N_SUN = 2, and N_SUN /= 2 if N_FL = 1. N_FL = 2 with N_SUN = 2 then measures the dimer with the N_FL = 2 host formula, which is written for N_SUN = 1 (`Predefined_Obs_Dimer_mod`: "only works for N_SUN = 1"): not meaningful physics. The valid N_FL = 2, N_SUN = 1 is refused (line 287 with SU(2); without SU(2) the model stops at line 300), so no supported model reaches the N_FL = 2 dimer formula with N_SUN = 1. The device form of the N_FL = 2 dimer (#44) is tested on the accepted N_FL = 2, N_SUN = 2 set (53-gpu-obs `sp2f`, cover `Spin_Peierls-N2-F2`, replay and gpu_e2e `sp-fl2`): the same formula, any N_SUN. Not fixed: the check is model physics, out of scope of #44. The same two checks are in upstream ALF-QMC/ALF master (lines 299 and 305, checked 2026-12-06), so this is not a change of ours. It is not certain that the condition is wrong: N_FL = 1 with any N_SUN may be intended (SU(N)). What is certain is that the error message ("N_FL has to be equal to 1", "N_SUN has to be equal to 2") does not match the condition, and that the second check is never reached (the model stops later without SU(2)). Owner decision 2026-12-06: left unchanged while upstream has it Fixed 2026-12-08 (ticket #84, spec #82: owner wants it fixed before the alpha tag): both checks use `.or.`, so only N_FL = 1, N_SUN = 2 starts; ctests `36-Ham-smoke-Spin_Peierls-N<sun>-F<fl>`. The GPU cases that used the refused sets (53-gpu-obs `sp4`, `sp2f`, cover `Spin_Peierls-N4-F1` / `-N2-F2`, gpu_e2e and replay `sp-sun4`, `sp-fl2`, planted_44 defects 4, 9, 10) are removed: no supported model reaches the N_FL = 2 dimer device code now. Upstream master still has the `.and.`. | A (parameter check) | fixed in `cm/fix/t44-3-spin-peierls` (91dd9dd8) |
| T101-1 | Spin_Peierls `Part_scal` is twice the particle number: `Obser` sums `GRC(i,i,1)` twice (`Predefined_Obs_density(GRC, fl=[1, 1])`, before #28 `Grc(i,i,1) + Grc(i,i,1)`) and then multiplies by `N_SUN`, so with N_SUN = 2, N_FL = 1 it measures 2 N_SUN sum_i <n_i,sigma>. Found by `72-ham-weights-Spin_Peierls` (ticket #101): code 28.63, reference N_SUN sum_i C_ii = 14.32 at a fixed Green function. Copied from a two-flavour model (`GRC(i,i,1) + GRC(i,i,2)`). **Upstream: same** (master `Hamiltonian_Spin_Peierls_smod.F90`, `ZRho = ZRho + Grc(i,i,1) + Grc(i,i,1)`, checked 2026-12-08). Markov chain and every other observable unaffected | A (silently wrong observable) | fixed in `cm/fix/101-model-weight-tests`: `Predefined_Obs_density(GRC)` times N_SUN; SP `Part_scal` is half of the value of earlier versions (an intended change for upstream) |
| QCF1 | Mac, gfortran, GPU=host (libgomp host fallback): deadlock in `gpu_obs_mod` `measure_on` with `OMP_NUM_THREADS=2` (team barrier); 1 thread runs. Seen on `production-QCF-pinning` (GPU line + point defect), not checked on `-GPU` itself. Probably the same on `cm/dev/readability-integrate` 2627a096 (2026-12-05, ticket ALF#4): GPU=host Start run (Hubbard 6x6, 5 bins) with the default thread count did not finish after 13 min CPU; with `OMP_NUM_THREADS=1` it ends in seconds (not traced) **Cause (#109):** not ALF code. macOS libgomp (Homebrew GCC 16.2) hangs at random when the host fallback of a target region opens a parallel region with two or more threads: a 16-line program (`!$omp target teams distribute parallel do` in a loop) hung in 2 of 6 runs of 30000 regions with `OMP_NUM_THREADS=2` (also `target parallel do`, `num_teams(1)`); main thread in `gomp_team_end` (team barrier), the worker in the pool dock barrier of `gomp_thread_start` (`sample`). Not with 1 thread, `thread_limit(1)` or `OMP_THREAD_LIMIT=1` (0 of 6); `omp_set_num_threads(1)`, `omp_set_num_teams(1)`, `omp_set_teams_thread_limit(1)`, `omp_set_max_active_levels(0)` do not help (the fallback reads the global ICV, which these calls do not change), so ALF's `check_omp_num_threads` (unset -> 1 thread) never reached the device path. Linux libgomp (gcc 15.2, `intel` machine): 0 of 10 runs of 100000 regions. In ALF on the `-GPU-luis` tip the Start run (Hubbard 6x6) hung with 2 threads and unset, 3 of 3 each; the first hang seen was in `gpu_update_mod` `k_upd_prep`, so every device kernel is concerned, not only the measurement | B (hang, no wrong data) | fixed in `cm/fix/109-qcf1-omp-deadlock` (03c1bd11): GPU=host gives every `target teams` region `thread_limit(1)` (`OMP_TARGET_TL`, `omp_capabilities.inc`, set by `configure.sh GPU=host`); ctest `gpu-omp-threads`
| L4 | Restart not byte-identical for Langevin Ltau = 1 / HMC | C | fixed in `cm/feat/cbugs-1` (1738aa16) |
| U1 | `MPI_Sendrecv_UDV_state` (tempering exchange) sends U, V, D, L with counts from `ndim`, not from the array sizes: overrun when `N_part < ndim` (projector) | B | fixed in `cm/feat/cbugs-1` (42aec16e: U, V; d26814d9: D, L) |
| DP | Determinant phase underflow, CPU (CGR / DET_C) | A | fixed in aef50743 |
| DP-GPU | Determinant phase underflow, GPU line | A | fixed on the CM line with feature `gpu-stab` (step 1d, GPU=host: `k_det_phase` + the `LU_PHASE_SAFE` rule, test `52-gpu-stab` mode `phase`); device backends in step 2; not yet in every other GPU branch |
| H1 | NaN guards removed by -ffast-math | A | fixed by feature `nan-guards` (G and scale checks by bit pattern) |
| H3 | No measurements -> NaN observables | B | fixed by feature `b-batch-1` (start-up stop: NSweep < 1 or LOBS_ST > LOBS_EN) |
| H4 | confin with field value 0 -> NaN | B | fixed by feature `b-batch-1` (two-sided field check, types 1, 2, 4) |
| H5 | Global_tau_moves with partial Nt_sequential range | B | fixed in `cm/feat/b-batch-2` (commit "Wrapgr: …"; test 52) |
| H6 | Tempering with an odd number of replicas hangs | B | fixed by feature `b-batch-1` (start-up stop; upstream issue pending) |
| H7 | Bilayer_honeycomb potential/total energy wrong (also upstream) | B | fixed by feature `b-batch-1` on the CPU line (U/U2 per orbital half); GPU device weights fixed with feature `gpu-obs-tau` (step 1e: `gpu_obs_mod` uses U on the orbitals no <= Norb/2 and U2 above for the bilayer lattices; test `53-gpu-obs` case bil1/bil2 and control 2, e2e `mz-bilayer-honeycomb`); upstream issue pending |
| M1 | Dtau = 0 -> unbounded memory | B | fixed by feature `b-batch-1` (stop if Ltrot overflows) |
| M2 | Projector with Thtrot = 0 and Ltau = 1: out of bounds | B | fixed by feature `b-batch-1` (start-up stop for this combination; tau_p bounds unchanged) |
| M3 | Nwrap <= 0 accepted | B | fixed by feature `b-batch-1` (stop if Nwrap < 1) |
| M4 | Nt_sequential range not checked -> segfault | B | fixed by feature `b-batch-1` (range check when the range is not empty) |
| M5 | Langevin dt = 0 / Max_Force = 0 -> zeros; HMC/Amplitude edge cases | B | fixed in `cm/feat/b-batch-2` (commit "QMC_runtime_var: …"; start-up stop, test 42) |
| M6 | Precision Green up to 10 passes silently | B | fixed in `cm/feat/b-batch-2` (commit "control: …"; warning above 1e-3, test 51) |
| G6 | GPU line: negative control `ALF_GPU_FAULT=upd` acts only on the standard (rank-1) update, not on delayed/submatrix | C | fixed in `cm/feat/small-bugs-3` (7e375315; e2e cases fault-upd-delayed, -submatrix, -kondo-delayed); not on upstream master (no GPU code there) |
| G8 | GPU line: the stabilisation self-test `ALF_GPU_SELFTEST=3` reports a CGR phase difference of order 1 (1.8 - 2.0) between device and host for N_SUN = 2 models (Hubbard SU(2) `Mz = .F.`, Kondo, Spin_Peierls) and stops; G agrees to 1e-14, and the production runs agree (phase precision 1e-11, sign columns equal). Found in P2.6.1; reproduced on the unchanged base 5c0af0a4 (Hubbard SU(2)) | C | fixed in `cm/feat/small-bugs-3` (caf33c1a). Cause: the self-test `dl_state` copied U, V, D of the device state to the host object but not det_U, so the host CGR (tracked det) used the det of an earlier host decomposition (other pivots); G agreed, the phase did not. Production phase never affected. Tests gpu-stab-selftest-su2 (Hubbard SU(2) only; Kondo, Spin_Peierls not run separately) and -su2-lu (host oracle by LU); not on upstream master (no GPU code there) |
| GSD | GPU line: device array `G_st_d` (global tau moves) and the rank-r scratch `rk_g/rk_w/rk_c/rk_t/rk_p` of `gpu_update_mod` never freed | C | fixed in `cm/feat/small-bugs-3` (728fb7ec: `gpu_upd_finalize`, called by `Finalize_gpu`); device memory leak at the end of the run only; not on upstream master (no GPU code there) |
| L1 | master-only error-format bug | C | fixed on Code-modularity (Fakher) |
| L2 | confin from another L accepted silently | C | fixed in `cm/feat/p28-fuzz` (Z6) |
| G1 | GPU line: `ALF_GPU_SELFTEST` leaves test data in the device copy of G marked valid | B | fixed by feature `gpu-wrap-update` (step 1c; harmless in 1b, where the sweep did not use the mirror) |
| G2 | GPU line: wrapped G (device wraps and updates, step 1c) less accurate than on the CPU: Precision Green mean 1.4 - 2.5x the CPU value, same chain | B | fixed by feature `gpu-hopd-optin` (cause: dense hopping product `Hd`; now opt-in, `ALF_GPU_HOPD=1`) |
| G3 | GPU line: the device precision check (`Control_PrecisionG_vals`, step 1d) kept the fixed abort threshold 10 and ignored `ALF_UNSTABLE_THRESHOLD` (CPU-line feature `unstable-threshold`, merged in parallel with 1e) | B | fixed by feature `gpu-hopd-optin` (uses `G_thresh` like `Control_PrecisionG`) |
| G5 | GPU=nvidia (nvfortran 25.7): a complex(8) host scalar read in a serial `!$omp target` region loses its imaginary part; hits `k_cgr_phase` (`ph0`) in the LU phase mode | B | fixed in feature `gpu-nvidia` (`map(to: ph0)` in `k_cgr_phase`; gpu-port and the production branches are not affected) |
| MK | Makefile: Prog objects not rebuilt after Libraries/Modules changes | B | fixed in `cm/feat/b-batch-2` (commit "build: …"; test 50) |
| P1 | Op_V_is_symmetric slow (start-up, Symm = .T.) | B | fixed in a9fdbd64 (CPU line) |
| R1 | GPU=amd: rocSOLVER's blocked `zgeqrf` (ROCm core-7.14) returns NaN with info = 0 when a 64-column block has tau = 0 (identity-like input, n >= ~200); the own HIP QR covers only m <= 2304 | B | fixed by feature `gpu-amd` (step 2: NaN test after every hipSOLVER `zgeqrf`, recomputed with the unblocked `rocsolver_zgeqr2`; test `55-linalg-hip` identity n = 200, 2400); rocSOLVER report pending |
| R3 | GPU=amd: the HIP slice kernel `hk_vslice_r` (feature `gpu-amd`) read `V_meta` with a fixed stride 4; feature `p26-models` (merged d1e0dce6) widened `V_meta` to (8, Nop, N_FL), so every GPU=amd run of the GPU line from d1e0dce6 on used wrong vertex factors (Hubbard 4x4 Mz: stop "CGR: la_zqrpp (-101: NaN or Inf in the matrix)") | A (GPU=amd only) | fixed by feature `gpu-amd-r3` (stride `size(V_meta,1)` passed to the kernel) |
| I1 | ifx 2025.3 (SuperMUC-NG Phase 2; GPU=intel and GPU=none alike), `LRC` Hamiltonian (type 3 field, `lrc-lang-4x4`, `lrc-lang-12x12`, `mod-LRC`, `LOG/mod-LRC`): the run aborts with `double free or corruption (!prev)` (rc -6) right after `Test LRC: 0 0 0`; the same abort with `ALF_GPU_DISABLE=1`. The CPU (GNU, GPU=none) and GPU=host/nvidia/amd runs of the same cases pass. Checked: an ifx GPU=none build (same tree, noMPI) aborts the same way on `mod-LRC` and `lrc-lang-4x4` (rc -6), so it is the ifx build of the LRC host code, not the GPU path. Reproducer: `p25_run.py --build serial --exe <ifx GPU=intel ALF.out> --only mod-LRC cases_main.py` (evidence `results_max1550.tsv`, P2.5 job 567922). Stops with rc != 0, no wrong data. Cause (found by feature `rf-intel2`, ifx `Devel` build on SuperMUC, bisected by variants of `LRC_Print`): the ifx 2025.3 runtime corrupts the heap when one unit gets formatted writes (`F16.8`) and then list-directed writes (`Coulomb_Rep` of `LRC_Print`); the abort is at `Close`. ASan sees nothing (runtime library). | B | fixed in `cm/feat/rf-intel2` (explicit format for the `E_int` lines of `LRC_Print`; the file `Coulomb_Rep` changes its last 36 lines from list-directed to `ES25.16`, no effect on any result) |
| G10 | GPU line common code (P2.6.1, `p26-models`): Spin_Peierls 12x12 (type-4 J vertices), standard update: Precision Green of the device path ~30x the CPU value (GPU=host 2.6e-10 vs 9.0e-12, MI210 likewise), same chain, observables drift up to 1.8e-7. Cause: the device rank-r accept used the Woodbury form G - G(:,P) W R (W = X Tri^T) instead of Upgrade2's grouping (G(:,P) X)(Tri^T R). The H100 evidence (big-sp-std OK) came from nvfortran without -ffast-math; the same tree fails on GPU=host | B | fixed by feature `p26-g10` for the common OpenMP kernels (GPU=host, CUDA, oneMKL; device / CPU 1.10, observables 1.8e-9; test `gpu-state-e2e` case `sp12-precision`); GPU=amd: fixed by feature `gpu-amd-g10` (merged 1b27f175: `alfhk_rk_accept` takes X and Tri) |
| G11 | CPU delayed / submatrix updates (`lowrank_update_mod`, Woodbury form with K = Delta Mat^-1): Spin_Peierls 12x12, Precision Green 2.5-2.8e-10 against 9.0e-12 of the standard update (same model, same seeds); the device delayed path uses the same form and gives the same. Same mechanism as G10 | B | fixed on the CPU line (f708694b, `cm/feat/g11`) and on the device (`cm/feat/gpu-g11`: `k_gen_accept` takes X and Tri, GPU=host / CUDA / oneMKL; GPU=amd delayed uses the same OpenMP kernel) |
| Z1 | NaN/Inf in a real model parameter: NaN results (rc 0) or segfault | B | fixed in `cm/feat/p28-fuzz` |
| Z2 | NaN/Inf in a real `&VAR_QMC` parameter (Amplitude = Inf freezes the chain) | B | fixed in `cm/feat/p28-fuzz` |
| Z3 | NBin < 1 or a measuring interval outside 1..Ltrot: nothing written / NaN, rc 0 | B | fixed in `cm/feat/p28-fuzz` |
| Z4 | NaN field values pass Fields_test, then segfault | B | fixed in `cm/feat/p28-fuzz` |
| Z5 | confin_0.h5 read without error checks: heap overflow, undefined seed | B | fixed in `cm/feat/p28-fuzz` |
| Z6 | Text confin with more values than fields accepted (= L2) | C | fixed in `cm/feat/p28-fuzz` |
| Z7 | data.h5 that HDF5 cannot open: every bin lost with rc 0, or abort at the end | B | fixed in `cm/feat/p28-fuzz` |
| Z11 | `ham_T = 0` (all hoppings zero, checkerboard): segfault in the checkerboard test (family tables never set up) | B | fixed in `cm/feat/p28-round2` |
| MK1 | Makefile `test_compiler_set`: unquoted ALF_FC breaks for a two-word compiler (`mpiifort -fc=ifx`) | C | fixed in `cm/feat/small-bugs-1` (d79ebd08) |
| W1 | ifx `-std08`: ~150 warnings #5268 (lines > 132 characters) | C | fixed in `cm/feat/small-bugs-1` (8f8e4904) |
| CI1 | flaky ctest `41-check-phase-fail`: output not flushed before MPI_ABORT | C | fixed in `cm/feat/small-bugs-1` (1baf8f80) |
| Z8 | "Switch to LOG" message for absurd but finite inputs (U = 1e5, field 1e3) | C | fixed in `cm/feat/small-bugs-1` (86082b42) |
| Z10 | Namelist errors stop with the bare gfortran message ("End of file") | C | fixed in `cm/feat/small-bugs-1` (b3fd2067) |
| Z12 | `nint(Beta/Dtau)` / `nint(Theta/Dtau)` trap (SIGFPE) in `-ffpe-trap=invalid` builds before the range checks (Dtau = 0 or 1e-300, Theta = 1e9); in every model file | C | fixed in `cm/feat/small-bugs-1` (094fd506) |
| Z13 | Beta not a multiple of Dtau accepted silently: simulated beta = Ltrot x Dtau (Beta = 1, Dtau = 2 runs at beta = 2; only the info line `dtau,Ltrot_eff` shows it) | C | fixed in `cm/feat/small-bugs-1` (9e045988) |
| L5 | Tempering messages | C | fixed in `cm/feat/small-bugs-1` (7e7a1718) |
| HF1 | CPU path (pre-existing, upstream): `HMC_update` (non-sequential) left `L_Forces = .true.` after a sweep and reset it only for `Sequential` or `Global_MALA_moves`. With `Global_moves` or the tempering exchange (TEMPERING without PARALLEL_PARAMS) the fields change before the next HMC step, which then reused `Det_vec_old`, `Phase_det_old` and the forces of the old configuration (`Langevin_HMC_mod.F90` HMC branch): wrong acceptance, broken detailed balance (z ~ 7 against an independent reference). `MALA_update` reset correctly. Langevin mode cannot meet this (`apply_Langevin_overrides` switches Global_moves and the exchange off). Found by the rf-intel2 review; upstream issue ALF-QMC/ALF#664. Formerly listed as L1 in the rf-intel2 branch (renamed: L1 exists above) | A (CPU path, silent; GPU path inherited it) | fixed in `cm/feat/fix-lforces` (`353dc55b`, CPU merge `e228204e`); the GPU refusals of HMC with Global_moves and with the tempering exchange are lifted in `cm/feat/gpu-followup-1` |
| L6 | GPU line: confin 0 gives finite wrong numbers (device factor of field 0 = 1) | B | fixed by the H4 field check (`b-batch-1`, two-sided check in `Fields_test`, which runs in `Fields_in` at `Setup_walker_fields` before `Setup_gpu`); verified on `-GPU` b47d71ec: a `confin_0` with every field 0 stops with the H4 message on GPU=host (rc 5), test `gpu-confin-zero` (`cm/feat/bugs-gpu-1`) |
| PJ1 | GPU path (GPU=host, p26-langevin on the base line and the same for HMC / global MALA since rf-intel2): projector with Langevin, HMC or global MALA and `Ltau = 1` gave wrong equal-time and time-displaced observables (`proj-langevin-tau1`: scaled diff 1.8e+02, `proj-hmc-tau1` 8e+01 against the CPU path). Formerly listed as L2 in the rf-intel2 branch | A (GPU path, silent) | fixed in `cm/feat/bugs-gpu-1`: cause was `gpu_stab_get_st` (used by `gpu_lang_reset` to fill the host `udvst` for `Tau_p`), which copied the full-width U and the V of the device storage and allocated a V on the host objects, while the projector `Tau_p` / `CGRP` read U with N_part columns and no V (the sweep path, `gpu_stab_exchange`, always did this right); not `udvl` / `udvr` as suspected. The refusal is lifted; cases `proj-langevin-tau1`, `proj-langevin-mz-tau1`, `proj-hmc-tau1`, `proj-mala-global-tau1` agree with the CPU path |
| H2 | Large beta: scale overflow in CGR -> NaN | B | fixed in `cm/feat/bugs-cpu-1` as a clear stop: `CGR_check_overflow` (default and STAB1/STAB2 branches of `cgr1_mod`) stops when the scaled matrix overflows, names the largest scales and says to configure with LOG, which runs these inputs; STAB3 also fails (the scales themselves overflow); no correct default-path result is possible without log scales on gfortran builds (nvfortran, GPU=nvidia, H100: the same input U 8 / Beta 30 runs correctly, Ener -8.4, Precision Green 7e-12, because its |z| and QR do not overflow; the guard does not fire there); inputs that do not overflow are bitwise unchanged (16/16 cases); test `h2-large-beta` |
| WF | Trial wave function normalisation, large N_part | B | fixed in `cm/feat/bugs-cpu-1` for the overflow case; stock models (left = right trial function, overlap = identity) are not affected up to N_part = 800 (Ndim 1600), measured. `WF_overlap` formed `(1/Det(Mat))^(1/N_part)` from the raw determinant, which under- or overflows when the left and right trial functions overlap little (rotated trial function, overlap eigenvalues cos 1.5: N_part = 200 gave Inf/NaN, cos 1.2: N_part = 400; the complex power squares the magnitude, so det above 1e154 or below 1e-154 fails already); now a log|det| / phase of an LU decomposition is used only when the raw value is Inf, NaN or outside 1e-100 .. 1e100, so every other run is bitwise unchanged (16/16 cases); test `55-wf-overlap` |
| T28-1 | GPU=amd (MI210, gfortran amdgcn offload, ROCm env from `configure.sh`): the device variant of the slot measure (ticket #28, `gpu_measure_mod`) aborts with `HSA_STATUS_ERROR_MEMORY_APERTURE_VIOLATION` (libgomp: GCN fatal error) and the process then hangs, for models whose plan holds a dimer step: Kondo (S3 test `53-gpu-obs` case kondo, e2e `kondo-delayed-N4`) and Spin_Peierls (case sp). Hubbard, tV and LRC pass on the same device (S3 <= 2e-15). Same family as R2 (gfortran amdgcn kernels). HIP is compile-only for the readability project. Way around: `measure = host` in the acceleration file, or `ALF_GPU_NOOBS=1`. Since ticket #28's follow-up commit, GPU=amd declines plans with a dimer step: the host variant measures (G to the host by `gpu_g_host`), reason 'dimer correlation on GPU=amd (KNOWN_ISSUES T28-1)' in the info file; 53-gpu-obs expects the decline there. The device dimer kernel under gfortran amdgcn is still broken | B (crash, not silent; HIP is compile-only) | worked around (found 2026-12-06 in ticket #28; kernel open) |

## Determinant phase underflow for N >~ 3000 (L >~ 54) in CGR / DET_C

- **Applies to:** upstream master (`4c690b04`) and `Code-modularity` before the det-phase merge: the CPU
  code. **Fixed on this line by the det-phase feature** (see Fix below); still open upstream.
- **Status:** **confirmed on the CPU at L = 64, Nt = 16 (acceptance 0.217; control L = 48:
  0.322)** — Helma job 1451287, 2026-11-25 (Hubbard square, U = 5, 1 sweep, 32 threads). That CPU
  binary was built from the `gpu-port` tree, whose `mymats_mod.F90` (`DET_C`) is byte-identical to
  upstream master `4c690b04` and whose `DET_C`/phase lines of `cgr1_mod.F90` are unchanged.
  First found on the GPU port (entry below).
- **Cause:** `DET_C` (`Libraries/linalg/mymats_mod.F90`) multiplies the raw LU diagonal,
  `det_C = det_C*mat(i,i)`. For a unitary matrix |det| = 1, but the running product underflows
  double precision for large N. `CGR` (`Prog/cgr1_mod.F90`) forms the phase as
  `PHASE = CONJG(DET_C(RHS, N_size)); PHASE = PHASE/ABS(PHASE)` with RHS = U_R^dagger U_L (default,
  STAB3 and LOG builds; STAB1/STAB2 call `DET_C` in the same way), so the phase can become
  0/0 = NaN. The Metropolis weight is then NaN and every proposal is rejected, with return code 0,
  a finite G and NaN observables. `Control_PrecisionP` does not notice (comparisons with NaN are
  false). The same function is used by `Op_set` (`Prog/Operator_mod.F90`, normalisation det U = 1),
  the likely cause of the documented `Op_set` failure at Ndim = 4096.
- **Evidence:** the CPU run above; the GPU line (entry below). Numerically, the LU diagonal of a random
  unitary matrix (numpy/scipy, `lu_factor`) has a running product with minimum ln|P_k| = -676
  (N = 2000), -1024 (N = 3000), -1367 (N = 4000); the limit is -708, so the raw product is exactly
  0 for N = 3000 and 4000.
- **Who is affected:** runs with N >~ 2950 (square lattice L >~ 54). L <= 48 is not affected.
- **Fix (det-phase feature, 2026-11-25):** `LU_PHASE_SAFE` (`MyMats`) checks a raw LU product whose
  phase is all that is used: it is kept bit for bit if it is finite, in [1e-250, 1e250] and agrees in
  phase with the product of the normalised factors, otherwise that normalised product (modulus 1) is
  used. `DET_C_PHASE` = `DET_C` + this check; `INV_C` has an optional `DET_PHASE`. Used in `CGR` (all
  STAB variants), `Op_set` and `Compute_Fermion_Det` (`Global_mod`; there the magnitude enters
  `log|det|` and would have been log 0). `Control_Check_Phase` at the end of `CGR` stops the run if
  the phase is NaN, Inf or not of unit modulus. Normal runs are unchanged bit for bit (16 regression
  scenarios); tests `14-det-phase`, `41-check-phase-fail`. `DET_C` itself is unchanged (its
  magnitude matters elsewhere). Large-N check (Helma job 1457891, ifx + MKL, Hubbard N_FL = 2, Mz = .F., U = 5,
  Nt = 16, 1 sweep): L = 64 acceptance 0.2182 before, 0.3197 after; L = 48 identical (0.3193). Merged as aef50743.
  Whether and how this goes to the upstream developers is the owner's decision.
- **Since cpu-s1 (CG-ALF S1 on the CPU line):** the default `CGR` (default, STAB3, LOG builds) takes the phase from
  the det(U) tracked by the UDV states (Householder reflectors of the QR, modulus 1) and calls no LU, so `DET_C`
  is not on this path any more; `ALF_CGR_LU=1` restores the LU above, `ALF_CGR_LU=2` compares both.
- **See:** branch `fix/det-phase-underflow` (GPU line), `docs/gpu/KNOWN_ISSUE_DET_PHASE_UNDERFLOW.md`.

## Build: Prog objects do not depend on the modules of Libraries/Modules

- **Found:** 2026-11-25 (det-phase work). `Prog/.deps.mk` (from `Prog/gen_deps.py`) lists only the
  dependencies between `Prog/` modules. After a change of an interface in `Libraries/Modules`
  (e.g. a new optional argument of `DET_C` in `MyMats`), `make` recompiles the library but not the
  `Prog/` objects that use it; they keep calling the old interface. Seen as a segmentation fault in a
  projector run (`WaveFunction_mod.o` calling `DET_C`), gone after `make clean`.
- **Who is affected:** incremental builds after library changes. CI and fresh builds are not.
- **Workaround:** `make clean` (or `make cleanprog`) after changing anything in `Libraries/Modules`.
- **Fixed** in `cm/feat/b-batch-2` (commit "build: Prog objects rebuilt after Libraries/Modules changes"):
  `Prog/Makefile` makes every object depend on the `.mod` files of `Libraries/Modules` (gfortran rewrites a
  `.mod` only when the interface changes) and `ALF.out` on the two archives. Test `50-make-lib-deps`.

## Trial wave function normalisation for large N_part (suspected, not checked)

- `WaveFunction_mod` normalises the trial wave function with `Det(Mat, N_part)` (= `DET_C`), whose
  raw LU product can under- or overflow for large `N_part` as above. Here the magnitude matters, so
  `DET_C_PHASE` is not a fix; a log-determinant would be. Projector runs with large N_part only.
  Status: suspected from the code, not reproduced (P2.8).
  **Reproduced and fixed (`cm/feat/bugs-cpu-1`):** the stock trial function (left = right, orthonormal eigenvectors) has overlap matrix = identity and is fine up to N_part = 800;
  a rotated right trial function (overlap eigenvalues cos th) gives Z_norm = Inf / NaN once cos(th)^N_part leaves the double range (N_part = 200 at th = 1.5). Fix: log|det| and phase from an LU
  decomposition, only when the raw determinant is zero, Inf or NaN; test `55-wf-overlap` (the baseline fails it).

## G11. Delayed / submatrix rank-r accept loses precision (Woodbury form)

- **Applies to:** `lowrank_update_mod` (`Sequential_scheme = "delayed"` and `"submatrix"`) before `cm/feat/g11`; the
  device delayed general path (`k_gen_accept`, GPU line) had the same form until `cm/feat/gpu-g11`.
- **Symptom:** Spin_Peierls 12x12 (Beta = 2, U = 1.5, Lambda = 0.1, omega0 = 0.5, N_delay = 4, 4 sweeps, Ltau = 0):
  Precision Green mean standard 4.2e-11, delayed 1.05e-9 (24.8x), submatrix 1.2e-9 (28.6x). (GPU line, other settings:
  9.0e-12 against 2.5-2.8e-10.) Hubbard and the other rank-1 models are not affected.
- **Cause:** as G10 on the GPU line. The non-diagonal rank-2 vertices (type-4 J terms) were applied as
  `G - (G(:,P) Delta Mat^-1) V^T` (K = Delta Mat^-1 by LU); Upgrade2 applies `G - (G(:,P) X) (V Tri)^T` with the r x r
  factors X, Tri of its Sherman-Morrison recursion (X Tri^T = Delta Mat^-1 in exact arithmetic). In the submatrix
  scheme the loss also comes from the M representation itself: with Upgrade2's grouping inside M it stays at 24.5x.
- **Fix (`cm/feat/g11`):** `Accept_xtri` (same recursion as Upgrade2 and the device `rk_xtri`) gives X, Tri from the
  cached G_PP (`prop_Gpp`, stored by Lowrank_propose). Delayed rank r >= 2: new columns `X = G(:,P) X`, `Y = V Tri`.
  Submatrix: a non-diagonal rank r >= 2 vertex flushes first and is applied to G directly (`Accept_direct`, as
  Upgrade2, the same as the GPU submatrix path); diagonal rank r >= 2 vertices use `(a X)(Tri^T b^T)` in M. Rank 1 is
  unchanged (bit for bit), so is the default scheme (standard). After: delayed 1.08x, submatrix 1.00x; CPU time of
  the test unchanged (2.1 s each). Regression test `62-rank-r-precision` (Lowrank.tests, ratio <= 2).

## Input fuzzing and size probes 2026-11-27 (P2.8.3, P2.8.1)

Harness `testsuite/fuzz/fuzz_inputs.py` (helper `h5mut.f90` for HDF5 files): each case starts from
`Scripts_and_Parameters_files/Start` (4x4 Hubbard, Beta = 1, 3 sweeps, 2 bins, Ltau = 0), changes one input
(`parameters`, `seeds`, `confin_0`, `confin_0.h5`, `data.h5`) and runs `ALF.out` with 60 s and 2 GB limits. Outcome
classes: clean stop (ALF message), runtime stop (gfortran message with file and line), memory stop (gfortran
"Error allocating N bytes"), crash, hang, NaN (rc 0 with NaN in an observable or the precision lines), frozen
(acceptance 0), runs. 102 text cases and 14 HDF5 cases (GNU, noMPI, melmac): on `Code-modularity-CPU` 9dc3037a
13 text and 6 HDF5 cases fail, with the fixes none. CTest: `54-fuzz-*` to
`61-fuzz-*` (serial builds), unit cases `42-...-lobs_window`, `42-...-nbin`, `43-...-fieldnan`. The
claude-bughunter plugin was not available in the session that ran this (triage by hand, same classes).

- **Z1. NaN/Inf in a real model parameter** (B). `ham_U = NaN`: no interaction operator is built (`abs(U) > eps` is
  false), return code 0, `Pot_scal`/`Ener_scal` NaN, every other observable that of the free system. `Phi_X = NaN`:
  rc 0, `Kin_scal`/`Ener_scal` NaN, Green and spin correlations finite. `ham_T = NaN`: segfault in
  `test_checkerboard_decomposition` (Predefined_Hop_mod). The namelist reader accepts `NaN` and `Inf`. **Fixed:** the
  generated `read_parameters` (`Prog/parse_ham_mod.py`) calls `Check_finite_parameter` (runtime_error_mod, bit-pattern
  test) for every real parameter of every model; `Prog/Makefile` regenerates the readers when the generator changes.
- **Z2. NaN/Inf in a real `&VAR_QMC` parameter** (B). `Amplitude = Inf` (continuous fields): acceptance 0, the chain
  never moves, finite results, rc 0; `Amplitude = NaN` stopped with the wrong message "Amplitude = 0"; `CPU_MAX = NaN`
  accepted; Langevin with `Max_Force = Inf` ran without a force cap. **Fixed:** `read_and_broadcast_QMC_var_and_ham_name` checks CPU_MAX, Amplitude and the Langevin/HMC/MALA
  step sizes and forces.
- **Z3. No bins or no measured time slice** (B, H3 class). `NBin = 0` or `< 0` (without CPU_MAX): rc 0, no bin, no
  output file. `LOBS_ST = -5, LOBS_EN = -1` (also `LOBS_ST > Ltrot`): the window is not empty, so the H3 check passes,
  but no slice is measured: NaN in every equal-time observable, rc 0. **Fixed** in
  `set_default_values_measuring_interval`: stop if the window has no slice in 1..Ltrot or NBin < 1 without CPU_MAX.
- **Z4. NaN field values pass Fields_test** (B). All type tests compare with NaN, which is false, so a NaN field
  (from `confin_0.h5`) passes and the run segfaults in `Op_mmultR` (index from the field value). **Fixed:**
  Fields_test stops on any NaN or Inf field (bit-pattern test).
- **Z5. confin_0.h5 is read without any error check** (B). A file of a larger lattice (L = 6 into L = 4): the
  dataset is read into the smaller buffer, heap corruption, SIGABRT. Missing or short `seed` dataset: HDF5 error
  messages, then the run goes on with an undefined seed, rc 0. An unreadable file (empty, truncated, garbage) left
  seed and fields undefined; only the type test of the discrete fields stopped it (continuous fields would have run on
  garbage). **Fixed:** `Fields_read_conf_h5` checks the open, the existence, rank and shape of both datasets and
  every read.
- **Z6. Text confin with more values than fields** (C, = L2). A confin of L = 6 (or of a larger Beta) in an L = 4
  run: the first values are used, rc 0. **Fixed:** `Fields_read_conf` stops if a non-blank line follows the last
  field. Fewer values already stopped (gfortran "End of file").
- **Z7. data.h5 that HDF5 cannot open** (B). A garbage `data.h5`: every bin's `h5fopen` fails unchecked, 600 KB of
  HDF5 messages, rc 0, no bin saved. A truncated one: the run aborts (SIGABRT) after the last sweep, results lost.
  **Fixed:** `Init_hdf5_file` stops at start-up if an existing data file cannot be opened (or a new one cannot be
  created); Print_bin stops if the open fails during the run.
- **Z8. "Switch to LOG" for absurd but finite inputs** (C, fixed in cm/feat/small-bugs-1 (86082b42)). `ham_U = 1e5`, `ham_T = 1e200`, `ham_chem = 1e5`,
  a continuous field of 1e3: the run stops with "At least one scale is NaN or Inf. Switch to LOG is required.", which
  points at the build instead of the input.
- **Z9. Size limits** (C, open; P2.8.1, adds to L3). Static scan for default-integer products of sizes:
  `Control_All_Finite(A, Ndim*Ndim)` (control_mod, the nan-guards check) overflows for Ndim >= 46341, the loop is then
  skipped and the guard passes silently; `MPI_Sendrecv_UDV_state` (`n = ndim*ndim`, tempering) and the L3 entries
  likewise. Runs: L = 200 stops in `lattices_v3_mod.F90:350` allocating 6.4 GB for an integer table of Latt%N^2
  entries, before G (25.6 GB) is allocated: the lattice tables are O(N^2) memory. Ltrot = 1e8 / 2e9 (Beta = 1e7 / 2e8)
  stop cleanly with gfortran's "Error allocating ... bytes" (25.6 GB / 512 GB for the fields). Dtau = 1e-300 stops with
  the M1 message, except in builds with `-ffpe-trap=invalid` (CI "MALA ... (debug)"): there `Ltrot = nint(Beta/Dtau)`
  (in every model) traps with SIGFPE before the check. `N_SUN = 200`, Ltrot = 1,
  the 1-D chain and L = 1 behave. None of the overflows is reachable at today's sizes (G alone would need >= 32 GB).
  **Partly fixed in `cm/feat/cbugs-1` (fb71281d), sites changed:** (1) `Control_PrecisionG` (control_mod.F90): the two
  `Control_All_Finite(A|B, Ndim*Ndim)` calls are replaced by `Control_All_Finite_Mat(A, Ndim)`, a loop over the columns with
  the same element order (bitwise unchanged; no product); (2) `MPI_Sendrecv_UDV_state` (udv_state_mod.F90): U and V go in blocks of
  whole columns of at most 2**30 elements (one block as before for ndim <= 32768; the shapes are those of the arrays, V is skipped in the projector case; the routine
  is called in the tempering exchange of the walker state, Global_mod.F90, and was run once with a reduced block size). Unit test `65-control-finite`. A scan of Prog, Libraries/Modules and the
  Hamiltonians for other products found only single products of two linear sizes (`Latt%N*Norb`, `N_op` sums), which are
  below 2**31 for every Ndim up to 20000 and are left. **Still open:** (a) the MPI count `n = size(nsigma_old%f,1)*size(nsigma_old%f,2)`
  in the tempering exchange (Global_mod.F90, N_op*Ltrot > 2.1e9, L3); (b) the O(N^2) lattice table `Latt%imj(LQ,LQ)` (default
  integer, 4 bytes) with LQ = Latt%N unit cells, not restructured: 4 LQ^2 bytes = 1.6 GB at LQ = 20000 (Norb = 1, Ndim = 20000),
  6.4 GB at LQ = 40000 (L = 200 square), 0.4 GB at Ndim = 20000 with Norb = 2; for comparison G alone is 16 Ndim^2 bytes
  (6.4 GB at Ndim = 20000, 34 GB at 46341), more with Test, GR_Tilde and the UDV states.
- **Z10. Namelist errors** (C, fixed in cm/feat/small-bugs-1 (b3fd2067)). A missing namelist, an unknown key or a wrong type stops with the gfortran
  runtime error and the file and line of the READ ("End of file", "Cannot match namelist object name l3"), rc 2.
  Clear enough for a wrong key; "End of file" for a missing `&VAR_lattice` does not name the namelist.
- **Z11. `ham_T = 0` segfaults** (B, P2.8.2). With every hopping zero (atomic limit) the Hubbard model sets
  `N_bonds = 0` and no checkerboard families; `test_checkerboard_decomposition` still read `L_Fam(1)` (unallocated,
  SIGSEGV; with `-fcheck=all` "Index '1' of dimension 1 of array 'this%l_fam' below lower bound"). **Fixed:** the test
  returns at once if there is no bond. `ham_T = 0` then runs (finite output); regression test `62-fuzz-param-edges`.
- **Z12. `nint` traps in trap builds** (C, fixed in cm/feat/small-bugs-1 (094fd506); P2.8.4). In a build with `-ffpe-trap=invalid,zero,overflow`: `Dtau = 0`,
  `Dtau = 1e-300` and `Theta = 1e9` stop with SIGFPE in `Ltrot = nint(beta/dtau)` / `Thtrot = nint(theta/dtau)`
  (every `Hamiltonian_*_smod.F90`) before the Ltrot checks of `Validate_Ham_Variables` can print their message; in normal
  builds the message is clean. Fix = a range test before each `nint` in all model files (not done: touches every
  Hamiltonian). Also in trap builds (by design, the trap does its job): `ham_U = 1e5 / 1e308`, `ham_T = 1e200`,
  `ham_chem = 1e5`, continuous field 1e3 trap on overflow instead of the "Switch to LOG" stop of Z8.
- **Z13. Beta not a multiple of Dtau** (C, fixed in cm/feat/small-bugs-1 (9e045988); P2.8.2). `Ltrot = nint(Beta/Dtau)`: `Beta = 1, Dtau = 2` simulates
  beta = 2 (Ltrot = 1), Precision Green 4e-6, rc 0, no warning; the info file shows `Beta` and `dtau,Ltrot_eff` side by
  side, nothing else. A warning needs Beta and Dtau in `Validate_Ham_Variables`, which are model variables.
- **Checked and fine:** missing/empty parameters file, CRLF line ends, tabs, a UTF-8 BOM, duplicate keys (last wins),
  Beta/Dtau/Theta NaN, Inf, < 0, 1e-300 (Ltrot/Thtrot checks), Ltau, N_SUN, N_FL, L1/L2 out of range, unknown
  ham_name or lattice, seeds missing/empty/garbage/real/huge/binary (gfortran stops), seeds 0 and negative (run),
  confin empty/truncated/garbage/binary/too short/field 0, 3, 0.5, NaN as text, both confin_0 and confin_0.h5,
  continuous fields NaN/Inf (stopped, see Z8 for the message), `CPU_MAX < 0`, huge Nwrap, N_Phi, NSweep (runs).
- **Round 2 (P2.8, 2026-11-29), checked and fine** (CPU line `c2c20f79`, GNU 14.2 on melmac, Apple gfortran 16 on the Mac):
  - parameter edges (harness cases `edge_*`, 43 cases): Beta tiny / 0 / < 0 / 40, Dtau large and > Beta (Z13), Ltrot = 1 and 2 with
    Ltau, Nwrap = 1, 7, > Ltrot, 0, < 0, U = 0, < 0, 1e3, T < 0, N_SUN 1, 3, 4, odd with Mz, N_FL 2 without Mz, 3, Nt_sequential
    out of range / start > end, `Sequential_scheme` unknown, N_delay 0, 1, < 0, 100000 (delayed and submatrix), Theta 0, < 0,
    Beta > Theta, Ltau = 1 with Projector, NSweep 0 / < 0: clean stop or finite run with Precision Green <= 1e-8 (4e-6 for Z13).
  - `-ffpe-trap=invalid,zero,overflow -fcheck=all` Devel build: 102 of 103 CTest tests pass (the baseline fuzz test fails on Z12); the
    whole fuzz harness (145 cases) finds only Z11 (before its fix), Z12 and the overflow traps of Z8.
  - AddressSanitizer + UBSan build: the fuzz harness (142 cases, without the memory-limit cases) and the 16 `test_branch` scenarios:
    no report, scenario output identical to the plain build to 4e-12 (confout identical).
  - STAB1 / STAB2 / STAB3 / LOG against the default build, 16 scenarios, same seeds (`testsuite/Lowrank.tests/compare_stab.py`):
    <= 5e-8 everywhere (Spin_Peierls 9e-9, rest <= 5e-11); HMC_1 differs by 2e-8 .. 4e-7 in all four (HMC trajectories amplify round-off,
    confout differs; not a bug).
  - delayed / submatrix against standard (`compare_schemes.py`, `--n-delay 0 3 -1`, test models, serial; tempering 2 replicas with
    `--n-delay 0 3`): strict (confout byte-identical) and within tolerance.
  - CPU_MAX truncation and restart: serial (4 truncation points), MPI 2 and 3 ranks, tempering 2 replicas on 4 ranks (3 points each):
    every output file byte-identical to the uninterrupted run; ranks and replicas stop after the same bin. OMP_NUM_THREADS 2, 4, 8:
    byte-identical to 1 thread.
  - Not done: valgrind (no valgrind on melmac; the CI job `Valgrind GNU` covers it); ED reference for a second model (P2.8.7: no
    ~200-line script written; the Hubbard chain stays the only ED reference, open); the claude-bughunter plugin (P2.8.8, needs the
    owner to switch it on); attack 1 of the list (size limits) beyond Z9.
- **Not checked:** MPI, tempering and PARALLEL_PARAMS input handling (several ranks reading partly corrupted files),
  models other than Hubbard, the analysis programs, the Intel compiler.

## Small bugs batch 1 (2026-11-30): MK1, W1, CI1 and the fixes of Z8, Z10, Z12, Z13, L3, L5

Branch `cm/feat/small-bugs-1` (one commit per bug; results bitwise unchanged). Upstream drafts: `docs/ai/phase2/upstream_issues/small-bugs-1.md`.

- **MK1** (C, fixed in d79ebd08). The Makefile test `[ -z ${ALF_FC} ]` was unquoted and `command -v ${ALF_FC}` got two words for `ALF_FC="mpiifort -fc=ifx"`: the shell printed `[: binary operator expected`. Also on upstream master (Makefile:41, 46).
- **W1** (C, fixed in 8f8e4904). ifx with `-std08` warns #5268 for every line > 132 characters; `-diag-disable=5268` added for ifx only. Also on upstream master (configure.sh:202). Not run with ifx.
- **CI1** (C, fixed in 1baf8f80). `Terminate_on_error` called `MPI_ABORT` without flushing; buffered output (stdout to a pipe) could be lost, which made ctest `41-check-phase-fail` flaky. Now flushed first (test 63). Also on upstream master (runtime_error_mod.F90:125).

## Bug hunt 2026-11-25 (P2.8, run early): summary

Found by the hunter agents A (input handling, Claude-BugHunter method), B (numerics), C (MPI, restart, differential)
and D (GPU line gpu-port on Helma H100), on upstream master
`4c690b04` and `Code-modularity`; the high-severity ones (H1-H5) re-checked by the main session. "Both" = master
and Code-modularity. Reports: hunter scratch files `bughunt/A/REPORT.md`, `bughunt/B/REPORT.md` (summarised here).
Small runs: 4x4 Hubbard (Mz) from `Scripts_and_Parameters_files/Start` with the changes listed.
None is fixed yet; each fix becomes its own dev/canvas feature.

### H1. NaN guards are removed by -ffast-math (both, high) — re-checked
`configure.sh` builds with `-ffast-math` (GNU, also in Devel) and `-fp-model=fast=2` (Intel). Under these flags
`any(a /= a)` and `ieee_is_nan(a)` are folded to false (10-line test: a NaN read from input is not detected with
`-O3 -ffast-math`, it is without). So "Green function contains NaN" (`Control_PrecisionG`, control_mod.F90) can never
fire, and the silent NaN runs H2, H3, H4 end with return code 0. The phase guard of the det-phase feature tests the
bit pattern (`Control_Is_Finite`) and is not affected. **Fixed** (feature `nan-guards`): `Control_PrecisionG`
and `testscale` (udv_state_mod) use `Control_All_Finite`, a bit-pattern test that also catches Inf.

### H2. Large beta: scale overflow in CGR gives NaN results with return code 0 (both, default build, high) — re-checked
4x4 Hubbard U = 8, Beta = 30, Nwrap = 5 (also U = 4, Beta = 60; U = 20, Beta = 15): Precision Green, Phase and tau are
NaN, every observable file holds NaN, acceptance falls to 0, return code 0. Cause: the default stabilisation multiplies
the two scale vectors directly, `TPUP(:,J) = udvr%D(:)*TPUP(:,J)*udvl%D(J)` (cgr1_mod.F90, default branch), which
overflows once the product passes 1.8e308 (~1e154 per side); the pre-check tests only element (1,1) and `testscale`
warns at 0.1*huge but never checks for Inf. The LOG build is fine on the same input; with the det-phase feature the
run now stops (phase guard), but with a phase message instead of one about the scales.
**Fixed (`cm/feat/bugs-cpu-1`): the run stops earlier with a message about the scales that suggests the LOG build (`CGR_check_overflow`); test `h2-large-beta`. Measured on the reproducer: DR ~ 1e89, DL ~ 1e66, V entries up to ~1e60, so the scaled matrix passes 1e154 per component (|T| = Inf) long before the scale product itself reaches 1.8e308.**

### H3. No measurements: NaN in every observable, return code 0 (both, high) — re-checked
`NSweep = 0` (also the default when the key is missing, QMC_runtime_var_mod.F90), `LOBS_ST > LOBS_EN`, or
`Sequential = .F.` with no other update. Cause: division by `Obs%N = 0` in observables_mod.F90 (bin averages).

### H4. confin with field value 0: NaN everywhere, return code 0 (both, high) — re-checked
A `confin_0` whose fields are 0. Fields_test checks only `abs(f) - 1 > 1e-8` (one-sided, Fields_mod.F90), so |f| < 1
passes; should be `abs(abs(f) - 1) > eps`.

### H5. Global_tau_moves with a partial Nt_sequential range: G not wrapped (both, high) — re-checked
`Global_tau_moves = .T., Nt_sequential_start = 3, Nt_sequential_end = 16, ham_U = 1`: return code 0, Precision Green Max
1.12 (start = 1: 2e-14). `N_Global_tau = 0` with the default range: 1.92. At U = 4 the same inputs stop with a misleading
"Unstable matrix". Cause: WRAPGRUP/WRAPGRDO wrap only the operators start..end; the others are placed by
`Wrapgr_PlaceGR` only when `N_Global_tau > 0` or `N_Global_tau_MALA > 0`. Same with the delayed/submatrix schemes.
Also with `N_Global_tau > 0`, a range starting above 1 was entered with G at vertex 0.
**Fixed** in `cm/feat/b-batch-2`: WRAPGRUP places G at `Nt_sequential_start - 1` before the range and always at
`Size(Op_V,1)` at the end; WRAPGRDO always places G at the end of the range and back to 0 after it. Test
`52-global-tau-range` (start = 3 / empty range, N_Global_tau = 0, all three schemes): Precision Green Max 5.99 (rc 0)
and abort (rc 3) before, ~1e-13 after. The default range (1..N_op) does not call the new placements.

### H6. Tempering with an odd number of replicas hangs forever (both, high; hunter C)
`mpiexec -n 3` with `mpi_per_parameter_set = 1` (3 replicas): deadlock, no output. One replica: the run finishes, then
MPI_Finalize aborts ("Communicator being freed has 48 unmatched message(s)"). Cause: main.F90 only checks that the rank
count is a multiple of `mpi_per_parameter_set`; in Global_mod `Exchange_Step` the partner loop wraps around for an odd
group count (rank 1 waits for rank 0, which talks to rank 2), `List_masters` (Isize/2 entries) is written out of bounds,
and with one group every rank is paired with itself. Expected: a clear stop "Tempering needs an even number (>= 2) of
parameter sets" (PARALLEL_PARAMS does no exchange and is not affected).

### H7. Bilayer_honeycomb: potential and total energy wrong (upstream master and both lines; hunter D, code checked)
The interaction is set up correctly (`Ham_U_vec`: U on orbitals 1..Norb/2, U2 on the rest), but the measurement of
`Pot_scal` (and so `Ener_scal`) in Hamiltonian_Hubbard_smod uses `no_I == 1 -> U`, `no_I == 2 -> U2` and nothing else.
Bilayer_square (Norb = 2) is right; Bilayer_honeycomb (Norb = 4) weights (U, U2, 0, 0) instead of (U, U, U2, U2).
The GPU device observables (gpu-port, gpu_obs_mod) use yet another weighting (U, U2, U, U). Markov chain unaffected.
Fix: weight with `Ham_U_vec(no_I)` (host and device).

### Medium
- **M1. Dtau = 0** (both): `Ltrot = nint(beta/dtau) = nint(+Inf) = 2147483647` passes the check `Ltrot <= 0`; the run
  allocates ~550 GB for the fields of a 4x4 lattice. Probably what ran the Mac out of memory during the hunt.
- **M2. Projector with Thtrot = 0** (Theta < Dtau/2) and Ltau = 1 (both): `tau_p_mod` loops NT up to Ltrot-Thtrot and
  uses NT+1, reading `nsigma%f(:, Ltrot+1)`. Code-modularity: segfault; master: return code 0 with garbage in the last
  slice. Ham_set only warns that no projection is applied.
- **M3. Nwrap <= 0 or missing** (both): Nwrap = 0 (default when missing) gives no stabilisation (integer division by 0,
  silent on arm64, SIGFPE on x86); Nwrap < 0 segfaults.
- **M4. Nt_sequential_start < 1 or Nt_sequential_end > size(Op_V,1)** with Global_tau_moves (both): segfault (index
  of Op_V out of range in WRAPGRUP); the range is never checked.
- **M5. Langevin with Delta_t_Langevin_HMC = 0 or Max_Force = 0** (both): return code 0, all bins 0 with sign 0. Related:
  HMC `Leapfrog_steps = 0` (acceptance 0, NaN "Phase diff"), `Amplitude = 0` (frozen chain, acceptance 1),
  `N_HMC_sweeps = 0` and `Ltau = 2` silently do nothing. **Fixed** in `cm/feat/b-batch-2`:
  `check_Langevin_HMC_variables` stops at start-up on each of these (Ltau not 0/1, Amplitude = 0; Langevin:
  dt or Max_Force <= 0; HMC: dt <= 0, Leapfrog_steps < 1, N_HMC_sweeps < 1).
- **M6. Precision Green up to 10 passes without a warning** (both): `Control_PrecisionG` aborts only above 10; 0.1 was
  reached silently (continuous fields, U = 20, Nwrap = 10). **Fixed** in `cm/feat/b-batch-2`: `Control_Print`
  writes a warning to info and stderr when Precision Green Max > 1e-3 (results unchanged; abort stays at 10).
- **M7. Phase update `Phase*R/sqrt(R*conjg(R))`** (both, from code reading, not reproduced): overflows for |R| > 1.3e154
  and underflows for |R| < 1.5e-162 (upgrade_mod, Wrapgr_mod); the phase would become 0 or NaN. Use R/abs(R).

- **M8. Code-modularity is not bitwise identical to master** for 7 of 17 inputs (hunter C): Hubbard with Mz = .F.,
  Kondo, LRC, tV, Spin_Peierls. Configurations are byte-identical (same Markov chain); observables and "Precision Phase"
  differ at <= 1e-14 relative. The phase of the first CGR already differs at 1e-16; root cause not found (persists with
  -fno-fast-math). Also a real change in Phase 6: the global-tau threshold in Wrapgr_mod went from `Zero = 10D-8` (1e-7)
  to `Eps_small` (1e-10), so proposals with T0_Proposal_ratio in (1e-10, 1e-7] are now attempted.
  **Threshold fixed in `cm/fix/107-m8-master-equivalence` (6dccb12b):** 1e-7 again (`Wrapgr_tau_move_attempted`, test
  `76-global-tau-threshold` with the expected values of master; it failed before the fix). The shipped models return
  T0_Proposal_ratio = 1, so their results are bitwise unchanged (Hubbard Mz = .T./.F., LRC with global tau moves, Hubbard
  with global and global tau moves, against the parent commit, GNU noMPI on the Mac).
  **The 1e-14 differences: cause found (ticket #107), kept by decision.** Reproduced on the Mac (gfortran 16.2, Accelerate,
  noMPI, one thread): Hubbard Mz = .F. on 4 x 4 differs from master at 4e-16 of the largest element, configurations
  identical; Mz = .T. is bitwise identical. Two sources, both rounding, neither a bug:
  (1) the CGR determinant phase: the default `cgr_phase = tracked` takes det(U) from the Householder reflectors of the
  UDV decompositions (udv_state_mod, CG-ALF S1) instead of the LU of UR^dagger UL that master computes; equal up to
  rounding. (2) Code generation: gfortran contracts a*b+c to fused multiply-add (-ffp-contract=fast, not switched off by
  -fno-fast-math), and the restructured code (moved and rewrapped routines, e.g. Mat_subroutines_mod now in Prog/,
  la_* wrappers) is contracted at other places than master. In a complex product with zero imaginary parts the fused and
  the unfused form give the same bits, and a real phase (+-1) has no rounding to lose, so only the models with a complex
  HS coupling are affected (Hubbard Mz = .F., Kondo, LRC, tV, Spin_Peierls); Hubbard Mz = .T. is bitwise identical.
  Evidence: with both builds at -ffp-contract=off and the branch run with `cgr_phase = "lu"` (needs `allow_experimental`), Hubbard Mz = .F., Kondo, tV and LRC (with global tau moves) are
  bitwise identical to master (every output file and the precision lines of info); either change alone is not (checked for Hubbard Mz = .F.).
  Spin_Peierls then still differs at 2e-16 in Pot_scal and Phi_tau (the observables now go through the Predefined_Obs
  helpers, another summation order) and by the intended factor 2 in Part_scal (T101-1). Decision: bitwise identity
  with master is not a contract of this branch line; it would cost the tracked phase (underflow-safe, no LU per CGR)
  and an FMA-free build. No ctest: it needs a master build. Reproduce with the two builds and `cgr_phase = "lu"` as above.

### Low
- **L1.** master only (fixed on Code-modularity): format bug `'("A","I0",...)'` makes error messages crash (unknown
  ham_name in Hamiltonian_main_mod, bad confin values in Fields_mod).
- **L2.** A confin from another L or Beta is accepted silently (the first N values are reused); L1 <= 0 gives the
  one-dimensional message.
- **L3** (COMPARE and the tempering count fixed in `cm/feat/small-bugs-1`, 7d0eb7d7). Default-integer products overflow at sizes not run today: COMPARE (`N*M`, mymats_mod) for Ndim >= 46341;
  tempering MPI count `size(GR)` for Ndim >= 32769 with N_FL = 2; `N_op*Ltrot` above 2.1e9.
  Same in the GPU guard halves of control_mod: `XSUM/DBLE(Ndim*Ndim)` for Ndim >= 46341; fixed in
  `Control_PrecisionG_vals` by ticket #24 (cm/dev/readability-24, now the guard of every stabilisation scheme), still open in
  `Control_Precision_tau_vals` (GPU builds).

- **L4.** Restart is not byte-identical for Langevin with Ltau = 1 (confout <= 4e-16) and HMC (1e-14): the force reused
  from Tau_m is recomputed after a restart (qmc_driver_mod). Langevin with Ltau = 0 and all discrete cases are exact.
  **Fixed in `cm/feat/cbugs-1` (1738aa16).** Cause as stated: the forces (and, for HMC, the determinants) cached by the
  Ltau = 1 measurement (Tau_m / Tau_p wrap them) differ in the last bits from a fresh computation. HMC with Ltau = 1 was the
  same cause, no other state (RNG, step size) was involved. The cache (`Forces`, `Det_vec_old`, `Phase_Det_old`, valid flag,
  of `Langevin_HMC` and `Metropolis_Langevin`) is now stored with the configuration: plain text as block `#restart_cache`
  (marker line, count, values) after the configuration, HDF5 as dataset `restart_cache`; `Langevin_HMC_cache_pack/_restore`,
  called in main.F90 and qmc_setup_mod.F90. Single walker only (several walkers per process recompute as before).
  The cache is stored only when it is valid at the end of the bin: not with Sequential, Global_moves or Global_tau_moves (the
  configuration changes after the measurement), flag = 1 + Ltau, and restored only into a run with the same Ltau and the same
  array sizes (else ignored; a restart with changed Hamiltonian parameters of the same size is not detected: the first update
  of such a run uses the old forces, as it did before for any cached state). Numbers are written with 18 significant digits
  (`ES25.17E3`), the HDF5 dataset is overwritten in place. Old confin files without the block are read as before.
  **Compatibility:** a confout of a Langevin/HMC run now has the extra block, which a binary from before this fix rejects
  ("more values than fields"); runs without Langevin/HMC (also MALA-only) write the same confout as before. Test `mala-restart-exact` (Langevin and HMC, Ltau 0/1, with and
  without projector: split into 6 restarts vs unsplit, byte-identical confout_0); HDF5 checked by hand on melmac (h5dump of
  confout_0.h5, same four cases). Before the fix: difference 2e-16 in confout for Langevin and HMC with Ltau = 1.
  Everything else (observables, discrete runs) is bitwise unchanged (compared with 84330908). The GPU line restores its
  state in `gpu_lang_reset`; it needs a matching change there (not done here).
- **U1.** (B, found by the cbugs-1 review; on master too.) In the projector code U is `ndim x N_part`, V is not allocated and D, L have `N_part`
  elements, but `MPI_Sendrecv_UDV_state` (udv_state_mod, called for every UDV state in the tempering exchange, Global_mod) sent `ndim*ndim`
  elements of U and V and `ndim` of D (L with STABLOG): `MPI_Sendrecv_replace` then reads and writes past the arrays for `N_part < ndim`
  (heap corruption or wrong exchanged states, no error). Not run with projector + tempering. Fixed in `cm/feat/cbugs-1` (42aec16e, d26814d9):
  counts follow the array shapes, V is skipped when not allocated (same messages as before for the non-projector case). Draft upstream
  text in `docs/ai/phase2/upstream_issues/cbugs-1.md`.
- **L5** (fixed in `cm/feat/small-bugs-1`, 7e7a1718). Tempering messages: np = 3 with mpi_per_parameter_set = 2 says the reverse of the problem; a missing Temp_n
  directory gives a raw "Cannot open file" error; extra Temp_ directories are ignored silently.
- **L6.** GPU line (gpu-port): a confin with field value 0 gives finite, wrong numbers on the GPU (the device factor of
  field 0 is 1, gpu_state_mod) where the CPU gives NaN (H4); neither build validates confin values.

### Performance (found during CG-ALF, not a correctness bug)
- **P1.** `Op_V_is_symmetric` (start-up check for Symm = .T.) multiplies dense Ndim x Ndim matrices for every operator,
  O(n_op Ndim^3): ~100 s at L = 24 on a CPU, much longer at L >= 40. A fast version exists on the GPU line (`gpu-port`)
  and as fork branch `ai/feat/op-v-symm-fast` (82157fe2).
  **Fixed in a9fdbd64** (`cm/feat/opv-symm-fast`, CG-ALF T3): all-diagonal operator sets return at once, otherwise each
  factor is multiplied in on its own columns, O(n_op Ndim N^2). Check alone, old -> new (melmac, GNU, 1 thread, loaded
  node): Hubbard L = 24/32: 142 s / 1341 s -> < 0.1 ms; tV L = 24/32/48: 247 s / 2330 s / ~17 h (extrapolated) ->
  0.02 / 0.08 / 0.44 s. Same result as the old check on 100 testsuite scenarios and in unit test 53.

### Checked and fine
Parameter edges with clear errors (Dtau < 0, Beta <= 0, N_SUN = 0, N_FL = 3, unknown lattice, odd L with checkerboard),
missing/garbled namelists, seeds and confin files (gfortran runtime errors naming the file), all models at small L,
AddressSanitizer/UBSan on Code-modularity for all models (no report), FPE traps in ALF code (with reference LAPACK).

## GPU: NaN determinant phase for N >~ 3000 (L >~ 54)

- **Applies to:** every GPU line derived from `gpu-port` (CUDA, Intel/oneMKL, AMD), including
  `gpu-port-unified`, `gpu-delayed-submatrix-defect-production-*` and the `feat/*` branches cut from
  them. Not to `Code-modularity` itself (no GPU code yet); it matters as soon as GPU code is merged
  (ROADMAP P2.4).
- **Symptom:** return code 0 and no warning, but almost all proposals are rejected (acceptance
  0.27 at L = 56, 0.01 at L = 64, physical value about 0.33) and the observables in `data.h5` are
  NaN. Precision Green stays near 1e-15.
- **Cause:** `k_det_phase` (`Prog/gpu_stab_mod.F90` and its HIP twin) formed the phase of the LU
  factor from the raw product of the N diagonal elements; the running product underflows double
  precision for N >~ 2950, so the phase is 0/0 = NaN and the Metropolis weight is NaN.
- **Status:** fixed on branch `fix/det-phase-underflow`, commits `0b3ffba4` (fix) and `c4baba2f` (docs) (2026-11-25): every
  factor normalised, plus `Control_Check_Phase` after every device CGR and a NaN test in
  `Control_PrecisionP`. Verified on one H100 (L = 48 to 96); HIP, Intel and Ltau = 1 not rerun.
  Details: `docs/gpu/KNOWN_ISSUE_DET_PHASE_UNDERFLOW.md` on that branch; check script
  `docs/gpu/scripts/helma/check_large_N_phase.sh`.
- **Status on the CM line:** fixed with feature `gpu-stab` (step 1d): the GPU=host stabilisation takes the phase from the LU
  at every CGR; `k_det_phase` returns the normalised and the raw product and the host selects by the rule of `LU_PHASE_SAFE`
  (bitwise the same rule, tested in `52-gpu-stab phase` at n = 3200 with the raw product underflowing); `Control_Check_Phase`
  after every device CGR. The Helma check at L = 56 .. 96 belongs to the device backends (step 2).
- **To do:** merge the fix into every GPU branch before it is ported (P2.4); a GPU branch that has
  not merged it must not be used for N >~ 2950.

## G4. Intel production tags: raw-product LU phase at every CGR (2026-11-26, found in P2.4 step 2 `gpu-intel` step 0)

- **Applies to:** the archive tags `stp/production-mpi-intel-large-prompt` (4a25ac48), `stp/production-mpi-intel-unstable-guard`
  (200f32c0) and `stp/production-mpi-intel-large-prompt-team-combined` (288b2a43) of the fork (Intel Max 1550 production).
- **Symptom (expected, not run):** the same as "GPU: NaN determinant phase for N >~ 3000" above: for N >~ 2950 the phase becomes NaN,
  almost all proposals are rejected, return code 0.
- **Cause:** these tags have neither the det(U) tracking (oneMKL default on gpu-port since 72a3900f) nor the fix 0b3ffba4: `k_det_phase`
  takes the raw product of the LU diagonal in every CGR (`gpu_stab_mod.F90` :811, :1210 on the tags).
- **Why class C:** production on these tags ran at L <= 44 (N <= 1936), below the threshold (not checked beyond the L = 44 reproducer).
  The CM line is not affected (step 1d `LU_PHASE_SAFE` rule, step 1f tracked det(U); the Intel backend of step 2 uses both).
- **Status:** open on the tags only; do not use them for L >~ 54. No fix planned (archive tags).

## G6. GPU line: `ALF_GPU_FAULT=upd` does not reach the delayed/submatrix update (2026-11-27)

- **Applies to:** the fault injection of `gpu_update_mod` (common GPU code, all backends).
- **Symptom:** with `Sequential_scheme = "delayed"` or `"submatrix"` the negative control `ALF_GPU_DEBUG=1 ALF_GPU_FAULT=upd` is armed
  (info: "GPU fault armed") but changes nothing: the GPU run equals the CPU path to 2e-12 (Max 1550, Hubbard Mz 8x8, gate job 566631).
  With the standard scheme the same fault stops the run (rc 3) as intended.
- **Cause:** the fault scales `Zg` only in the rank-1 branch of the accepted update (`gpu_update_mod.F90` :332); the low-rank branch
  (`gpu_lr_accept`) gets the unscaled `xv`.
- **Why class C:** results are not affected; only a negative control has a gap. A test that relies on `upd` with a low-rank scheme
  would pass vacuously. Workaround: `ALF_GPU_FAULT=obs` or the standard scheme as the control.
- **Status:** fixed in `cm/feat/small-bugs-3` (7e375315): the fault now also scales `xv` before `gpu_lr_accept` and `Xm` of the rank-r accepts (delayed/submatrix and the standard rank-r branch). e2e cases `fault-upd-delayed`, `fault-upd-submatrix`, `fault-upd-kondo-delayed`.

## G2. GPU line: Precision Green of the device path (2026-11-26; fixed by feature `gpu-hopd-optin`)

- **Applies to:** GPU=host (device wraps and updates of step 1c; with and without the device stabilisation of step 1d).
- **Symptom:** Hubbard 4x4 (SU(2), Ltrot = 50, 6 sweeps), same chain (confout byte-identical to the CPU run): mean of the
  `Precision Green` line of the info file, GPU path / CPU path: Nwrap = 10: 2.0e-14 / 1.3e-14, Nwrap = 25: 7.6e-11 / 1.7e-11
  (step 1c canvas with host stabilisation: 9.5e-11 / 1.7e-11), Nwrap = 50: 8.9e-5 / 2.2e-5 (1c canvas 9.5e-5 / 2.2e-5). The
  observables agree to 1e-11 .. 1e-5, i.e. within that noise. Not caused by the device stabilisation (the 1c canvas shows it).
- **Cause (found 2026-11-26, branch `rd/g2-precision`):** the dense hopping product `Hd` of `gpu_wrap_mod` (`hopd_build`,
  `gpu_hopd_on`, on for every Ndim <= 800). For full-size matrices (G in the wraps, U in the stabilisation) the device
  multiplies by a precomputed, once-rounded product of all checkerboard factors (one ZGEMM) instead of applying the 2x2
  factors one by one as `Hop_mod` does. It matters only with `Checkerboard = .T.`: with dense hopping there is one element and the device
  path is bitwise the CPU one. Probable mechanism (not proven): the rounding error of `Hd` is the same at every slice, so
  it adds up over the Nwrap slices instead of averaging out.
- **Numbers** (4x4 Hubbard, U = 4, Beta = 5, Ltrot = 50, Symm, 20 sweeps, 12 seeds, same chain in every pair; geometric
  mean of the ratio GPU/CPU of the `Precision Green` mean; "Hd off" = debug switch that makes `gpu_hopd_on` false):

  | case | GPU / CPU | Hd off / CPU | GPU worse in |
  |---|---|---|---|
  | SU(2), checkerboard, Nwrap = 10 | 1.41 | 1.00 | 12/12 |
  | SU(2), checkerboard, Nwrap = 25 | 2.41 | 1.01 | 12/12 |
  | SU(2), checkerboard, Nwrap = 50 | 2.52 | 1.01 | 11/12 |
  | Mz, checkerboard, Nwrap = 10 | 1.15 | 1.00 | 11/12 |
  | SU(2), dense hopping, Nwrap = 25 | 1.01 | 1.01 | 4/12 |
  | Mz, dense hopping, Nwrap = 10 | 1.02 | 1.02 | 7/12 |

  (Mz with Nwrap >= 25 at these parameters stops with "Unstable matrix" on the CPU too.)
- **Ruled out, with numbers:** (1) B B^-1 not inverse: max|B B^-1 - 1| = 2.4e-15 on the device and 2.0e-15 on the CPU (right
  multiplication; 2.4e-15 for both on the left); with Hd off the device and CPU hopping are bitwise equal. (2) Real vs complex: the device has a real
  path for real elements (`el_left_d`/`el_right_d`, ek = 1); the dense run is bitwise the CPU one (B on a random matrix:
  difference 0). (3) Rank-1 loop vs ZGERU: replacing `k_upd_geru` by `la_zgeru` gives 4.085e-11 instead of 4.087e-11 (seed 0,
  6 sweeps, Nwrap = 25). Replacing the device V wraps by `Op_Wrapup/Op_Wrapdo` gives the same result to the last digit.
  Device stabilisation alone (ALF_GPU_NOUPDATE=1, which also moves the stabilisation to the host) = CPU to the last digit.
- **Depends on the BLAS:** the numbers above are from the Mac (gfortran 16, Apple Accelerate). On Linux (melmac,
  gfortran 14, reference BLAS/LAPACK) the same runs give GPU/CPU 0.88 with `Hd` and 0.99 without (SU(2), checkerboard,
  Nwrap = 25, 12 seeds, same chain; manager check 2026-11-26), i.e. `Hd` is not worse there. So the loss probably comes from how
  the library ZGEMM rounds the one dense product (not proven: a Mac build against the reference BLAS failed for other reasons); the per-factor path gives the CPU numbers on both platforms. Check again with
  cuBLAS/oneMKL/hipBLAS in step 2.
- **Fix (feature `gpu-hopd-optin`):** `Hd` is opt-in (`ALF_GPU_HOPD=1`, a debug/benchmark switch like `ALF_GPU_TL/TR/VB`; refused in
  production runs); the default is the per-factor checkerboard path, which gives the CPU numbers. Still to do: measure the
  cost on a real GPU in step 2 (one ZGEMM against one kernel launch per checkerboard group) before deciding whether an opt-in `Hd` is still worth having.
  Debug patch and scripts: side-session notes of the G2 session (`g2-diag.patch`, `run.sh`, `sweep.sh`).

## G5. GPU=nvidia: complex scalar loses its imaginary part in a serial target region (nvfortran 25.7)

- **Applies to:** `Code-modularity-GPU` built with `GPU=nvidia` (nvfortran 25.7, `-mp=gpu -gpu=cc90,cuda12.9`, Helma H100),
  P2.4 step 2 (`gpu-nvidia`). GPU=none and GPU=host are not affected (no offload).
- **Symptom:** `gpu-state-e2e` on the H100, SU(2) cases (`su2-standard`, `su2-delayed-N4`, `su2-nwrap25`): the run in LU phase
  mode (`ALF_GPU_DEBUG=1 ALF_GPU_CGR_LU=1`) has `Precision Phase, Max` 1.4e-6 (tracked mode: 1.5e-13) and observables 1e-7 .. 1.6e-6
  away from the tracked run and from the CPU path (`ALF_GPU_DISABLE=1`), with the same configurations. The check mode
  (`ALF_GPU_CGR_LU=2`) reports LU and tracked phase equal to 1.4e-15, so the LU phase itself is right.
- **Cause (compiler):** in a serial `!$omp target` region (no `teams`/`parallel do`), an implicitly firstprivate `complex(8)` scalar
  arrives on the device with imaginary part 0. Measured with a 40-line program at -O2, -O3, -O3 -fast, -Mfprelaxed (same result):
  `z = (0.6, 0.8)` read inside `!$omp target` gives `(0.6, 0)` (implicit firstprivate of a dummy, of a local copy, and explicit
  `firstprivate`); `map(to: z)`, a `target teams distribute parallel do` loop and passing `real(z)`, `aimag(z)` as two reals give
  `(0.6, 0.8)`. At -O0 the dummy case stops with CUDA_ERROR_ILLEGAL_ADDRESS. In ALF, `k_cgr_phase` (`Prog/gpu_stab_mod.F90`)
  reads the host phase `ph0` in such a region; it is used only when the phase does not come from the tracked det(U) on the device
  (`dev /= 1`: LU mode, i.e. `ALF_GPU_CGR_LU=1`, or the default after a `git revert` of the S1 commit). The SU(2) phases are nearly
  real, hence the small error; a model with a genuinely complex phase would get a wrong phase. A scan of all serial target regions
  of `gpu_*_mod` and `linalg_cuda_mod` found no other complex scalar read from the host (the others are assigned inside the region).
- **Default path:** not affected (tracked mode reads `cs(7)` on the device; e2e active vs CPU path within 1e-14 for SU(2)).
- **Class:** B (manager, 2026-11-26): only the LU check mode and the S1-revert path are hit, and no production run uses the CM CUDA
  code. gpu-port and its production branches/tags (`gpu-delayed-submatrix-defect-production-*`, `stp/production-mpi-intel-*`,
  `gpu-port-unified`) start `k_cgr_phase` from `cs(3)` on the device and have no such read (scan of all serial target regions).
- **Fix:** first commit of feature `gpu-nvidia`: `!$omp target map(to: ph0)` in `k_cgr_phase` (no-op on GPU=host). Regression test:
  the LU-mode lanes of `gpu-state-e2e` run on the H100 (verified: SU(2) tracked vs LU 8.6e-15 after the fix, job 1465022;
  `docs/ai/phase2/nvidia/RESULTS.md`). When editing device code: pass complex host scalars into a serial target
  region with `map(to:)` or as two reals.

## R1. GPU=amd: rocSOLVER blocked zgeqrf gives NaN on tau = 0 blocks (2026-11-26; fixed by feature `gpu-amd`)

- **Applies to:** GPU=amd, `la_zgeqrf` / `la_zqrpp` on device data whenever hipSOLVER is used: m > 2304 (the own HIP QR
  of `alf_hip_qr.hip.cpp` stops there, so every QR at L >= 49 on the square lattice) or `ALF_HIP_QR=0`. Also gpu-port
  (same hipSOLVER call, no guard). ROCm core-7.14, rocSOLVER behind hipSOLVER, MI210.
- **Symptom:** `hipsolverZgeqrf` returns info = 0, but from column 65 on the factors are NaN (identity n = 200: 9180 NaN below,
  17884 above and 136 on the diagonal; n = 500 likewise; n <= 128 and random matrices are correct; `zunmqr` with tau = 0
  reflectors is correct). Not silent on the GPU path: the NaN reaches the scales (`k_testscale` stops the run) or the tracked
  det(U) of the upload (untracked slot, stop in CGR). Where it can occur: QR of identity-like U (the start-up upload of the
  UDV stacks, `gpu_stab_put_udv` / `k_det_qr`; reset slots) at large N.
- **Cause (probable, not traced into rocSOLVER):** the blocked path (switch at n = 128, block 64): the trailing update with
  the T factor of a block whose reflectors all have tau = 0. The unblocked `rocsolver_zgeqr2` is correct.
- **Fix:** `linalg_hip_mod` keeps a device copy of A before every hipSOLVER `zgeqrf`, tests the result for NaN/Inf with the
  column-norm kernel (n values D->H) and, on a hit, restores A and recomputes with `rocsolver_zgeqr2` (one line in stdout at
  the first occurrence). Cost on the hipSOLVER path: one N^2 device copy and one norm kernel per QR.
- **Test:** `testsuite/GPU.tests/55-linalg-hip.F90`: identity n = 200 and n = 2400 against the host `zgeqrf` (exact),
  run with the own QR and with `ALF_HIP_QR=0`.

## R2. GPU=amd: OpenMP target kernels wrong in full runs (2026-11-26; open, class A for GPU=amd)

- **Applies to:** GPU=amd builds of the GPU line (gfortran 14.2 with amdgcn offload, ROCm core-7.14, MI210). Not CUDA, not
  GPU=host (same OpenMP code passes there).
- **Symptoms (all in runs that end or abort; one silent):** (1) with the HIP replacements switched off (`ALF_HIP_KERNELS=0`),
  6x6 Start input, NSweep 5 x 2 bins: "Green function contains NaN or Inf"; bisected to the OpenMP permutation kernels of
  `gpu_stab_mod` (`k_perm_rows/cols`, `k_iperm_rows/cols`); every other kernel group passes on OpenMP. (2) with
  `ALF_GPU_CGR_LU=1` or `2` (debug: the CGR phase from a device `la_zgetrf`), even with all HIP kernels: wrong time-displaced
  observables with the run ending normally (Precision tau 2e-3 instead of 3e-15, SU(2) 4x4; silent), or unstable/NaN G, or the
  libgomp fatal "Trying to map into device [stack, 16 B) ... already mapped" at the complex `reduction(+:Zkin)` of
  `gpu_obs_mod`, or "GCN fatal error: Asynchronous queue error". The symptom changes with the build (-O3, -O0 -fcheck=all, -g),
  with extra prints, and disappears when an extra target region or a D->H update is inserted before the kernel.
- **Ruled out:** the deferred HIP synchronisation (fails with `ALF_HIP_ASYNC=0`), gpu-port's patched libgomp plugin (fails with
  the stock plugin), SDMA copies (`HSA_ENABLE_SDMA=0`), hipSOLVER out-of-bounds writes (guard-zone test), a stale device copy
  of the pivots (checked after every `la_zqrpp`), the kernels themselves (OpenMP and HIP versions agree on the same data,
  `56-hipk-stab`; device `la_zgetrf` agrees with host LAPACK, `55-linalg-hip`), simple reduction-variable leaks.
- **Mitigation (feature `gpu-amd`):** the HIP replacements are mandatory on GPU=amd (`generic_kernels = .true.`, formerly `ALF_HIP_KERNELS=0`, only with
  `ALF_GPU_DEBUG=1`, warned in the info file); the CGR-phase LU of the debug modes runs on host LAPACK on GPU=amd; default-path
  verification GPU=amd vs `ALF_GPU_DISABLE=1` over sizes, schemes and builds (see the feature's report). GPU=amd is
  "experimental: R2 open" until the cause is known.
- **P2.6 models (feature `gpu-amd-p26`, 2026-11-27):** a further symptom (3): the libgomp fatal "Trying to map into device
  [a..a) ... already mapped" in the delayed update of Kondo and Spin_Peierls: `k_dly_gpp` / `k_dly_wrap` of `gpu_lowrank_mod`
  declare `X(ld,jcnt)`, `Y(ld,jcnt)` and map them implicitly; with `jcnt = 0` (first update of a block) the zero-length map
  collides with the mapping already present. Mitigation: HIP versions of both kernels with assumed-size dummies (no map).
- **Next:** reproducer below the full code; GCC 15 offload; upstream report.

## R3. GPU=amd: HIP slice kernel read the old V_meta layout (2026-11-27; fixed by feature `gpu-amd-r3`)

- **Applies to:** GPU=amd builds of `Code-modularity-GPU` from d1e0dce6 (merge of `p26-models`) until the fix; every model and
  scheme (the Op_V slice `k_vslice_R` runs in every wrap). CUDA, oneMKL, GPU=host: not affected (they index `V_meta` by name).
- **Cause:** `alfhk_vslice_r` computed the address of `V_meta(:,n,nf)` with a hard-coded leading extent 4; `p26-models`
  added entries 5..8 (N_non_zero, diag flag, uoff, moff). The kernel read entries of other operators.
  Root cause in the process: P2.6.1 changed the shared device data layout of the `gpu_state_mod` mirror without the vendor
  blocks being checked (CI cannot build GPU=amd). From now on the manager tells the vendor sessions (gpu-amd, gpu-intel)
  before merging any change to the mirror layout.
- **Symptom:** Hubbard 4x4 Mz (standard, delayed, submatrix) stops with "CGR: la_zqrpp (-101: NaN or Inf in the matrix)".
  Wrong but finite factors are possible on other inputs, so silent wrong results cannot be ruled out for runs made in that window.
- **Fix:** the leading extent `size(V_meta,1)` is passed to the kernel (feature `gpu-amd-r3`, one commit). Check on the
  MI210, GPU vs `ALF_GPU_DISABLE=1`, same seeds: Hubbard 4x4 Mz standard / delayed / submatrix (`cases_p26.py` hub-*, 2.7e-10,
  before the fix all three stopped) and three cases of the reduced gate of `gpu-amd-hop` (L = 12 Mz Ltau 1 delayed 6.6e-10,
  L = 12 SU(2) submatrix 6.4e-12, L = 16 Mz submatrix 1.6e-10; all PASS); the P2.6 gate of `gpu-amd-p26`.

## G10. GPU line: Precision Green of the rank-r device update (2026-11-27; fixed by feature `p26-g10`)

- **Applies to:** device path of `Code-modularity-GPU` from `p26-models` (d1e0dce6) on, standard update of vertices with rank
  r = N_non_zero > 1 or N > 1 (Kondo, tV, Spin_Peierls); all backends that compile the common kernels. Visible at Spin_Peierls 12x12
  (type-4 J vertices, Beta 2, U 1.5); 6x6 and the Kondo/tV cases are within the e2e rule.
- **Symptom (GPU=host, melmac, gfortran -O3 -ffast-math, same seeds, `confout` identical):** Precision Green mean / max of the GPU
  path 2.6e-10 / 2.0e-7, CPU path 9.0e-12 / 3.3e-9; Part_scal differs by 1.8e-7, Dimer_eq 4.3e-8. MI210 (gpu-amd) the same.
- **Bisection:** the tree of the H100 evidence (cce147cf) gives the same numbers bit for bit on GPU=host, so the H100 pass is the
  platform (nvfortran, no -ffast-math), not the tree. CPU build with -DQR_PREPIVOT: 8.5e-12 (the pre-pivoted QR is not it).
  GPU=host with STABLOG (host ZGEQP3 in CGR): 2.6e-10 (the device stabilisation is not it). `ALF_GPU_NOUPDATE=1`: CPU numbers.
  Debug patch on GPU=host (G_d is host memory): `Op_Wrapup/Op_Wrapdo` in place of the device N > 1 wraps: bit for bit unchanged
  (the wraps and the type-4 factors are exact copies); Upgrade2's accept arithmetic in place of `k_rk_prep/k_rk_upd`: 1.0e-11.
  W from LU (K = Delta Mat^-1, as the CPU delayed path) with the device kernels: 3.7e-10, i.e. the form, not W, loses the digits.
- **Cause:** the device accept applied G <- G - G(:,P) (W R) with W = X Tri^T (r x r, host) and R = E_P^T - G(P,:); Upgrade2
  applies G <- G - (G(:,P) X) (R^T Tri)^T. The two are equal in exact arithmetic; for the J vertices the Woodbury grouping loses
  ~30x. The CPU delayed/submatrix updates use the same Woodbury form and show the same loss (G11).
- **Fix (feature `p26-g10`, `gpu_update_mod`):** the host sends X and Tri (`rk_xtri`, Upgrade2's recursion, unchanged), `k_rk_prep`
  forms C = G(:,P) X and T = Tri^T R, `k_rk_upd` unchanged. Spin_Peierls 12x12 standard: 9.9e-12 vs 9.0e-12 (1.10), observables
  1.8e-9; submatrix 16 (flushes before these vertices, so it uses the standard accept): 1.1e-11; delayed 16, 32 unchanged bit for bit
  (device delayed general path keeps W, like the CPU delayed path: G11). Regression: `gpu_e2e.py` case `sp12-precision` (ratio <= 2;
  before the fix 29.7). GPU=amd: the HIP `alfhk_rk_accept` (`gpu-amd-p26`, f45fdcc0) took W and so kept G10; feature `gpu-amd-g10`: it takes X and Tri
  (`k_rk_prep_h` forms C = G(:,P) X, T = Tri^T R like `k_rk_prep`). MI210 (build ~/p2_amd/g10, `cases_h100.py`, same seeds): big-sp-std Precision Green GPU/CPU 25.96 -> 0.99, big-sp-sub16 26.10 -> 1.03,
  observables vs CPU 1.2e-7 -> 2.5e-9 (still above the 100 x PG-mean rule of 8.2e-10: G7 class, the host line has 1.8e-9); sp-std 1.23 -> 0.73,
  Hubbard bitwise unchanged (ratio 1.06). Remaining MISMATCH rows (big-kondo Dimer_tau 1.5e-11, big-tV-dly16 2e-11, big-sp dly 5e-9) are G9/G7 round-off.

## PO1. SpinMz observables: file-name check uses `.and.` (2026-12-05; open, class C)

Seen in ticket #13 (shared prologue of the lattice routines, `Prog/model/predefined_obs/`). `Predefined_Obs_eq_SpinMz_measure` and `Predefined_Obs_tau_SpinMz_measure` call `Terminate_on_error` only if `ObsZ%File_Latt /= "SpinZ" .and. ObsXY%File_Latt /= "SpinXY" .and. ObsXYZ%File_Latt /= "SpinT"`. A model that passes one wrong name is not stopped; the guard is weaker than intended, results are not affected. Kept as it is in #13 (bitwise-identical refactor); fix: `.or.` once a model with other names is ruled out (grep the models for `Predefined_Obs_*_SpinMz_measure` first).
