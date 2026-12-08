# Testsuite audit

What each test directory compares against, on which backend it runs, how strong the check is, and which pipeline runs
it. Written 2026-12-08 at `warp-1.0-alpha1` (5c3c4367) from the CMake files, the test sources, the CI workflows and the
release gate (spec luisthremer/ALF#82, issue #103). Update the row when a change adds, removes or weakens a test.
`testsuite/Build.tests/check_audit_table.py` (ctest `audit-table`) fails when a directory under `testsuite/` has no row
in the first table, or a row names a directory that is gone.

## Words used

Strength (of the check, not of the code):

- **REF**: independent reference. The expected value does not come from the code under test: closed form, exact
  enumeration, exact diagonalisation, a dense recomputation, or a library routine (LAPACK) that the code only wraps.
- **SELF**: self-consistency only. Two paths of this code agree (device against host variant, delayed against
  standard update, one walker group against single runs, this commit against its parent, the code against an older copy
  of itself or against golden numbers it wrote earlier). A bug shared by both paths passes.
- **RULE**: a behaviour contract with no number to get right: a start-up refusal with its message, an exit code, a
  source-structure rule, a smoke run that must not crash.
- **NONE**: cannot fail on a wrong result today (red flag; the row names the issue).

Pipelines:

- **CI**: `.github/workflows/tests.yml` on push. Jobs: `test_linux` (GNU, PGI 24.9, Intel 2024.2, IntelLLVM x noMPI,
  MPI, TEMPERING, PARALLEL_PARAMS, always HDF5 + Devel; full ctest, but the `alf_test` action skips ctest for
  `mpiifort -fc=ifx`), `test_macos` (GNU, same modes; only on pushes to the integration branches and `Code-modularity-GPU-luis`, and by hand),
  `mala_regressions` (GNU noMPI, no HDF5, `ALF_MALA_TESTS=ON`), `gpu_host` (GNU noMPI `GPU=host`, {default, LOG, STAB3}
  x {optimized, debug}), `debug_build` (`GPU=host DEBUG`), `replay_build` (`GPU=host REPLAY`, only `accel-startup` and
  `gpu-replay`), `gpu_host_tempering`, `exact_numerics` (`ctest -R exact`, 6 builds), `strict_s1`, the lint job
  `report_use_only`, and build-only jobs `gpu_intel_compile` and `gpu_nvidia_build` (the latter builds the testsuite but
  runs nothing). Until the release candidate merge commits carry `[skip ci]` ([CI-4](../KNOWN_ISSUES.md)); CI still runs on
  pushes of other branches. CI has no GPU ([CI-1](../KNOWN_ISSUES.md)).
- **Gate**: the release gate `Release.tests/release_gate.py`, run by hand on the machines: full ctest with
  `ALF_EXACT_TESTS=ON` on `gnu-cpu`, `intel-cpu`, `max1550` (GPU=intel) and `a30` (GPU=nvidia, noMPI); `test_vs_ed` in
  device scope; GPU-against-CPU statistics. Production builds only (no `DEBUG`). Last round (6): RED.
- **Manual**: a `workflow_dispatch` workflow nobody triggers by itself (`test-vs-ed.yaml`, `test-branch.yaml`,
  `tests-broad.yml`).
- **not run**: in no pipeline above. Only by hand, if at all.

Backends: CPU (`GPU=none`), GPU=host (the device code on the CPU through the OpenMP host fallback), the devices A30
(CUDA) and Max 1550 (oneMKL/SYCL), GPU=amd (compiled only, tested nowhere).

## One row per directory

| Directory | Compares against | Backend | Strength | Pipeline | KNOWN_ISSUES |
|---|---|---|---|---|---|
| `matmod.tests/` | closed-form determinants and inverses, A = UDV reconstruction (Hilbert matrix), `13-linalg`: every `la_*` wrapper bitwise against the direct BLAS/LAPACK call, `14-det-phase`: exact phase of a constructed matrix | CPU (and the host build of every GPU build) | REF | CI (every ctest job), Gate | |
| `Prog.tests/` | mixed, see the detail table: operator kernels against older implementations kept in the test, start-up refusals, unit tests of modules, golden numbers; the weights of the seven models against the documented Hamiltonian (`72-ham-weights`, REF) | CPU, GPU=host | SELF / RULE / REF | CI, Gate; files 1-8 and 12 not run | [CT1](../KNOWN_ISSUES.md), [BT2](../KNOWN_ISSUES.md), [CI1](../KNOWN_ISSUES.md), [T30-2](../KNOWN_ISSUES.md), [T44-3](../KNOWN_ISSUES.md), [T101-1](../KNOWN_ISSUES.md), [M8](../KNOWN_ISSUES.md), [TA1](../KNOWN_ISSUES.md) |
| `Prog.tests/16-UDV/` | old stand-alone Makefile test of `UDV_WRAP` (no CMake, no ctest) | none | NONE | not run | [TA2](../KNOWN_ISSUES.md) |
| `Prog.tests/18-UDV/` | byte-identical copy of `16-UDV/` | none | NONE | not run | [TA2](../KNOWN_ISSUES.md) |
| `mat_mod/` | holds only `11-ct/` | none | NONE | not run | [TA2](../KNOWN_ISSUES.md) |
| `mat_mod/11-ct/` | old stand-alone `main.F90` (no CMake, no ctest) | none | NONE | not run | [TA2](../KNOWN_ISSUES.md) |
| `Analysis.tests/` | `1-maxent-kernel-overflow`: exact against asymptotic MaxEnt kernel at the branch threshold, finite at extreme arguments | CPU | REF | CI, Gate | |
| `Exact.tests/` | U = 0 free-fermion k-sums (1e-10); exact enumeration of all HS configurations at finite dtau (4-site ring, atomic limit; numbers hard-coded, 4 sigma); fixed configuration: G, phase and Upgrade2 ratio against a dense computation; global move is an involution; HMC on the continuous-field Hubbard ring (alone at beta = 1, with Global_moves at beta = 5; `hmc_vs_exact.py`) against the Fock-space Trotter product with the Gaussian field integrated out (`ref_hubbard_fock.py`, itself checked against the enumeration: `exact-fock-vs-enum`; 4 sigma on errors from 20 blocks). Every test has a negative control | CPU, GPU=host (CI); all four gate machines | REF | CI (`exact_numerics`, `ALF_EXACT_TESTS=ON` only), Gate | [RG2](../KNOWN_ISSUES.md), [T15-1](../KNOWN_ISSUES.md), [HE1](../KNOWN_ISSUES.md) |
| `test_vs_ed/` | exact diagonalisation energies in `test_specs.yaml` (Hubbard chain finite T and T = 0, three MALA specs): fit E(dtau) = y0 + a dtau^2, pass if \|y0 - E_ED\| <= `max_delta` and <= 3 sigma | CPU (manual workflow), devices (gate, device scope only: no projector, continuous fields, Langevin, HMC, global moves) | REF | Manual, Gate | [RG3](../KNOWN_ISSUES.md) |
| `MALA.tests/` | `mala-measurement-cache`: a one-orbital model with Gaussian bosonic action and known Green function (REF); `integration.py` (`mala-measurements`, `mala-restart`, `mala-restart-exact`): runs finish, restarts reproduce, caches consistent, no physics reference (SELF) | CPU | REF / SELF | CI (`mala_regressions` only; not in the gate) | [CI-2](../KNOWN_ISSUES.md) |
| `fuzz/` | `fuzz_inputs.py`: one broken input per case (parameters, seeds, confin, HDF5 files) must stop with a message or run cleanly; `h5mut.f90` corrupts HDF5 files | CPU, GPU=host; serial builds only (text cases without HDF5, HDF5 cases with it) | RULE | CI, Gate | [RG1](../KNOWN_ISSUES.md) |
| `Lowrank.tests/` | the local update `Upgrade2` through the slot (standard, delayed, submatrix): `upgrade2-dense` ratio, decision input, phase and updated G against a dense recomputation, with a planted ratio defect (REF, #98); delayed / submatrix updates: `36-lowrank-unit` against an exactly recomputed G (REF); scheme comparison, slot, global tau range, rank-r precision, CGR phase against the other scheme or the LU (SELF); see the detail table | CPU, GPU=host | REF / SELF | CI, Gate; `-full` and `compare_stab.py` not run | [CT3](../KNOWN_ISSUES.md), [CT4](../KNOWN_ISSUES.md), [T19-2](../KNOWN_ISSUES.md), [BT2](../KNOWN_ISSUES.md) |
| `Lowrank.tests/models/` | test-only Hamiltonians (`Hubbard_Mixed`, `LR_Jz_Test`, `LR_Wide_Test`) for `compare_schemes.py --test-models`, added by `add_test_models.sh` | none | SELF | not run (no pipeline adds the models) | |
| `walkers/` | `walker_gate.py` (ctest `walkers-gate`, registered in `Lowrank.tests/`): 4 walkers in one process against 4 separate runs, also after a restart and with walker groups: `confout` byte-identical | CPU, GPU=host (device path off) | SELF | CI (serial non-HDF5 jobs: `mala_regressions`, `gpu_host`, `debug_build`), Gate (`gnu-cpu`) | [QCF5](../KNOWN_ISSUES.md) (fixed here) |
| `GPU.tests/` | device variants against the host variants of the same code (unit seams S3, whole runs `gpu_e2e.py`, replay `gpu_replay.py`); vendor-library wrappers against host LAPACK; see the detail table | GPU=host in CI; A30 and Max 1550 only in the gate; GPU=amd nowhere | SELF (vendor wrappers REF) | CI (GPU=host jobs), Gate; HIP tests and `planted_44.py` not run | [CI-1](../KNOWN_ISSUES.md), [CT2](../KNOWN_ISSUES.md), [G7](../KNOWN_ISSUES.md), [G9](../KNOWN_ISSUES.md), [G12](../KNOWN_ISSUES.md), [G13](../KNOWN_ISSUES.md), [T19-1](../KNOWN_ISSUES.md), [T20-1](../KNOWN_ISSUES.md), [T30-3](../KNOWN_ISSUES.md), [T35-1](../KNOWN_ISSUES.md), [T38-3](../KNOWN_ISSUES.md), [QCF1](../KNOWN_ISSUES.md) |
| `Accel.tests/` | acceleration-file start-up decisions and messages (`accel-config`, `accel-startup`), the backend dispatcher (`accel-backend`) (RULE); `coverage-matrix`: the DEVICE COVERAGE box of the 7 models against the recorded `coverage_matrix.txt` (SELF) | CPU, GPU=host; coverage matrix in GPU builds with default stabilisation | RULE / SELF | CI, Gate | [T30-1](../KNOWN_ISSUES.md), [CR2-1](../KNOWN_ISSUES.md), [CR2-2](../KNOWN_ISSUES.md) |
| `Build.tests/` | source-structure rules (library layers, settings read, environment reads, device-memory copies, model-free GPU code, vendor names, main calls only, platform and variant blocks, generated dependencies, this table): each `check_*.py` with a `*_test.py` self-test on planted trees (RULE); `strict_s1.py`: this commit against its parent under strict flags, byte for byte (SELF) | source only; `strict_s1` CPU | RULE / SELF | CI (ctest everywhere; `check_*.py` in the lint job; `strict_s1` job), Gate | [BT1](../KNOWN_ISSUES.md) (fixed) |
| `Release.tests/` | `release_gate_selftest.py` (ctest): statistics, spec reader and report decision on planted data (REF for the statistics); `release_gate.py` itself is the gate: GPU-against-CPU Hotelling T^2 (SELF across backends), `test_vs_ed` (REF), planted defects; `pipeline_selftest.py` (ctest): pipeline manager (#88) with a stub `gh` and stub gate, queue, GPU lock, merge check | ctest: any; gate: the four machines | REF / SELF | CI (self-test), Gate | [RG4](../KNOWN_ISSUES.md), [RG5](../KNOWN_ISSUES.md), [RG7](../KNOWN_ISSUES.md), [RG8](../KNOWN_ISSUES.md) |

Files directly in `testsuite/`: `CMakeLists.txt` (switches: `ALF_MALA_TESTS`, `ALF_EXACT_TESTS`, `GPU.tests` only with
`-DALF_GPU`); `test_branch_parameters.json` (17 runs for pyALF `alf_test_branch`: this branch against `master`, `np.allclose`
rtol 1e-5, SELF, Manual workflow `test-branch.yaml`); `compare_dirs.py` and `test_branch_generate_config.py` (generator of
an old GitLab pipeline; not run).

## Detail: Prog.tests

| Tests | Compares against | Strength | Note |
|---|---|---|---|
| `9-Op-Phase`, `10-Op-mmultL`, `11-Op-mmultR`, `14-Op-Wrapdo`, `21-Op-make`, `22-sl-mat-mults` (file `21-sl-mat-mults.F90`) | the older implementation of the same operator routine, kept in the test (1e-14 .. 1e-12) | SELF | |
| `13-Op-Wrapup` | the older implementation kept in the test (`Op_WrapupFFA`), with a non-zero Hermitian operator; max difference / max element <= 1e-12 (measured 2e-16) | SELF | #92: was a zero operator; planted U^T for U^dagger in `Op_Wrapup` fails (old test passed) |
| `27-Op-mmultL-m1` | dense exp(+-g phi O) of a non-zero Hermitian operator by Taylor series with scaling and squaring (1e-12, measured 9e-15), and the round trip `Op_mmultL(+1)` `Op_mmultL(-1)` = 1 (1e-13 x condition of the exponential) | REF | #92: was a zero operator; planted U e^E U^T and conj(U) e^E U^T in `Op_exp` fail (old test passed both) |
| `15-cgr`, `23-cgrp`, `16-get-blocks` | older CGR code kept in the test | SELF | |
| `17-solve-extended-system` | the older ZGETRS solution kept in the test; max difference / max element <= 1e-10 (measured 6e-16) | SELF | #92: was 10 % per element; planted 1e-6 error fails (old test passed) |
| `18-ul-update-matrices`, `19-ur-update-matrices` | `decompose` of side l / r: U D V^dagger (U D V) against the input product A D V^dagger (A D V) by ZGEMM, U unitary (both 1e-12 relative to the largest element, measured <= 8e-15); the largest scale against the old routine. Scales far below the largest are checked only through the product | REF (D(1): SELF) | [TA1](../KNOWN_ISSUES.md) fixed (#92): every `STOP` was commented out; planted missing phase rescale of U in `decompose` fails (old test passed) |
| `24-udv` | U D V (V^dagger) of 10 successive `decompose` calls against the product of the random matrices, max difference / max element <= 1e-12 (measured 1.5e-15) | REF | #92: printed the difference and never stopped; planted missing phase rescale of U in `decompose` fails (old test passed) |
| `71-wrap-dense-plain`, `71-wrap-dense-checkerboard` | propagation of G through a slice against a dense reference (own expm and inverse, own model parameters; 4-site ring, N_FL = 2, six non-commuting complex bond and on-site vertices): `Propagate_slice` (host variant) up and down, `Wrapgr_PlaceGR` up and down (full and partial vertex ranges), `WRAPGRUP` / `WRAPGRDO` without updates, and a sweep up and down with sequential updates (G after every slice against the dense G of the fields then); one dense Op_T and a checkerboard of four bond Op_T; max difference / max element <= 1e-11 (measured <= 8e-14) | REF | #99. Controls `-control-vorder`, `-control-vsign`, `-control-torder` (wrong vertex order, vertex sign, checkerboard order on the dense side) must fail every check that depends on them; planted code defects detected (checkerboard order in `Hop_mod_mmthr`, swapped direction in `Propagate_slice_host`, reversed vertex loop in `Wrapgr_PlaceGR`, field sign in `Op_Wrapup`, hopping before vertices in `WRAPGRDO`). Not covered: `Symm` (symmetric Trotter), time-dependent `Op_T`, global tau moves, MALA, the device variants |
| `74-tau-dense-free`, `74-tau-dense-plain`, `74-tau-dense-checkerboard` | the time-displaced pass `TAU_M` (host variant of the slot time_displaced: `PROPR` / `PROPRM1`, `WRAPUR` + `CGR2_2` at the stabilisation points, the slot measure), started from the code's own `Walker_init_stack` / `Walker_init_GR`; a fixture `ObserT` records GT0, G0T, G00, GTT for every nt = 0..Ltrot. `free`: U = 0 (no vertex), 6-site ring with flux, N_FL = 2, Ltrot = 16, Nwrap = 5, against the closed form with the plane waves of the ring (no matrix exponential); `plain` / `checkerboard`: the fixed-field model of 71 (six non-commuting complex vertices), Ltrot = 8, Nwrap = 3, against a dense reference (own expm and inverse); max over nt of max difference / max element <= 1e-11 (measured <= 3.4e-13) | REF | #100. Controls `-control-tsign`, `-control-flux` (free), `-control-vorder`, `-control-vsign`, `-control-torder` plant a defect on the reference side and must fail every check that depends on them; planted code defects detected (reversed vertex loop in `PROPR`, sign of `PROPRM1`: field cases; sign of G0T at the start, wrong `WRAPUR` range at the stabilisation: all three). Not covered: `TAU_P` (projector), `Symm`, Langevin/HMC forces in the pass, the device variant (`54-gpu-tau` compares it with the host) |
| `75-fourier-direct-direct` | `Fourier_R_to_K` and `Fourier_K_to_R` of `Lattices_v3`, every variant (real, complex with the phase-table cache, `Mat_R`, `Mat_C`), against the direct sum of Documentation/implementation.tex eq. fourier_transform with own cos / sin, after checking the code's r and k points against an own grid (distinct modulo the supercell and the reciprocal lattice, k.L in 2 pi Z, count N); a plane wave exp(i q.r) with an own q against the Kronecker delta; six lattices (square, rectangular, triangular, tilted, 16 x 16), the cached transform in the order 1 2 3 4 5 6 1 2 (four cache slots); max difference / max element <= 1e-12 (measured <= 4e-16) | REF | #100. Controls `75-fourier-direct-ksign`, `-norm` (sign of the exponent, missing 1/N on the reference side) must fail every check that depends on them; planted code defects detected (sign of the phase table, sign in `FT_K_to_R_C`, missing 1/N in `FT_R_to_K`, cache matched by N alone). Dropping only the vector comparison from the cache key changes nothing for lattices of `Make_lattice` (equal labels give equal tables; equivalent mutant). Not covered: the averaging and output of `Print_bin_Latt` (HDF5 / text), the device transform (`57-gpu-ft` compares it with the host) |
| `76-global-tau-threshold` | `Wrapgr_tau_move_attempted` of Wrapgr_mod, the decision of `Wrapgr_Random_update` whether a global tau proposal is attempted: eight ratios around the threshold (1, 2e-7, 1.0000001e-7, 1e-7, 1e-8, 2e-10, 0, -1) against ALF master (`Zero = 10D-8`, `T0_Proposal_ratio > Zero`, so attempted only above 1e-7); exact logical comparison | REF | #107, KNOWN_ISSUES M8. Failed on the code before the fix (1e-7, 1e-8, 2e-10 were attempted: threshold Eps_small = 1e-10). Not covered: the global tau update itself (Upgrade2, the restore of G and fields on rejection) |
| `20-qdrp`, `54-qdrp-prepivot`, `49-udv-det-phase` | Q R = A (P), LU phase of Q, \|det U\| = 1 | REF | |
| `25-assign-UDV-state`, `33-Op-equal`, `37-QMC-runtime-var`, `39-comm-mod`, `40-walker`, `46-alf-exit-*`, `47-trace-updates`, `65-control-finite`, `66-predefined-obs-reexport` | assignment, equality, defaults, exit codes, NaN guard, compile-time names | RULE | |
| `28` .. `32` `Op-validate*`, `34`/`35`/`53` `Op-V-symm*` | accepted / refused operators (WILL_FAIL for the refusals); `53` also against the old dense implementation | RULE (53: SELF) | |
| `36-Ham-smoke-<model>`, `36-Ham-smoke-Spin_Peierls-N*-F*` | every model starts with default parameters; Spin_Peierls accepts only N_SUN 2, N_FL 1 | RULE | [T44-3](../KNOWN_ISSUES.md): PR #117 added the refusal cases |
| `38`, `41`, `42-*`, `43-*`, `45-*`, `51-*`, `63`, `64-*`, `h2-large-beta` | start-up and run-time stops with their messages, thresholds, warnings | RULE | [CT1](../KNOWN_ISSUES.md), [BT2](../KNOWN_ISSUES.md), [CI1](../KNOWN_ISSUES.md) |
| `44-Hubbard-pot-weights-*` | Pot_scal at G = 0 equals the sum of the orbital weights | REF | |
| `72-ham-weights-<model>` (Hubbard (Bilayer_honeycomb), Hubbard-mz (Square, Mz), Hubbard_Plain_Vanilla, tV (Bilayer_square, N_SUN 3), Kondo, LRC (Honeycomb), Spin_Peierls, Z2_Matter) | the documented Hamiltonian of each model (Documentation/*.tex), own parameters: (1) the equal-time scalar observables of `Obser` (Kin, Pot, Part, Ener; Kondo Constraint; Spin_Peierls PhiXY; Z2_Matter Flux) at a fixed Green function (random Gaussian state per flavour, own Gram-Schmidt) against Wick's theorem on single modes (colour sums as loops, bonds from the orbital positions by distance, LRC V_ij from its formula); (2) `S0(n, nt, new)` at a fixed field configuration against W(C')/W(C) of the documented bosonic action over the whole configuration: LRC Gaussian (own V^-1), Spin_Peierls phonon action (every phonon field), Z2_Matter gauge transfer matrix, flux and matter terms (fields identified by their operator); 1e-10 relative (measured <= 2e-14) | REF | #101. Controls `<model>-control` (one coupling of the reference times 1.01: U2, U, U, Vperp, J_K, alpha, lambda, K) must fail every check that depends on it. Planted code defects detected, one per model: Hubbard U2 -> U on layer 2 (H7), Mz Kin times N_FL, Plain_Vanilla Pot weight U -> T, tV Vperp -> V, Kondo J/2 -> J/4, LRC tail without d_min, Spin_Peierls S0 J_y -> J_x, Z2_Matter matter coupling exp(2 dtau J) -> exp(dtau J). Found T101-1 (Spin_Peierls Part twice the particle number). Conventions checked: Pot of Hubbard / Plain_Vanilla / LRC is the two-body part at N = 2; Plain_Vanilla Kin is the hopping only. Not covered: Pot for N_SUN /= 2 in Hubbard and LRC (the estimator has the N = 2 form), Z2_Matter X and Q (Trotter placement of the estimator), Hubbard h0 pinning, flux / twisted hopping, the projector, the Op_V couplings of models whose energy does not read Op_V |
| `55-wf-overlap` | <Psi_L\|Psi_R> = 1 after normalisation, with control | REF | |
| `26-Test-Polymorphic-Fortran`, `67-predefined-obs-lattice`, `68-entanglement` | golden numbers written by the code before a refactor | SELF | |
| `69-slot-measure-*`, `69-stab-dispatch-*`, `70-S0-slice-local-*` | the slot or dispatcher against the code before it, bit for bit; the S0 declaration against the model's `S0` | SELF | [T30-2](../KNOWN_ISSUES.md) |
| `50-make-lib-deps`, `55-make-compiler-two-words` | `make -n` output (only with `ALF_MAKE`) | RULE | |
| files `1`-`4`, `6`-`8`, `12-get-matrix-blocks` | commented out in CMake | NONE | not run, [TA2](../KNOWN_ISSUES.md) |

## Detail: Lowrank.tests

| Tests | Compares against | Strength | Note |
|---|---|---|---|
| `upgrade2-dense`, `upgrade2-dense-planted` | `Upgrade2` through the slot local_update, variants standard, delayed (N_delay 3) and submatrix, one slice of 10 vertices (rank 1 diagonal, rank 2 and rank 3 non-diagonal, complex g, alpha /= 0, N_FL 2, N_SUN 2), up and down, from G = (1 + X)^-1 with random X: the ratio (mode Intermediate) against det(1 + X D) / det(1 + X) with own expm and Gauss-Jordan (1e-10, measured 2e-14); the decision input (mode Final, random number read ahead, S0_ratio = r / w (1 +- 1e-8): planned accept / reject must happen), the phase after an accept, G after the slice flush against the dense (1 + X)^-1 (1e-10, measured 1e-14) | REF | #98; `-planted`: a test-only slot variant with the ratio times 1 + 1e-6 must fail the ratio and the decision checks |
| `36-lowrank-unit`, `-pending`, `-capacity` | real Upgrade2 / wraps against an exactly recomputed Green function; stop messages | REF / RULE | |
| `slot-local-update` | delayed, submatrix, auto against standard through the slot, control row must differ | SELF | |
| `lowrank-compare-schemes` (`compare_schemes.py --quick`) | delayed and submatrix against standard, fixed seeds: `confout` byte-identical, observables 1e-8 | SELF | fails when nothing was compared, a combination compared no number, or its info files report no low-rank proposal and accept (`Low-rank update counts` lines, #93); GPU builds run it with the device path off (`--gpu-build`: the device took the standard update for some settings, [TA3](../KNOWN_ISSUES.md)); `LRC` with Global_tau_moves has no sequential range and is skipped; [CT4](../KNOWN_ISSUES.md) |
| `lowrank-compare-schemes-full` | every scenario, 2 bins | SELF | not run: `ALF_LOWRANK_FULL_TESTS` is set nowhere |
| `52-global-tau-range` | Precision Green < 1e-8 with a partial sequential range, three schemes | RULE | |
| `62-rank-r-precision` | Precision Green of delayed / submatrix at most 2x standard | SELF | |
| `cgr-phase-e2e` | tracked det(U) phase against the LU phase, fault control (debug builds) | SELF | [T19-2](../KNOWN_ISSUES.md), [CT3](../KNOWN_ISSUES.md), [BT2](../KNOWN_ISSUES.md) |
| `compare_stab.py` | default stabilisation against STAB1/2/3/LOG builds, same seeds | SELF | not run (#97) |

## Detail: GPU.tests

Debug-only modes (self-tests, fault injection, `ALF_GPU_*` switches of the debug namelist) are not registered in a build
without `DEBUG`. They run only in the CI job `debug_build` (GPU=host), never on a device in a pipeline (the gate builds
production binaries).

| Tests | Compares against | Strength | Note |
|---|---|---|---|
| `50-gpu-state`, `51-gpu-wrap`, `52-gpu-stab`, `54-gpu-tau` (`gpu-*` ctests) | device tables, wraps, stabilisation, tau pass against the host routines; fault controls | SELF | [G13](../KNOWN_ISSUES.md) |
| `58-slot-propagate`, `62-slot-local-update-device`, `63-slot-stab`, `66-slot-forces` | device variant against host variant through the slot (seam S3) | SELF | |
| `53-gpu-obs` (`gpu-obs-*`) | device measurement against host measurement on random G | SELF | PR #117 removed the Spin_Peierls cases `sp4`, `sp2f` and the sets `Spin_Peierls:4:1`, `:2:2` ([T44-3](../KNOWN_ISSUES.md)) |
| `planted_44.py` | planted edits of `gpu_measure_mod` must fail `53-gpu-obs` | SELF (mutation) | not run (#97); defects 4, 9, 10 removed with T44-3 |
| `57-gpu-ft` | device Fourier transform against the host transform | SELF | |
| `56-kernel-table` | installed backend kernels against the generic bodies | SELF | fails on an empty kernel table; registered only for GPU=intel and GPU=amd (the host and CUDA backends install none of its kernels: built, not registered) (#93); [T35-1](../KNOWN_ISSUES.md) |
| `59-device-memory`, `67-vxb-mala-gate`, `gpu-confin-zero`, `gpu-slot-timers` | synchronisation counters, gate refusal, field check stop, timers leave outputs unchanged | RULE | |
| `gpu_threads.py` (`gpu-omp-threads`) | Start run (Hubbard 6x6) with `OMP_NUM_THREADS` = 2 and unset against the same binary with 1: ends within max(60 s, 10 x the one-thread time), every output file except `info` byte-identical | RULE (hang) + SELF | GPU=host serial builds only; failed on the parent commit on the Mac (hang, 3 of 3), Linux libgomp does not hang ([QCF1](../KNOWN_ISSUES.md), #109) |
| `55-cuda-linalg`, `56-cuda-order` | cuBLAS/cuSOLVER wrappers against host LAPACK; stream order canary | REF | GPU=nvidia noMPI builds only: gate `a30` ctest; CI builds them but runs nothing (#97) |
| `55-linalg-hip`, `kernel-table-hipsolver` | HIP wrappers against host LAPACK | REF | GPU=amd only: not run (#97) |
| `gpu_e2e.py` (`gpu-state-e2e`) | whole runs, GPU path against the same binary with the GPU off: `confout` byte-identical, observables within max(1e-11, 100 x PG, 30 x null) | SELF | without `DEBUG` the ctest leaves the debug-only cases out (`--no-debug-cases`); a skipped case exits 77 (ctest: skipped), no case run fails (#93); [G7](../KNOWN_ISSUES.md), [G9](../KNOWN_ISSUES.md), [G12](../KNOWN_ISSUES.md), [CT2](../KNOWN_ISSUES.md), [T38-3](../KNOWN_ISSUES.md); PR #117 removed `sp-sun4`, `sp-fl2` |
| `gpu_replay.py` (`gpu-replay`) | host accept/reject decisions replayed on the GPU path, sweep by sweep; stale-copy controls | SELF | registered only in `DEBUG` and `REPLAY` builds (replay build: `--no-debug-cases`); a skip exits 77 (ctest: skipped), no case run fails (#93); [T19-1](../KNOWN_ISSUES.md); PR #117 removed `sp-sun4`, `sp-fl2` |
| `gpu_cases.py` + `tempering_cases.py` | tempering with 2 replicas, GPU path against the GPU off | SELF | CI `gpu_host_tempering` only; [T30-3](../KNOWN_ISSUES.md) |
| the two `.sbatch` files | job wrappers for the replay on two clusters (removed at the release cut) | - | not run (hand jobs) |
| `sync_bytes.json`, `gpu_test_debug_mod.F90` | data and helper of the tests above | - | |
