# ALF codemap: build, tests, CI, conventions (written at Code-modularity af22b976; GPU, check scripts and CI jobs updated by #33, 2026-12-06)

Scope: Code-modularity refactor (origin ALF-QMC/ALF PR #656 = Phases 0–5, PR #657 = Phase 6;
Phase 6G commits on top). Base master commit `4c690b04`; 149 commits `4c690b04..HEAD`.
Verified 2026-11-25 by reading files; "unverified" marks anything not run.

## 1. Build and run locally (macOS, Homebrew gfortran)

### Environment (checked on a Mac, 2026-11-25)
- gfortran 16.2.0 (Homebrew GCC), `mpifort`/`mpiexec` = MPICH (Hydra 5.0.1), cmake 4.4.3, python3.
- BLAS/LAPACK: `-llapack -lblas` (macOS system libs). `configure.sh` compiles and runs
  `config/check_libs.f90` and fails if they don't link/run.
- `. ./configure.sh GNU MPI NO-INTERACTIVE` returned 0 here (ALF_FC=mpifort).
- Set `TMPDIR` to a writable dir if /tmp is restricted (configure.sh uses `mktemp -d`).
- pyALF (needed for `alf_test_branch`, `compare_dirs.py`, test_vs_ed) is not on PATH by default; install it in its own environment.
- pyALF cannot parse gfortran's plain-text complex output → use HDF5 builds for anything pyALF
  analyses.

### configure.sh (must be *sourced*; `make` checks `ALF_FC`)
`source configure.sh MACHINE [MODE] [STAB] [HDF5] [Devel] [NO-INTERACTIVE] [NO-FALLBACK]`
(args case-insensitive, any order; later duplicates overwrite with a warning).
- MACHINE: `GNU`, `Intel` (ifort/mpiifort, MKL), `IntelLLVM`|`IntelX` (ifx; MPI = `mpiifort -fc=ifx`),
  `PGI` (pgfortran / mpifort), `SuperMUC-NG`|`NG`, `JUWELS`, `FRITZ-ifort`, `FRITZ-ifx`, `HELMA`
  (cluster entries do `module load`). Unknown/none → fallback serial gfortran, no MPI, unless `NO-FALLBACK`.
- MODE → macros: `noMPI`|`serial` → none; `MPI` (default) → `-DMPI`; `Tempering` → `-DMPI -DTEMPERING`;
  `PARALLEL_PARAMS`|`PP` → `-DMPI -DTEMPERING -DPARALLEL_PARAMS`. GNU compiler: gfortran / mpifort.
- STAB → macros: none (default stabilisation), `STAB1`, `STAB2` (old UDV), `STAB3` (newest,
  separates scales), `LOG` → `-DSTABLOG` (log storage of scales). `-DQRREF` exists only as a
  commented line.
- `HDF5`: adds `-DHDF5 -DHDF5_ZLIB`; self-builds HDF5 1.14.6 into `HDF5/<compiler_version>/`
  via `Libraries/HDF5/install_hdf5.sh` into `Libraries/HDF5/<compiler>/` (asks unless `NO-INTERACTIVE`); override location with `ALF_HDF5_DIR`.
  Never uses a system HDF5.
- Debug macro `ALF_TRACE_UPDATES` (not set by configure.sh): after `source configure.sh ...` run
  `export ALF_FLAGS_PROG="$ALF_FLAGS_PROG -DALF_TRACE_UPDATES"`, `make clean`, `make`. Every Metropolis decision (local, vertex block, sequential and global-tau MALA,
  global tau, global, HMC, global MALA, tempering) appends `walker group index move nt vertex Re(R) Im(R) weight draw decision
  Re(phase) Im(phase)` to `trace_updates.txt` (`Prog/debug/Trace_updates_mod.F90`). `testsuite/walkers/decision_trace.py A B`
  names the first differing decision of two traces and the reason, whatever the order of the walkers in the files. Multi-rank traces use `trace_updates_<rank>.txt` to avoid concurrent writers.
  Without the macro no update emits a trace. The test target `decision-trace` is `ALF.out` with this macro in the modules that
  decide; `testsuite/walkers/decision_records.py` compares it with the stored decisions of the CPU code.
- Decision files keep the columns `site toggle weight` in record mode and `site forced natural weight`
  for replay checks. A device-only comparison uses `-1 -1` for the final two fields. Filenames are
  `replay_decisions.txt` and `replay_check.txt`. Add `_<world rank>` before the extension for several
  ranks, then `_walker_<logical ID>` for several local walkers. For example, rank 1 with two local
  walkers in a single parameter group writes `replay_decisions_1_walker_2.txt` for its first walker.
  The trace keeps the original uniform even when replay forces a different toggle. Only a
  vertex-block local decision can omit its natural comparison and weight. The reader requires
  a complete legacy `ES24.16` weight including the exponent.
  Match runs by owner, site and ordinal. Keep the original record when checking forced decisions.
  The three-column format alone cannot identify a substitution by another row of the same kind.
  Reject an unsuccessful process exit even if the info file already has a completion marker.
- `walkers-references` and `walkers-probe` use the independent `walkers-seed-layout` executable
  from the same CMake build to check the native RNG record widths before reading any fields.
  For standalone `walker_gate.py --a1`, source the matching `configure.sh` first so the script can
  compile `testsuite/walkers/seed_layout.F90` with `ALF_FC` (default `gfortran`), or supply the
  executable with `--seed-probe`. The comparison still uses the original checkpoint bytes.
- Timing macro `ALF_TIMERS` was removed at P2.4 step 4; the last tree with it is the tag `archive/timers-mod` (CG-ALF T8 rebuilds a compile-time timing flag from it).
- `DEBUG` (ticket #17): debug build, macro `-DALF_DEBUG` for `Libraries/Modules` and `Prog` (`make clean` when switching). It reads the debug
  namelist named by `Debug_file` in `&VAR_QMC` (fault injection, self-tests, traces, profiling, replay) and prints a red DEBUG BUILD banner
  in the terminal and the info file; every other build stops on a `Debug_file`. Run time results are identical to the build without it.
- `REPLAY` (ticket #52): production build with macro `-DALF_REPLAY_BUILD` (`DEBUG` includes it). It reads the debug namelist for its key `replay` only
  (record/replay of the Metropolis decisions, `replay_mod`); any other key stops the run; no red banner (info file says REPLAY BUILD).
  A build with neither `DEBUG` nor `REPLAY` refuses the replay setting (any `Debug_file`).
  Tests that need it (GPU fault controls, self-tests, CGR phase comparison, replay) run only in a debug build (CI job `debug_build`).
- `Devel`: GNU adds `-Wconversion -fcheck=all -g -fbacktrace -fmax-errors=10 -pedantic -Werror -Wno-error=cpp`.
- `ALF_FLAGS_EXT`: extra flags appended everywhere (export before sourcing).
- GNU opt flags: `-cpp -O3 -ffree-line-length-none -ffast-math -fopenmp`; `-std=f2008` for Prog/Analysis.
- `configure.sh ... GPU=none|host` (GPU line `Code-modularity-GPU`, P2.4 step 1a): `GPU=host` builds the OpenMP device path (the device variants of the slots, `codemap/accelerate.md`) running on the host; `GPU=none` (default) gives the CPU code unchanged. `GPU=intel` (OpenMP offload + SYCL/oneMKL), `GPU=nvidia` (OpenMP offload + CUDA libraries) and `GPU=amd` (HIP; see below) build for real devices. Run `GPU=host` tests with `OMP_NUM_THREADS=1`.
- GPU e2e tolerance (CI job `gpu_host`, ctest `gpu-state-e2e`, P2.4 step 3): one rule `max(1e-11, 100 x Precision Green mean, 30 x null)` with null = a CPU-only pair of the same case (Nwrap halved), run inside `gpu_e2e.py`; no per-case floors. Details and the 396-cell evidence: docs/gpu-tolerance-rule.md.
- Backend hooks (P2.4 step 3): common GPU code calls only `la_device_sync()` / `la_device_finalize()` of `linalg_mod` (CUDA: stream wait + cuSOLVER info check / handles freed; oneMKL: queue and scratch freed; HIP, host, none: no-op); no `ALF_LA_*` conditional around a sync or finalize in the device modules.
- Backend of the build (ticket #19): `Libraries/Modules/Makefile` compiles one `accel_backend_<technology>_mod.F90` (host for
  `GPU=none|host`, openmp_offload, cuda, sycl_onemkl, hip); `Accel_init` (`accelerate_mod`, called by `Setup_accel`) installs its device
  variants of the `la_*` routines, sync and finalize in `linalg_mod`'s device table. `linalg_mod` has no `#if`. The analysis
  programs link with `ALF_LIB_ANA` (configure.sh: `ALF_LIB` without any GPU SDK library, plus the compiler's offload runtime).
- `GPU=offload` (M5.07): a device without a vendor library. `configure.sh` takes the offload flags of the MACHINE's compiler: ifx
  (`IntelLLVM`, `IntelX`, `SuperMUCNG2`), nvfortran (`PGI`, `HELMAGPU`), amdflang (`AMDFLANG`, serial only), gfortran amdgcn (`GNU`,
  `AMDGPU`, KNOWN_ISSUES R2). An amdflang run stops at the start until KNOWN_ISSUES AF3 is fixed (#494); nvfortran and gfortran amdgcn builds of the whole program are not shown.
  Refusals of this target name #495. Without a device a run stops at the start (test `offload-no-device`); `gpu_disable = .true.`
  runs the host variants. `omp_target_is_present` is called only in builds with offload flags (`ALF_OMP_OFFLOAD`, Makefile). `la_*` come from `backends/openmp_offload/`; no vertex-block kernel. Slower than the vendor
  targets: `testsuite/GPU.tests/92-linalg-bench.F90` times each operation of any GPU build. Tests: `linalg-offload` (against
  BLAS/LAPACK), `offload-target` (flags, no vendor library on the link line).
- `GPU=amd` (P2.4 step 2), **experimental: KNOWN_ISSUES R2 open** (OpenMP target kernels unreliable on gfortran-14 amdgcn;
  the HIP replacements are mandatory). On the amd machine (MI210): `source configure.sh AMDGPU noMPI GPU=amd NO-INTERACTIVE && make`
  (MACHINE `AMDGPU` = GNU plus the toolchain under `ALF_AMD_HOME`, default `~/amd`: `env.sh` with the gcc 14 offload compiler,
  the patched libgomp plugin as `ALF_GOMP`, ROCm `/opt/rocm/core-7.14` with dev headers; it lists missing pieces and stops).
  Elsewhere MACHINE GNU with gfortran >= 14 built with amdgcn offload, ROCm (hipcc, hipBLAS, hipSOLVER,
  rocSOLVER); env `ALF_AMD_ARCH` (default gfx90a), `ROCM_PATH`, `ROCM_INC`. Flags `-foffload=amdgcn-amdhsa -DALF_GPU
  -DALF_LA_HIP`, no `-static`, no `-ffast-math`. The HIP code is `Libraries/accelerate/backends/hip/linalg_hip_mod.F90` (device path of
  `linalg_mod`, presence dispatch), `alf_hipk_mod.F90` + `alf_hip_kernels.hip.cpp` (HIP kernels replacing hot OpenMP kernels
  of `gpu_*_mod` inside `#if defined(ALF_LA_HIP)`), `alf_hip_qr.hip.cpp` (own QR, m <= 2304), `alf_la_hip_shim.cpp`.
  Settings: `hip_qr = .false.` in the acceleration file (hipSOLVER QR only), `hip_omp_kernels = .true.` in the debug namelist (the OpenMP kernels instead of the HIP ones;
  debug build only, warned in the info file; R2), `hip_async = .false.` in the acceleration file (synchronise after every HIP call; both declared by the HIP backend's `Backend_install`). Recommended: `GCN_NUM_THREADS=4`,
  `OMP_TARGET_OFFLOAD=MANDATORY`, and gpu-port's patched libgomp GCN plugin (tag `archive/gpu-port-unified`, path `docs/gpu/platforms/amd_mi210/*.patch`: pooled launches, presync hook for the deferred synchronisation; without it every HIP call synchronises).
  Device tests: `testsuite/GPU.tests/55-linalg-hip` (wrappers vs host), `56-hipk-stab` (HIP vs OpenMP stab kernels),
  registered only for `-DALF_LA_HIP`. CI does not build GPU=amd (no ROCm/amdgcn there): check on the MI210 (`ssh amd`).
  Known: KNOWN_ISSUES R1 (rocSOLVER zgeqrf NaN, guarded), R2 (open; the CGR-phase LU of `cgr_phase = "lu"` in the
  acceleration file and of `cgr_phase_check` in the debug namelist runs on host LAPACK on GPU=amd).
- Exports: `ALF_DIR ALF_FC ALF_LIB ALF_FLAGS_QRREF ALF_FLAGS_MODULES ALF_FLAGS_ANA ALF_FLAGS_PROG`.
- Preprocessor macros actually used in Prog/ + Libraries/Modules: MPI (178 #if lines), HDF5, TEMPERING,
  PARALLEL_PARAMS, HDF5_ZLIB, STAB1/2/3, STABLOG (cgr1, wrapur, udv_state…), OLDNAG, `__PGI`/`__NVCOMPILER`.

### Makefiles
- Top `Makefile`: `all` = `lib ana program`; `lib` → `Libraries/` (Modules → `modules_90.a`,
  libqrref → `libqrref.a`); `ana` → `build/bin/` (`ana.out`, `ana_hdf5.out`, …); `program` → `build/bin/ALF.out`. `build/` is not tracked; `Prog/ALF.out` and
  `Analysis/<name>.out` are relative symbolic links to the programs there, so the old paths keep working.
  Clean: `clean`=`cleanall`, `cleanprog`, `cleanlib`, `cleanana`, `tidy`.
- `Prog/Makefile`: `SRCS` is the single list of core sources (add new modules there, in any order).
  `Prog/gen_deps.py` scans `module`/`use` statements and writes `.deps.mk` (OBJS, MODS, `x.o: y.o`
  rules) → `make -j` safe. `Libraries/Modules/Makefile` uses the same script (`../../Prog/gen_deps.py`).
  Sub-folders (ALF#4): `SRCS` names a source without its folder; make finds it through `VPATH` (any folder below
  `Prog/`, resp. below `Libraries/` for `Libraries/Modules` and `libqrref`), `gen_deps.py --search` too, and stops
  if a name is found twice. Objects, `.mod` files and archives stay flat in `Prog/`, `Libraries/Modules/`,
  `Libraries/libqrref/`, so the test suite and `ALF_LIB` are unchanged. Test `gen-deps-subfolders`.
  Every Prog object also depends on the `.mod` files of `Libraries/Modules` and `ALF.out` on the two archives,
  so a library change rebuilds or relinks the program (no `make clean` needed; test `50-make-lib-deps`).
- Hamiltonians: registered in `Prog/Hamiltonians.list` (+ `Prog/Hamiltonians.list.d/*`):
  Kondo, Hubbard, Hubbard_Plain_Vanilla, tV, LRC, Z2_Matter, Spin_Peierls. `parse_ham.py` generates
  `Hamiltonians_interface.h`, `Hamiltonians_case.h`, `Hamiltonian_*_read_write_parameters.F90`.
- `git.h` regenerated by `Prog/Git_config.sh` (commit hash, `-dirty`, branch, `git status` into info file).

### Commands
```sh
cd <ALF>                                   # a clean checkout; build products are untracked
. ./configure.sh GNU noMPI NO-INTERACTIVE  # or MPI | Tempering | PP ; add STAB1|STAB2|STAB3|LOG ; HDF5 ; Devel
make -j8 all                               # 'all' (not 'program'): Analysis.tests need Analysis/*.o
# switching variant: make clean (objects carry the macros), re-source configure.sh, make all

# quick run (as CI)
cp -r Scripts_and_Parameters_files/Start run && cd run && "$ALF_DIR/Prog/ALF.out"          # serial
mpiexec -n 4 "$ALF_DIR/Prog/ALF.out"                                                       # MPI
# Tempering/PP: copy Start_Tempering instead; analysis then in Temp_0
"$ALF_DIR/Analysis/ana.out" *              # or ana_hdf5.out for HDF5 builds

# unit tests (uses $ALF_FC, $ALF_FLAGS_PROG, $ALF_LIB from configure.sh)
mkdir -p testsuite/tests && cd testsuite/tests && cmake .. && cmake --build . -j8 && ctest -j8 --output-on-failure

# MALA regressions: serial, non-HDF5 build only (CMake FATAL_ERROR otherwise)
. ./configure.sh GNU noMPI && make -j2 all
cmake -S testsuite -B testsuite/tests -DALF_MALA_TESTS=ON && cmake --build testsuite/tests -j2
OMP_NUM_THREADS=1 ctest --test-dir testsuite/tests --output-on-failure
# CI also runs it as "debug": ALF_FLAGS_EXT='-O0 -fno-fast-math -g -fcheck=all -ffpe-trap=invalid,zero,overflow'

# Exact-numerics tests (T15): non-HDF5 builds; MPI, TEMPERING and PARALLEL_PARAMS run ALF under mpiexec (#91); ~15 s optimized, ~35 s debug
cmake -S testsuite -B testsuite/tests -DALF_EXACT_TESTS=ON && cmake --build testsuite/tests -j2
OMP_NUM_THREADS=1 ctest --test-dir testsuite/tests -R exact --output-on-failure
```
- Variant set used per Phase-6 commit (PR #657): clean builds noMPI, MPI, TEMPERING, PARALLEL_PARAMS,
  and MPI with STAB1, STAB2, STAB3, LOG, each followed by ctest; HDF5 builds for HDF5 steps.
- Valgrind (CI): `. ./configure.sh GNU devel noMPI; make program; cd Scripts_and_Parameters_files/test_valgrind;
  valgrind --leak-check=full --errors-for-leak-kinds=definite,indirect,possible --error-exitcode=1 ../../Prog/ALF.out`.

### Checking resident walker groups

Use a clean serial text build with the default UDV layout. Run from the repository root in one shell.
The following local check uses the initial OpenMP device. It must report zero offload width.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
source configure.sh GNU noMPI REPLAY GPU=host NO-INTERACTIVE
make -j8 all
b=testsuite/tests
cmake -S testsuite -B "$b"
cmake --build "$b" -j8
ctest --test-dir "$b" -j1 --no-tests=error --output-on-failure -R '^gpu-resident-(execution|natural|exact)$'
ctest --test-dir "$b" -j1 --no-tests=error --output-on-failure -R '^gpu-resident-replay$'
```

- `gpu-resident-execution` checks the schedule, counters and transfers. `gpu-resident-natural`
  compares two bins with separate walkers and tests a restart from width two to four.
  `gpu-resident-exact` uses free fermions. `gpu-resident-replay` needs REPLAY or DEBUG.
  It forces each ID's recorded decisions and checks the unforced weights too.
- For hardware evidence use the device's build settings, the machine lock and
  `OMP_TARGET_OFFLOAD=MANDATORY`. Verify actual grouped launches with a separate trace.
  Keep a clean production build for statistics and timings. Use a fresh CMake build directory
  when changing options and clean the make build between configurations.
- To include the interacting ring test, configure CMake with `-DALF_EXACT_TESTS=ON`.
  Run `gpu-resident-exact-statistics` once per planned sample and retain the bins on failure.
  Investigate a failed statistical test before any further measurement.
- `-DALF_RESIDENT_BENCHMARKS=ON` adds four long tests to CTest. Select one size at a time,
  for example `ctest --test-dir "$b" -j1 -V --no-tests=error -R '^gpu-resident-benchmark-L12$'`.
  Each case starts from the same four warmed checkpoints at every width, with four balanced
  orders and a separate half-wrap host control. A failed comparison suppresses the case's
  speed summary. Both `rings-*` and `bench-L*-*` directories remain under
  `$b/GPU.tests/resident_runs/`. Archive them before cleaning.

See [resident settings and coverage](accelerate.md#resident-walker-groups) and the
[host-derived tolerance](../../gpu-tolerance-rule.md).

### testsuite/ contents
- `testsuite/AUDIT.md`: per test directory what it compares against, backend, strength (independent reference /
  self-consistency / rule / cannot fail) and pipeline; checked by ctest `audit-table`.
- `CMakeLists.txt`: compiler/flags/libs from env (`ALF_FC`, `ALF_FLAGS_PROG`, `ALF_LIB`), fallback
  gfortran defaults. Subdirs: matmod.tests, Prog.tests, Analysis.tests; MALA.tests if `ALF_MALA_TESTS=ON`; Exact.tests if `ALF_EXACT_TESTS=ON`.
  Tests link the `.o` files of the normal make build → build first.
- `matmod.tests/` (Libraries/Modules): 1 diag real; 2–9 matrix inverses (real/complex, variable sizes);
  10 initd; 11/12 UDV complex/real; 13-linalg: every `la_*` wrapper of `linalg_mod` vs direct BLAS/LAPACK, bitwise.
- `Prog.tests/`:
  - Operator_mod: 9 Op-Phase, 10/11 Op-mmultL/R, 13/14 Op-Wrapup/Wrapdo, 21 Op-make, 22 (file 21-sl-mat-mults),
    27 Op-mmultL-m1, 28 Op-validate, 33 Op-equal, 34 V-symm-pass; expected failures (WILL_FAIL):
    29 hermitian, 30 type, 31 projector, 32 1x1, 35 V-symm.
  - 26 polymorphic OpT types (OpTTypes/DynamicMatrixArray/ContainerElementBase).
  - cgr: 15-cgr, 20-qdrp, 23-cgrp; cgr2_2: 16-get-blocks, 17-solve-extended-system;
    udv_state: 18/19 ul/ur-update-matrices, 24-udv, 25-assign-UDV-state.
  - 36-Ham-smoke-<model>: Alloc_Ham + Ham_set + Validate with default parameters, one ctest per model in
    Hamiltonians.list (auto-discovered), own run dir, 60 s timeout. Skipped in TEMPERING builds.
  - 37-QMC-runtime-var (defaults, set/get, CPU_MAX policy); 38-QMC-runtime-lock-fail (setter after
    `lock_QMC_runtime_settings` must abort, WILL_FAIL).
  - 39-comm-mod (comm_mod rank/size/reduce/bcast); 40-walker (qmc_walker_mod layout/alloc/dealloc,
    skipped in TEMPERING builds). MPI builds run 36–40 via `mpiexec -n 1`.
  - Files 1–4, 6–8 exist but are commented out in CMake; `16-UDV/`, `18-UDV/` are old standalone Makefile tests.
- `Analysis.tests/1-maxent-kernel-overflow` (links `Analysis/maxent_wrapper_mod.o`; the source is `Analysis/maxent/maxent_wrapper_mod.F90`, objects and binaries stay flat in `Analysis/`).
- `MALA.tests/`: `mala-measurement-cache` (Fortran, links all Prog objects except main.o via `Prog/.deps.mk`),
  `mala-measurements`, `mala-restart` (`integration.py` runs ALF.out on a 4-site Hubbard chain). Label MALA.
- `Exact.tests/` (T15, label `exact`, references from exact calculations, each test with a negative control): `u0_free_fermions.py`
  (U = 0 against the free-fermion k-sums, tolerance 1e-10), `hubbard_enum_vs_qmc.py` (ring of 4 sites and the atomic limit against
  `ref_hubbard_enum.py`, exact enumeration of all HS configurations at the finite dtau; the numbers are hard-coded in the test; 4 sigma band),
  `exact-fixed-config.F90` (fixed SU(2) configuration: G, phase, Upgrade2 ratio against a dense computation), `exact-global-move.F90`
  (the Hubbard global move is an involution). Python tests are stdlib only.
- `fuzz/` (P2.8 input fuzzing, KNOWN_ISSUES.md Z1-Z10): `fuzz_inputs.py ALF_DIR ALF_EXE WORK [--hdf5] [--only a,b]`
  changes one input of the Start case (parameters, seeds, confin_0, confin_0.h5, data.h5) per case and classifies
  the run (clean stop / runtime stop / crash / hang / NaN / frozen / runs); `h5mut.f90` corrupts HDF5 files (built
  with ALF's h5fc). CTest `54-fuzz-*` to `61-fuzz-*`, serial builds only (text cases without HDF5, HDF5 cases with it).
- `test_vs_ed/`: `test_specs.yaml` (5 specs: hubbard_finT_chain, hubbard_T0_chain, 3× MALA variants);
  each runs 5 Δτ values, fits E(Δτ)=y0+aΔτ², passes if |y0−E_ED| ≤ `max_delta` (0.001) and ≤ `max_sigma` (3)σ.
  `prep_test.py` → dirs + CI matrix, `simulate.py`, `analysis.py`.
- `test_branch_parameters.json`: 17 runs for alf_test_branch: Hubbard_N_Leg_Ladder(_temper), Langevin,
  Langevin_1, HMC_1, Hubbard_PAM(_1,_2), Hubbard_Bilayer, Hubbard_Plain_Vanilla(_1), Kondo, LRC, tV,
  Z2_Matter, Spin_Peierls, Hubbard_Global_moves (added in 0.11 `c2e52844`).
- `test_branch_generate_config.py`: generates a *GitLab* CI pipeline (`generated-config.yml`, runner tag `k8s`,
  images on git.physik.uni-wuerzburg.de, `macGNU` with tag `macos`); `--github` raises NotImplementedError.
- `compare_dirs.py DIR_R DIR_T [--results f]`: pyALF analysis of both dirs, `np.allclose` per observable.

## 2. Regression procedure "bitwise identical to master"

Tool facts (read from pyALF source, `py_alf/cli/alf_test_branch.py`):
- `alf_test_branch` runs `git checkout <branch>` inside `--alfdir`, compiles R and T, runs each parameter
  set, analyses with pyALF and compares with `np.allclose` (rtol 1e-5, atol 1e-8). So it is NOT a
  bitwise test by itself; it writes `test.txt` (`<name>: True/False`, `Total`). Exit 1 on failure.
- Because it checks out branches, use a separate clone (git refuses to check out a branch that is
  checked out in another worktree; it also needs a clean tree).

Procedure used for every Code-modularity commit (PR #656/#657 descriptions):
```sh
git clone <repo> /path/alf_tb && cd /path/alf_tb   # both master and the test branch available
export ALF_DIR=$PWD
alf_test_branch --alfdir $PWD --sim_pars $PWD/testsuite/test_branch_parameters.json \
  --machine GNU --mpi --n_mpi 4 --branch_T <branch> --branch_R master --devel
# (CI adds --mpiexec_args=--use-hwthread-cpus for Open MPI only)
cat test.txt                                         # all 17 must be True
```
Then, for "bitwise":
1. compare the 18 `info` files of R vs T runs (dirs `<name>` vs `<name>_test`, Tempering: `Temp_*`);
   ignore lines that always differ: `START TIME`, `FIN TIME`, `CPU Time`, git hash/branch/status block
   (`qmc_setup_mod` writes them; `git.h`/`git_status.h`). Everything else must be identical.
2. a `Scripts_and_Parameters_files/Start` run with master and branch binaries (same configure line):
   output files identical (plain-text builds: `diff`/`cmp`; exact file list compared: unverified).
3. for steps touching stabilisation/sweeps/updates: also Start runs with STAB3 and LOG builds, and a
   CPU_MAX truncation run on 3 ranks (clean stop).
- Never compare across compilers/builds: RNG streams differ between compilers.
- Commit messages record the outcome ("Bitwise identical to master." / "Results unchanged: bitwise
  identical to master."); 54 of 149 commit bodies say "bitwise".
- CI equivalent: workflow `test-branch.yaml` (manual dispatch), branch_T = the dispatched ref.

## 3. CI (.github/workflows, all on GitHub-hosted runners)

No `self-hosted` runner in any workflow. Runners: `ubuntu-latest` (mostly in containers
`ghcr.io/alf-qmc/alf-container/{alf,pyalf}-requirements/<image>`), `ubuntu-slim`, `macos-latest`.
The GitLab mirror (git.physik.uni-wuerzburg.de) has its own runners (tags `k8s`, `macos`) used by
the generated GitLab pipeline.

| Workflow / job | Trigger | What it does / enforces |
|---|---|---|
| tests.yml `lint_stopcommands` | every push, dispatch | fails on `stop`/`error stop` at line start in `*.F90` (excl. Analysis, HDF5, testsuite, runtime_error_mod.F90) |
| tests.yml `report_use_only` step 1 | push | **fails** on `USE` without `ONLY:` in `Prog/*.F90`, excl. `Prog/Hamiltonians/*`, `Prog/model/matTypes_mod.F90`; allowed bare: `mpi`, `hdf5`, `h5lt`, `alf_hdf5` (since 1.34 `af6be0f1`) |
| tests.yml `report_use_only` step 2 | push | **fails** on direct `call z(gemm|hemm|trsm|trmm|gemv|geru|scal|copy|lacpy|getrf|getrs|getri|geqrf|geqp3|ungqr|unmqr)(` in `Prog/*.F90` + `Libraries/Modules/Mat_subroutines_mod.F90`, excl. Hamiltonians, `Operator_mod.F90`, `matTypes_mod.F90` (since 6G.C10 `618674ac`) |
| tests.yml `report_use_only` step 3 | push | report only: count of bare USE in Prog/ (step 0.14) |
| tests.yml `report_use_only` structure checks | push | **fail** (scripts in `testsuite/Build.tests/`, ADRs 0002-0004, 0007): `check_library_layers.py` (library direction, vendor files only in backends), `check_accel_settings.py` (a declared setting is read), `check_env_reads.py` (environment read only in `accelerate/config`), `check_device_memory.py` (copies only through `device_memory_mod`), `check_gpu_model_free.py` (no model name in GPU code), `check_vendor_names.py` (no vendor/machine name, technology switch or `ALF_GPU` outside the backends and `DEVICE_MODULES`; ALLOW list may only shrink, owner #35) |
| tests.yml `report_use_only` walker ownership | push | **fail** on hidden selectors, retired interfaces or broken negative and immutable controls (`check_walker_ownership.py`, `walker_ownership_test.py`, CTest `walker-ownership`). See [rule 14](../../CODING_CONVENTIONS.md). |
| tests.yml `report_save_state` | push | awk scan of `Prog/*.F90` + `Libraries/Modules/*.F90` (**incl. Hamiltonians**): reports `local_save`, `module_save`; **fails** on `local_implicit` (local initialised in declaration, non-PARAMETER) (since 2.13 `bc88e1a3`) |
| tests.yml `test_linux` | push | matrix {trixie GNU, bookworm-pgi-24-09 PGI, bookworm-intel-2024.2 INTEL, bookworm-intel INTELLLVM} × {noMPI, MPI, TEMPERING, PARALLEL_PARAMS}, always `Devel HDF5`; action `alf_test` |
| tests.yml `test_macos` | push | macos-latest, GNU × 4 modes, `Devel HDF5`; brew mpich + gcc |
| tests.yml `mala_regressions` | push | trixie, GNU noMPI, `optimized` and `debug` builds, `-DALF_MALA_TESTS=ON`, ctest |
| tests.yml `exact_numerics` | push | trixie, GNU noMPI, `optimized`, `debug`, `LOG`, `STAB3`; `-DALF_EXACT_TESTS=ON`, `ctest -R exact` (~20-40 s per job) |
| tests.yml `gpu_host` | push | GNU serial, `GPU=host`, {optimized, debug} x {default, LOG, STAB3}: build, ctest incl. the GPU unit tests, e2e and replay (S2 on host) |
| tests.yml `debug_build` | push | `GPU=host DEBUG`: the debug-only tests (fault injection, self-tests, CGR phase, replay) |
| tests.yml `gpu_host_tempering` | push | `GPU=host` with TEMPERING, 2 replicas on 2 ranks, device path vs `gpu_disable` |
| tests.yml `gpu_intel_compile`, `gpu_nvidia_build` | push | compile only: `GPU=intel` (oneAPI), `GPU=nvidia` (PGI); no device in CI (`GPU=amd` is checked on the MI210) |
| tests.yml `strict_s1` | push | parent commit and HEAD built with `-fno-fast-math -ffp-contract=off`, outputs byte for byte (`strict_s1.py`, ADR 0009); `[results change]` in the SUBJECT line of the commit under test allows a change (body and other commits do not count; the commits using it are printed); `DIFF info` on a merge commit that adds info lines (slot additions) is not a change of numbers |
| tests.yml `valgrind_gnu_trixie` | push | GNU devel noMPI, valgrind on `test_valgrind` run, fails on leaks |
| tests-broad.yml | manual dispatch | 9 images (bullseye/bookworm/trixie/bullseye-openblas GNU, 2 PGI, 2 INTEL, INTELLLVM) + macOS × 4 modes × {Devel,""} × {HDF5,""} |
| test-branch.yaml | manual dispatch | alf_test_branch vs master, 8 container images + macOS, `--mpi --n_mpi 4 --devel`; uploads `test.txt` |
| test-vs-ed.yaml | manual dispatch | prepare matrix → simulate (Linux containers + macOS) → analyze; uploads `results.png`, `results.json` |
| doc.yml | every push, dispatch | `latexmk -pdf doc.tex` in container `aergus/latex`; doxygen `tools/doxygen/Doxyfile`; deploys Pages only on master |
| mirror.yml | push to main, master, `ALF-**`, tags | force-push to GitLab mirror (only in repo ALF-QMC/ALF) via mirror-template.yml |

Composite action `.github/actions/alf_test/action.yml` (args = configure.sh args):
macOS toolchain (brew mpich, gfortran symlink, HDF5 cache) → `. ./configure.sh $ARGS; make all` →
Start (or Start_Tempering) run, serial or `mpiexec -n 4` → analysis → unit tests (`cmake ..; ctest -VV`).
Facts to know:
- Unit tests are skipped when `ALF_FC` is `mpiifort -fc=ifx` (IntelLLVM MPI modes).
- The analysis step tests `$CONFIG_ARGS` for HDF5, but nothing sets `CONFIG_ARGS`, so it always runs
  `ana.out *` (also in HDF5 builds).
- Concurrency: tests.yml/tests-broad/doc cancel in-progress runs of the same ref.
- Enforced by ctest `platform-blocks` (ticket #10): no `#if` on MPI or HDF5, no `use mpi/hdf5/h5lt/alf_hdf5`, no `MPI_`
  or `h5*_f` call in `Prog/` (except the tempering exchange step in `Global_mod`, until #11).
- Not enforced by CI: "no implicit SAVE at module level", PROTECTED state (enforced by the compiler instead).

## 4. Coding conventions (Code-modularity rules) with evidence

1. Every `USE` in `Prog/*.F90` outside `Prog/Hamiltonians/` has an `ONLY:` list; exceptions `mpi`, `hdf5`,
   `h5lt`, `alf_hdf5`. — steps 1.1–1.33, CI since 1.34 `af6be0f1` (tests.yml `report_use_only`).
   Hidden re-exports were removed; modules must import what they use themselves (1.11 `28f45e1e`, 1.21 `ccb3265f`).
2. No implicit SAVE: never initialise a local in its declaration; use `parameter` for constants or an
   executable assignment. Applies to Hamiltonians and Libraries/Modules too. — 2.1–2.12, CI fails since
   2.13 `bc88e1a3`.
3. No `STOP`/`ERROR STOP`; terminate via `Terminate_on_error(ERROR_*, __FILE__, __LINE__)` (or `alf_exit(code)` for a bare exit status) from
   `Libraries/common/runtime_error_mod.F90`. — tests.yml `lint_stopcommands`; 5.13 `46c84bab`.
4. Runtime (QMC control) parameters live in `Prog/init/QMC_runtime_var_mod.F90` with get_/set_ accessors and
   `lock_QMC_runtime_settings` (setter after lock aborts). Policy logic belongs there, not in main:
   `apply_CPU_MAX_policy`, `apply_Langevin_overrides`, `set_default_global_tau_sampling`. — 3.1–3.5
   (`d2337a3f`, `80d25e4c`, `f366ceae`, `408618d4`, `b403b024`); tests 37, 38.
5. Model state in `Hamiltonian_main` is `PUBLIC, PROTECTED` (Ndim, N_FL, N_FL_eff, N_SUN, Ltrot, Thtrot,
   Projector, Symm, Group_Comm, Op_T, Op_V, WF_L, WF_R, Calc_Fl, Calc_Fl_map, reconstruction_needed);
   only Hamiltonian submodules write it. Outside: `Setup_flavor_map`, `Set_Group_Comm`, `Clear_Ham_state`,
   `Set_model_for_testing`. Writable: `ham`. Each walker owns its fields. Allocatable arrays use macro
   `PROTECTED_ARRAY` (empty under `__PGI`/`__NVCOMPILER`, compiler bug). — 4.1–4.18, CHANGELOG 2026-11-21.
6. MPI communication goes through `Libraries/parallel/comm_mod.F90` (`comm_rank/size`, `is_root`,
   `comm_world*`, `comm_reduce_sum/max/mean(_array)`, `comm_bcast`; serial no-ops without MPI).
   Root guards: `if (is_root(Group_Comm))` instead of `#ifdef MPI / Irank_g == 0`. — 5.1–5.13, 6.8 `d7411a7a`.
   (Convention, not CI-checked.)
7. Walker state and reusable workspaces belong to `qmc_walker_t` (`Prog/montecarlo/qmc_walker_mod.F90`).
   Allocate solver, measurement and tau scratch in `Walker_alloc`. Prepare group buffers before
   the slice loop and reserve each participating walker until scatter. See [engine ownership](engine.md#3-where-data-lives).
8. QMC core calls BLAS/LAPACK only through `la_*` wrappers in `Libraries/linalg/linalg_mod.F90`
   (same argument list as the reference routine), with whole arrays, not element addresses. — 6G.A*, 6G.B1
   `d2a3bb64`, 6G.C1–C9, CI since 6G.C10 `618674ac`.
9. main.F90 only orchestrates (no `#if` since ALF#9; set-up and clean-up in `qmc_init_mod`); steps live in `qmc_setup_mod`, `qmc_walker_mod`, `qmc_sweep_mod` and its step modules (`slice_*_mod`, `tau_walk_mod`),
   `qmc_driver_mod`. — 6.5–6.7, documented in sampling.tex (6.9 `0d5844c9`).
10. Every refactor step is behaviour-neutral and bitwise identical to master (Section 2); when not
    obviously so, the message argues why (e.g. "None of the moved calls draws random numbers", 6.7h `37ea48ea`).
11. New/moved functionality gets a unit test in `testsuite/` (37–40, 13-linalg); tests must compile in all
    STAB/LOG variants (`5f1c3855`); core routines must not need MPI_Init in unit tests (`af22b976`).
12. New core source file → add to `SRCS` in `Prog/Makefile` (or `Libraries/Modules/Makefile`; library sources go into a role folder, see `Libraries/README.md`); deps are automatic.
13. Interfaces of existing routines, Hamiltonians, input and output stay unchanged; CHANGELOG only for
    user-visible/backward-incompatible changes (PR #657: "the CHANGELOG, because nothing changes for users").
14. Exempt directories: `Prog/Hamiltonians/` (USE/BLAS rules),
    `Prog/model/matTypes_mod.F90` (not compiled), `Prog/model/Operator_mod.F90` (BLAS rule).

## 5. Documentation, CHANGELOG, CONTRIBUTING

- `Documentation/doc.tex` (SciPost class) `\input`s: intro; model, updating, langevin, hmc,
  stabilization (Sec. finite T); pqmc; sampling (Sec. Monte Carlo sampling, Alg. 1 `alg:1`
  "Basic structure of the QMC implementation in Prog/main.F90 and the qmc_*_mod modules");
  implementation (+time_dependence), files; running; Hubbard_Plain; predefined (+predefined_lattices,
  generic_hopping, interaction_vertices, predefined_observables, trial_wave_function); Model_classes
  (+Kondo_SUN, LRC, Z2_Matter, Spin_Peierls); maxent; conclusion; appendices wick, performance, license.
  MALA is in updating/sampling/files.tex; protected model state/flavour map in implementation.tex.
  Build: `cd Documentation && latexmk -pdf doc.tex` (CI does this on every push).
- Run `mkdir -p build/doxygen && doxygen tools/doxygen/Doxyfile` to generate HTML in `build/doxygen/html`.
- `CHANGELOG.md` = "Log of backward compatibility changes and critical bugs", newest first. Entry:
  `### YYYY-MM-DD <title>`, then `Author: ... <br>` and links (GitHub PR/issue, GitLab MR) or `Branch ...`,
  then what breaks and a numbered list of what to change (with Fortran snippets), optional
  `#### Optional changes`.
- `CONTRIBUTING.md` (27 lines): community process only (core-dev voting on GitLab, release cycle:
  minor releases April/October, major ~3 years). No coding rules; those live in CI + commit messages.

## 6. Commit-message style (Code-modularity branch)

- Subject: `<step>: <what changed>`; step = `<phase>.<n>[letter]` from the refactor plan
  (`0.11`, `1.34`, `4.5`, `6.1a`, `6G.D1`). Non-plan commits: `<area>: <subject>` (`testsuite: ...`,
  `UDV_Wrap: ...`, `main: ...`, `fix: ...`). Subject is a statement of the new state, no period,
  e.g. "6G.D1: CGR: work arrays allocated once per run", "4.5: Hamiltonian_main: Ndim PROTECTED".
- Body: short plain-English paragraphs wrapped at ~72: what moved where (routine and module names),
  why (often GPU preparation), why results cannot change, what is NOT changed, which test covers it,
  numbers where relevant ("before 6G.C1 it would have found 103 calls").
- Verification line: "Bitwise identical to master." or "Results unchanged: bitwise identical to master.";
  test-only commits say "Only test sources change; ALF itself is unchanged."
- Trailer: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` (147/149 commits).
- One logical step per commit; fixes of earlier steps name them ("fixes 1.24", "(fixes 1.31)").
- Author on this branch: "Fakher Assaad Home" (a few web-UI commits by `fassaad`).
