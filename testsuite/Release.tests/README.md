# Release gate (ALF Warp)

`release_gate.py` writes the one report that decides a Warp release tag (spec luisthremer/ALF#49, "Testing Decisions";
ticket #59). The tag follows only a green report. The gate runs on the release branch; its parts run on the machine that
has the build, each part writes one result file (JSON), and `report` reads them all.

## What the report requires

| check | labels | passes when |
|---|---|---|
| `build` | `gnu-cpu`, `intel-cpu`, `max1550`, `a30` | `configure.sh <config>` and `make lib program` succeed, `Prog/ALF.out` exists |
| `ctest` | the same four | the full ctest with `ALF_EXACT_TESTS=ON`: no test failed or not run, every exact test (free fermions, enumeration, fixed configuration, global move, MALA against ED, their controls) present and passed |
| `coverage` | `max1550`, `a30` | each of the 7 supported models, Ltau 1 and 0, `coverage_strict = .true.`, `Sequential_scheme = "auto"`: exit 0, a device backend in the DEVICE COVERAGE box, no `HOST VARIANT` entry, line `Host variants: 0` |
| `stats` | `<gpu>/<model>` for the 7 models, `<gpu>-mpi/Hubbard`, `<gpu>-stab3/Hubbard`, `<gpu>-log/Hubbard` | GPU run against a CPU run (GNU build), same parameters, fresh seeds on both sides: Hotelling T² of the four means, p ≥ 0.0027 (two-sided 3 sigma) |
| `ed` | `max1550`, `a30` | `test_vs_ed` tests in device scope (`ed --scope device`, the default; `--scope cpu` runs every test on a CPU build, #97): energy extrapolated in dtau², within `max_delta` and `max_sigma` of exact diagonalisation (criteria of `testsuite/test_vs_ed/analysis.py`) |
| `clean` | `branch` | no development-process file on the branch |

All non-planted results must come from one commit (`GATE_COMMIT` written by `pack`), and every planted defect of
`PLANTS` must have been seen failing its check with the same version of the gate (sha256 of `release_gate.py`). A change
of the gate script therefore needs the planted-defect runs again.

What the report refuses even when a result says passed (review of PR 78, items 4 and 5; `refused()`, shown as
`FAIL (refused: <reasons>)`):
- options that are not the pre-registered ones (`REGISTERED`): `--cmake-args` and `--ctest-args` of `build`/`machine`
  (e.g. `-E 54-fuzz`; the machine gate's own `-j` and JUnit file are not recorded), `measure --skip/--rebin/--nbin` on
  either side, `ed --nbin-scale/--only/--allow-host/--scope`; an option that is not recorded counts as different;
- a ctest that ran fewer tests than `ctest -N` lists (recorded as `listed` and `total`) or fewer than `CTEST_MIN` of its
  build (173 CPU, 267 GPU; 2026-12-11: 232 for GNU noMPI on macOS, 373-376 on the A30);
- statistics with other parameters than the gate's for the model (`nominal_params`);
- a binary that is not the claimed build: `build` writes `GATE_BUILD.json` (label, configure line, commit, plant) into
  its tree, and `coverage`, `measure` and `ed` record it with their result. Refused: no `GATE_BUILD.json` (a binary the
  build part did not make), another commit, another label (stats: the GPU side its label, the CPU side `gnu-cpu` or
  `intel-cpu`, of which the measurement label is the build label or starts with it, as `gnu-cpu-a30`; `ed`: `<gpu>` or
  `<gpu>-mpi`), a planted build, a configure line that does not fit the label (an `-mpi` label needs `MPI`, `-stab3`
  `STAB3`, `-log` `LOG`, the other labels none of them; also for `build`/`ctest`);
- runs that do not fit the label: every run records `--mpiexec`, the processes it starts (`-n`/`-np`) and what the
  binary writes into `info` (`Number of mpi-processes`, `STAB3 is defined`, `LOG is defined`); the two must agree, an
  `-mpi` label needs at least 2 processes, `-stab3`/`-log` their define, the other labels none. `compare` and `ed`
  also fail such a run (so the plant `nompi-binary` is seen failing);
- `coverage` and `stats` that are not device runs (`ed`: `FAIL (no device backend, --allow-host)` as before).

Only the labels the report requires are checked against a label. The machine gate's own labels
(`gnu-mpi-stab3-gpunvidia`, `-cpuref`, `-hostpath`, `-stabref`) are not, and its verdict is decided as before.

## After a red

Every result is a new file (an attempt, review of PR 78, item 3): it is written with open mode `x`, never over an
existing file, and has an `id` (`<check>-<label>-<YYYYmmddTHHMMSS>-<6 hex>`). The first attempt keeps the name
`<check>-<label>.json`, later ones are `<id>.json`; measurements likewise (`.json.m`). The report lists every attempt of
every required label (id, date, verdict, investigation). An attempt that failed, was refused, did not run (`SKIPPED`)
or shares its CPU reference (RG7) keeps its label red, also when a later attempt passes, until its investigation is
logged:

```
python3 testsuite/Release.tests/release_gate.py investigate --results R --attempt <id> --note "<what was found, with the evidence>"
```

The label is green again only with an investigation for each such attempt and a passing attempt (fresh seeds). A
statistical failure is investigated (replicas, the CPU reference, the bins), never re-run until green; the note and
every attempt stay in the report for the reviewer. Results of another gate version are refused attempts too: after a
change of the gate start a new results folder.

Skips are skips (ticket #87). Every result file has `ran`: whether the check came to its decision. A check that did not
run is never a pass: the report shows it as `SKIPPED` and stays red, and a planted defect counts as seen failing only if
its check ran (a planted `ctest` run whose build failed is no evidence). Not run means: `ctest` without a ctest summary
(no build), `stats` with a GPU or CPU run that stopped, `ed` with an in-scope test left out by `--only` (listed in
`skipped`) or a test whose runs did not all finish. The `ctest` result lists its tests by kind: `failed`, `skipped`,
`not_run`. A run that hits `--timeout` is stopped with rc 124 and fails its check with the reason (KNOWN_ISSUES RG5).

## Statistics

- Quantities per model: energy (`Ener_scal`; Spin_Peierls `Pot_scal`, Z2_Matter `Flux_scal`), density correlation
  (`Den_eq`; Spin_Peierls has none: `Dimer_eq`), spin correlation (`SpinZ_eq`), time-displaced spin correlation
  (`SpinZ_tau` at tau = beta/2). Lattice files: trace over orbitals at the momentum of largest |kx| + |ky|, chosen by
  this rule and never from the data.
- Means are sign-weighted ratios (sum O s / sum s, per file). First 4 bins dropped (warm-up), jackknife over blocks of 4
  bins; the error of each quantity is the largest over block sizes 1, 2, 4, ... with at least 10 blocks, so
  autocorrelation that the block size does not resolve is not hidden.
- One CPU reference per GPU (KNOWN_ISSUES RG7, ticket #96): every `stats` result names its CPU measurement by its seeds
  (`cpu_seeds`). The report fails a `stats` result whose CPU measurement is also the reference of another GPU (the GPU of
  a label is its part before `/` and `-`, so `a30-mpi/Hubbard` may share the reference of `a30/Hubbard`), and one that
  names none. Run `measure --cpu` once per GPU (labels `gnu-cpu-a30`, `gnu-cpu-max1550`).
- Comparison: means and covariances only, never bins of one run against bins of another. Quantities without variance in
  both runs must agree to 1e-10 relative. Quantities that are linear combinations of others (density and spin correlation
  of an SU(2) model) are dropped from T² (pivoted Cholesky of the correlation matrix) and listed. T² uses the F
  correction for the estimated covariance; per-quantity z values are reported.
- Statistics per model: 40 sweeps x 44 bins, more where the planted coupling shift was not seen otherwise (LRC,
  Spin_Peierls, Z2_Matter: `STATS_EDITS`). The coupling of Spin_Peierls is J = (Jx, Jy); the plant shifts both.
- A failed statistical check of this report is investigated, never re-run until green (see "After a red"). (The pipeline manager's rerun rule for the statistical ctest tests, ticket #89, is a separate rule, see below.)
- False alarms: each comparison passes a correct build with probability 1 - 0.0027. The report has 20 comparisons
  (7 models and 3 variants on 2 GPUs), so a correct release is red by chance with probability
  1 - (1 - 0.0027)^20 = 5.3 % (5.8 % with the two `ed` checks at 3 sigma). Such a red is investigated like any other.
  For LRC the rate is higher: its SpinZ error bars are too small (KNOWN_ISSUES RG17).
- The settings were chosen after looking at data: `Ham_omega0 = 1` for Spin_Peierls and the larger NSweep / NBin of
  Spin_Peierls and Z2_Matter (`STATS_EDITS`) were chosen after the planted-shift runs and the null calibration, on CPU
  runs only (no GPU data), so that the plant is seen (CPU plant pairs p <= 4e-6 and <= 3.5e-7) and null pairs pass.
- Null calibration (two CPU runs with fresh seeds, gate settings): 42 pairs, smallest p 0.0146, none below 0.0027
  (PR of #59).
- `ed` error of one run (`ed_point`): `n_skip` and `N_rebin` of the run's `&VAR_errors`, then the binning analysis of
  `binned()` (the largest error over the block size `N_rebin` and the block sizes 1, 2, 4, ... that leave at least 10
  blocks). This is not exactly `testsuite/test_vs_ed/analysis.py`: py_alf skips and rebins the same way but then takes
  a plain jackknife, so with Start's `n_skip = 1`, `N_rebin = 1` its error is close to the plain jackknife. The binning analysis gives the larger error on autocorrelated bins (self-test: 2x). This method is kept for now; one
  method for all statistical tests is chosen in luisthremer/ALF#203.

## Machine gate (spec luisthremer/ALF#82, ticket #86)

One command per machine: build with a chosen compiler and mode, run the full ctest with the exact tests, write one
result file per test and one verdict. It is the `build --ctest` part of this gate plus the per-test files; there is one
gate, not two.

```
python3 testsuite/Release.tests/release_gate.py machine --src . --work W --results R --compiler GNU --mode noMPI [--gpu host] [--stab STAB3] [--debug] [--ed] [--lowrank-full] [--jobs 4] [--label L] [--setup CMD]
```

- `--compiler` and `--mode` are MACHINE and MODE of `configure.sh` (`GNU`, `Intel`, `IntelLLVM`, `PGI`, ...; `noMPI`,
  `MPI`, `Tempering`); `--gpu` is its `GPU=` (default `host`; `none` for a plain CPU build), `--stab` its STAB. The
  label defaults to `compiler-mode[-stab]-gpu<GPU>` in lower case, the build goes to `W/build-<label>`.
- `R/tests/<test>.json`, one per ctest test: `test`, `status` (`passed`, `failed`, `skipped`, `not run`), `passed`,
  `seconds`, `seeds` (the `seeds*` files in the test's working directory after the run: up to 8 numbers as the list, a
  longer seed table as `count`, `first` 8 numbers and `sha256`; `{}` if it has none),
  and `label`, `machine`, `compiler`, `mode`, `stab`, `gpu`, `config`, `commit`, `gate_sha`, `planted`, `date`.
- `R/verdict.json`: `passed`, `summary`, `tests`, `failed`, `skipped`, `not_run`, the build and ctest summaries and the
  same run fields. `R/build-<label>.json` and `R/ctest-<label>.json` are the gate results `report` reads.
- Exit status 0 only if the build passed, the ctest check of the gate passed (all exact tests present and passed) and
  every test file says `passed`. A skipped or not-run test is listed as such and makes the verdict fail.
- `R/tests/` is rewritten on every run: one results folder per configuration.
- The commit is `GATE_COMMIT` of the source tree (written by `pack`) or `git rev-parse HEAD` of `--src`.
- MPI modes (ticket #91): `MPI`, `Tempering` and `PP` run the same full ctest with the exact tests. The exact tests start
  ALF under `mpiexec` (CMake `find_package(MPI)`): MPI with one process, Tempering with two processes at the same
  parameters (`mpi_per_parameter_set = 1`, exchange steps of Start on), PP with one process and `Temp_0/parameters`
  (`Exact.tests/exact_lib.py`). ifx with Intel MPI: `--compiler IntelLLVM` (`ALF_FC="mpiifort -fc=ifx"`; the testsuite
  splits it into compiler and flags). Only HDF5 builds refuse the exact tests.
- Every verdict (`not_local` in `verdict.json`, and the output) lists the pipeline configurations the gate cannot
  reproduce on our machines (`NOT_LOCAL`: classic ifort, PGI 24.9 and 21.3, HDF5 builds); only GitHub builds them.

### On a GPU machine (ticket #90)

- `--gpu-lock FILE`: the lock shared by everyone using the GPU (`flock FILE` in shell scripts). The machine gate takes
  it without waiting and holds it for the whole run (build, ctest, device checks). If another run holds it, or a
  compute process is on the GPU (nvidia-smi; on Intel and AMD the processes with `/dev/dri/renderD*` open, which
  without root are only this user's), the run stops before the build with exit status 3 and a line
  `REFUSED <label> (<host>): <cause>; nothing was built or run`.
- A device build (`--gpu nvidia`, `intel`, `amd`) is configured with `REPLAY` (production build that reads the replay
  switch), so the ctest `gpu-replay` runs instead of printing "skipped"; `gpu-state-e2e` (end-to-end) and
  `coverage-matrix` are in the ctest of a GPU build.
- A device build also gets a CPU reference build (ticket #96): the same source, compiler, mode and STAB, configured
  without `GPU=` and without `REPLAY` (no device code), in `W/build-<label>-cpuref`, result `build-<label>-cpuref.json`.
  A planted source patch goes into both builds (the same source).
- After the ctest the device checks run on the built ALF.out and get their own test files: `device-coverage` (the
  `coverage` part: 7 models, Ltau 1 and 0, coverage_strict) and, for each model of `--stats-models` (default `Hubbard`;
  `none` for none), one device measurement with fresh seeds compared (`compare`) twice: `device-stats-<model>` against
  the CPU reference build (`measure --cpu`, label `<label>-cpuref`; result `stats <label>/<model>`) and
  `device-hostpath-<model>` against the host path of the same binary (`gpu_disable = .true.`, `measure --host-path`;
  result `stats-hostpath`). The independent reference sees what both paths of the device build share: the planted
  `gpu-build` (Hubbard U x 1.1 only under `-DALF_GPU`) fails `device-stats-Hubbard` and passes `device-hostpath-Hubbard`.
  The 7 models of the release gate take hours on the A30 (Z2_Matter alone 2.6 h, KNOWN_ISSUES RG9).
- Planted source patches of the check `stats` (`device-update`, `gpu-build`) are accepted by `machine --plant`; the
  `device-stats` result is then marked planted (evidence for the report), the `device-hostpath` result is not.

```
python3 testsuite/Release.tests/release_gate.py pack --out alf.tar.gz
python3 testsuite/Release.tests/release_gate.py remote --tar alf.tar.gz --hosts HOSTS.json --try nividia,maksim --results R -- --jobs 4
```

`remote` runs the machine gate on another machine over ssh (every call under `timeout`): for each host of `--try` in
turn it copies the packed tree into a new folder `<base>/gate-<date>-<pid>`, starts the gate there detached (nohup)
with the host's `lock`, `setup` and `args` from the hosts file plus the options after `--`, polls for the exit status,
fetches `results/` and `gate.log` into `R/<host>/` and removes the folder (one checkout and one build per run, nothing
left behind). A host that refuses (exit 3) hands over to the next one; `R/remote.json` lists every try with its message.
The hosts file of our machines is `docs/ai/readability/gate_hosts.json`.
CPU entries (ticket #91) name their machine with `ssh` and have no `lock`: `melmac` (GNU, Open MPI), `melmac-ifx` (ifx,
Intel MPI), `intel-gnu` (GNU, Open MPI), `intel-ifx` (ifx 2026.2, Intel MPI); the mode goes after `--`, e.g.
`remote --tar alf.tar.gz --hosts docs/ai/readability/gate_hosts.json --try melmac --results R -- --mode Tempering --jobs 8`
(melmac: at most 48 cores over all runs, look at the load first).

### Tests outside the ctest (ticket #97)

Four groups of tests run in no ctest. The machine gate runs them after the ctest when an option asks for them; each
gets its own test file and counts in the verdict like a ctest test.

| option | test file | what runs | where it fits |
|---|---|---|---|
| `--debug` | (the ctest) | DEBUG build (`configure.sh ... DEBUG`, label `...-debug-...`): the debug-only tests (fault injection, self-tests, `ALF_GPU_*` switches) are registered and run, on a device build on the device | every machine; on `nividia`, `maksim`, `intel` the debug-only GPU tests run on the GPU |
| `--debug --gpu host` | `gate-planted-44` | `GPU.tests/planted_44.py` in the build tree: each planted edit of `gpu_measure_mod.F90` must fail its `53-gpu-obs` case, the clean file must pass them all | GPU=host (the script needs the host build of the device measurement) |
| `--stab S` (noMPI) | `gate-compare-stab` | a second build of the same tree with the default stabilisation (`make lib program`, folder `build-<label>-stabref`), then `Lowrank.tests/compare_stab.py`: every serial scenario of `test_branch_parameters.json`, same seeds, observables within 1e-8 relative. `HMC_1` is left out (`STAB_CHAOTIC`: an HMC trajectory amplifies round-off, one accept flips the chain; KNOWN_ISSUES T97-1) | serial builds; S = STAB1, STAB2, STAB3, LOG |
| `--ed` | `gate-ed` | `test_vs_ed` (`ed` part): on a CPU build (`--gpu none` or `host`) every test of `test_specs.yaml` (finite T, projector, the three MALA tests) with `--scope cpu`, the 25 runs `--jobs` at a time; on a device build the device scope, one run at a time | CPU: about 1 h of one core per test, so a machine with cores (`melmac --jobs 24`); devices: does not fit (20 h of one GPU, KNOWN_ISSUES RG3) |
| `--lowrank-full` | (the ctest) | `Lowrank.tests/add_test_models.sh` on the build tree (test-only Hamiltonians `Hubbard_Mixed`, `LR_Jz_Test`, `LR_Wide_Test`) and `-DALF_LOWRANK_FULL_TESTS=ON`: the ctest `lowrank-compare-schemes-full` (every scenario, also those of the test models; about 30 min) | any machine |

The vendor-library tests `55-cuda-linalg`, `55-cuda-linalg-mixed` and `56-cuda-order` are in the ctest of every
GPU=nvidia noMPI build (A30, RTX 4060). The HIP tests (`linalg-hip-*`, `kernel-table-hipsolver`) are registered only
for GPU=amd: AMD is out of scope, they run nowhere.

Gate runs that cover them (one per line; `remote` with `docs/ai/readability/gate_hosts.json`):

```
machine --compiler GNU --mode noMPI --gpu host --debug --jobs 4                 # MacBook: debug-only tests, planted_44
machine --compiler GNU --mode noMPI --gpu host --stab STAB3 --jobs 4            # and STAB1, STAB2, LOG: compare_stab
remote --try melmac --results R -- --mode noMPI --ed --lowrank-full --jobs 24  # ED (CPU scope), full scheme comparison
remote --try maksim,nividia --results R -- --debug --stats-models none        # debug-only GPU tests on a CUDA device
remote --try intel --results R -- --debug --stats-models none                 # the same on the B580
```

`pipeline.py submit --gate-args "--debug"` passes such options to the machine gate of a pull request.

## Pipeline manager (ticket #88): submit, check

`pipeline.py` runs the machine gate for a pull request and writes the result into the PR text. A PR is merged only
when `check` passes.

```
python3 testsuite/Release.tests/pipeline.py submit --pr N [--compiler GNU --mode noMPI --gpu host --jobs 4]   # queue it
python3 testsuite/Release.tests/pipeline.py run [--once]     # worker on the machine (owner's side): runs the queue
python3 testsuite/Release.tests/pipeline.py check --pr N     # merge check: exit 0, or REFUSED and exit 1
```

- `submit` queues the PR's current head commit (read with `gh`), in a local clone (`--repo-dir`, default `.`).
- `run` exports that commit (`git archive` + `GATE_COMMIT`), runs `release_gate.py machine` on it under the lock of the
  request's GPU, and puts one result block per configuration into the PR text (VERDICT line, counts, failed tests, a
  table of the per-test result files); a new run of the same configuration replaces its block. Two requests for the
  same GPU run one after the other, also with several workers; `--gpu host` builds share one lock, so a laptop
  runs one gate at a time. On a shared GPU machine pass `--lock <the machine's GPU lock file>`.
- `check` refuses a PR without a result block for its head commit, with a block only for another commit, or with a
  failing block. A new push therefore needs a new `submit`.
- Failure rule (ticket #89): a failed test is investigated and fixed. Only a run whose failures are all statistical
  tests (`STATISTICAL` in `pipeline.py`: `exact-enum-*`, `exact-hmc-*`, `exact-mala-*`, the Exact.tests that take `$ALF_TEST_SEED`, checked by `pipeline_selftest.py`; nothing skipped or not run) is
  rerun, with fresh seeds (`$ALF_TEST_SEED`, read by `Exact.tests/exact_lib.py`; the first run uses the Start seeds),
  up to 4 runs. Each attempt keeps its folder `runs/<id>/attempt-<k>/` (result files, gate and ctest log), and the
  result block lists every attempt with its seeds. A pass after a failure gives a PASS block that still lists the
  failed attempts (look at them). After the fourth failed run the manager opens a GitHub issue (what was seen, seeds,
  attempts, ctest output of the failed tests) and the block says FAIL with the issue link: `check` refuses the merge.
  Any other failure is never rerun.
- Queue folder: `$ALF_PIPELINE_DIR` (default `~/.alf-pipeline`); GitHub CLI: `$ALF_PIPELINE_GH` (default `gh`).
- Self-test with a stub `gh` and a stub gate (also a planted statistical failure), plus one run of the real gate on a stand-in tree: `pipeline_selftest.py`
  (ctest `pipeline-selftest`).

## Running

```
python3 testsuite/Release.tests/release_gate.py pack --out alf.tar.gz        # on the release branch, clean tree
# on each machine: unpack into SRC, then (examples)
python3 SRC/testsuite/Release.tests/release_gate.py build --src SRC --work W --results R --label a30 \
    --config "PGI noMPI GPU=nvidia NO-INTERACTIVE" --setup ". <nvhpc env> && export ALF_GPU_CC=cc80" --ctest --gpu-lock <lock>
python3 .../release_gate.py coverage --src SRC --work W --results R --label a30 --exe W/build-a30/Prog/ALF.out --gpu-lock <lock>
python3 .../release_gate.py measure  --src SRC --work W --results R --label a30 --model Hubbard --exe ... --gpu-lock <lock>
python3 .../release_gate.py measure  --src SRC --work W --results R --label gnu-cpu-a30 --model Hubbard --exe ... --cpu
python3 .../release_gate.py compare  --gpu R/measure-a30-Hubbard.json.m --cpu R/measure-gnu-cpu-a30-Hubbard.json.m --results R
# (a rerun of measure writes R/<id>.json.m: compare the files of the same attempt)
python3 .../release_gate.py ed       --src SRC --work W --results R --label a30 --exe ... --gpu-lock <lock>
python3 .../release_gate.py clean    --tree <checkout of the release branch> --label branch --results R
python3 .../release_gate.py investigate --results R --attempt <id of a failed attempt> --note "..."
python3 .../release_gate.py report R_all/ --out GATE_REPORT.md
```

`--exe` must be `Prog/ALF.out` of a tree the `build` part made (`W/build-<label>`), else the report refuses the result.
The CPU measurements use the `gnu-cpu` build (`--exe W/build-gnu-cpu/Prog/ALF.out --label gnu-cpu-a30`).

MPI and STAB variants: build with the variant's configure line (label `a30-mpi`, `a30-stab3`, `a30-log`), then
`measure --model Hubbard --label a30-mpi --mpiexec "mpiexec -n 2"` and `compare` against the CPU measurement of that GPU (`gnu-cpu-a30`).

Planted defects (`--plant ID`, the result is marked and counts only as evidence): `syntax` and `cpu-weight` (source
patches, `build`), `no-exact` and `skip-test` (`build --ctest` or `machine`), `global-moves` (`coverage`), `host-backend` (`coverage` with a GPU=host
build), `shift-coupling` and `stale-seeds` (`measure`), `device-update` (source patch of the device local update,
`build`, then `measure` with that build, or `machine`), `gpu-build` (source patch, `machine` on a device machine:
seen by `device-stats-Hubbard` only), `nompi-binary` (`build --label <gpu>-mpi --config "<the MPI line>" --plant
nompi-binary`: the gate builds it noMPI; then `measure --label <gpu>-mpi --mpiexec "mpirun -n 2" --plant nompi-binary`
with that build and `compare`: "info reports 1 MPI processes, the launcher started 2"), `ed-shift-U` (`ed`),
`process-file` (`clean`).

Self-test of the statistics, the spec reader, the decision and the `machine` command (on a stand-in source tree): `release_gate_selftest.py` (ctest `release-gate-selftest`).

Release cleanup script `release_tools/warp_release.py` (not part of a release export): self-test with planted cases
`release_tools/test_warp_release.py` (ctest `warp-release-selftest`); before the release cut also run it with `--tree`
(cleans an export of the tree, then `check` and this gate's `clean` check must pass on it).

## Finite numbers and strict data files

- `compare_means` fails when a mean, a covariance, T2 or p is not a finite number (NaN or Inf never pass).
- The data readers (`read_scal`, `read_latt`) raise `BadData` for any token that is not a finite number (NaN, Infinity,
  overflow stars `****`, `0.1-100`, text), for a bin that is cut short, and when the number of bins is not `NBin` of the
  run. A run whose data file is unreadable has no statistics and fails the comparison; in the `ed` part it fails the test.
  Before 2026-12-11 such a token was dropped without notice and the next column was read as the value.
- Self-test cases: `compare: NaN ...`, `data: ...` and `ed: ...` in `release_gate_selftest.py`. The ED error (`ed_point`,
  see "Statistics") is the same review (KNOWN_ISSUES RG16).

