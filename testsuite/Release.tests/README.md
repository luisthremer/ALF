# Release gate (ALF Warp)

`release_gate.py` writes the one report that decides a Warp release tag (spec luisthremer/ALF#49, "Testing Decisions";
ticket #59). The tag follows only a green report. The gate runs on the release branch; its parts run on the machine that
has the build, each part writes one result file (JSON), and `report` reads them all.

## What the report requires

| check | labels | passes when |
|---|---|---|
| `build` | `gnu-cpu`, `intel-cpu`, `max1550`, `a30` | `configure.sh <config>` and `make lib program` succeed, `Prog/ALF.out` exists |
| `ctest` | the same four | the full ctest with `ALF_EXACT_TESTS=ON`: no test failed or not run, every exact test (free fermions, enumeration, fixed configuration, global move, their controls) present and passed |
| `coverage` | `max1550`, `a30` | each of the 7 supported models, Ltau 1 and 0, `coverage_strict = .true.`, `Sequential_scheme = "auto"`: exit 0, a device backend in the DEVICE COVERAGE box, no `HOST VARIANT` entry, line `Host variants: 0` |
| `stats` | `<gpu>/<model>` for the 7 models, `<gpu>-mpi/Hubbard`, `<gpu>-stab3/Hubbard`, `<gpu>-log/Hubbard` | GPU run against a CPU run (GNU build), same parameters, fresh seeds on both sides: Hotelling T² of the four means, p ≥ 0.0027 (two-sided 3 sigma) |
| `ed` | `max1550`, `a30` | `test_vs_ed` tests in device scope: energy extrapolated in dtau², within `max_delta` and `max_sigma` of exact diagonalisation (criteria of `testsuite/test_vs_ed/analysis.py`) |
| `clean` | `branch` | no development-process file on the branch |

All non-planted results must come from one commit (`GATE_COMMIT` written by `pack`), and every planted defect of
`PLANTS` must have been seen failing its check with the same version of the gate (sha256 of `release_gate.py`). A change
of the gate script therefore needs the planted-defect runs again.

What the report refuses even when a result says passed:
- options that are not the pre-registered ones (`REGISTERED`): `--cmake-args`, `--ctest-args` (e.g. `-E 54-fuzz`),
  `measure --nbin/--skip/--rebin`, `ed --nbin-scale/--only/--allow-host`; a ctest that ran fewer tests than `ctest -N`
  lists or fewer than `CTEST_MIN` of its build; statistics with other parameters than the gate's for the model;
- a run that does not fit its label: `--exe` must be `Prog/ALF.out` of a tree the `build` part made
  (`GATE_BUILD.json`: label, configure line, commit, plant), of the same commit and label (`ed` may use the `-mpi`
  build of its GPU); the build part checks that the configure line fits the label (MPI, STAB3, LOG); every run records
  `--mpiexec`, the number of processes it starts and what the binary writes into `info` (`Number of mpi-processes`,
  `STAB3 is defined`, `LOG is defined`), and the two must agree: an `-mpi` label needs at least 2 processes;
- a data file with a token that is not a finite number (NaN, Infinity, `****`), a cut file or a number of bins other
  than `NBin`; a mean, covariance, T² or p that is not finite;
- a host run (`coverage`, `stats`, `ed` need the device backend).

## After a red

Every result is a new file with a unique name (an attempt); nothing is overwritten and the report lists every attempt
of every required label. A failed or refused attempt keeps its label red, also when a later attempt passes, until its
investigation is logged:
`release_gate.py investigate --results R --attempt <id> --note "<what was found, with the evidence>"`. The label is green
again only with an investigation for each failed attempt and a passing attempt (fresh seeds). A statistical failure is
investigated (replicas, the CPU reference, the bins), never re-run until green; the note and every attempt stay in the
report for the reviewer.

## Statistics

- Quantities per model: energy (`Ener_scal`; Spin_Peierls `Pot_scal`, Z2_Matter `Flux_scal`), density correlation
  (`Den_eq`; Spin_Peierls has none: `Dimer_eq`), spin correlation (`SpinZ_eq`), time-displaced spin correlation
  (`SpinZ_tau` at tau = beta/2). Lattice files: trace over orbitals at the momentum of largest |kx| + |ky|, chosen by
  this rule and never from the data.
- Means are sign-weighted ratios (sum O s / sum s, per file). First 4 bins dropped (warm-up), jackknife over blocks of 4
  bins; the error of each quantity is the largest over block sizes 1, 2, 4, ... with at least 10 blocks, so
  autocorrelation that the block size does not resolve is not hidden.
- Comparison: means and covariances only, never bins of one run against bins of another. Quantities without variance in
  both runs must agree to 1e-10 relative. Quantities that are linear combinations of others (density and spin correlation
  of an SU(2) model) are dropped from T² (pivoted Cholesky of the correlation matrix) and listed. T² uses the F
  correction for the estimated covariance; per-quantity z values are reported.
- Statistics per model: 40 sweeps x 44 bins, more where the planted coupling shift was not seen otherwise (LRC,
  Spin_Peierls, Z2_Matter: `STATS_EDITS`). The coupling of Spin_Peierls is J = (Jx, Jy); the plant shifts both.
- A failed statistical check is investigated, never re-run until green (see "After a red").
- False alarms: each comparison passes a correct build with probability 1 - 0.0027. The report has 20 comparisons
  (7 models and 3 variants on 2 GPUs), so a correct release is red by chance with probability
  1 - (1 - 0.0027)^20 = 5.3 % (5.8 % with the two `ed` checks at 3 sigma). Such a red is investigated like any other.
- The settings were chosen after looking at data: `Ham_omega0 = 1` for Spin_Peierls and the larger NSweep / NBin of
  Spin_Peierls and Z2_Matter (`STATS_EDITS`) were chosen after the planted-shift runs and the null calibration, on CPU
  runs only (no GPU data), so that the plant is seen (CPU plant pairs p <= 4e-6 and <= 3.5e-7) and null pairs pass.
- Null calibration (two CPU runs with fresh seeds, gate settings): 42 pairs, smallest p 0.0146, none below 0.0027
  (PR of #59).
- `ed` errors as `testsuite/test_vs_ed/analysis.py` (py_alf): `n_skip` and `N_rebin` of the run's `&VAR_errors`, then the
  binning analysis above.

## Running

```
python3 testsuite/Release.tests/release_gate.py pack --out alf.tar.gz        # on the release branch, clean tree
# on each machine: unpack into SRC, then (examples)
python3 SRC/testsuite/Release.tests/release_gate.py build --src SRC --work W --results R --label a30 \
    --config "PGI noMPI GPU=nvidia NO-INTERACTIVE" --setup ". <nvhpc env> && export ALF_GPU_CC=cc80" --ctest --gpu-lock <lock>
python3 .../release_gate.py coverage --src SRC --work W --results R --label a30 --exe W/build-a30/Prog/ALF.out --gpu-lock <lock>
python3 .../release_gate.py measure  --src SRC --work W --results R --label a30 --model Hubbard --exe ... --gpu-lock <lock>
python3 .../release_gate.py measure  --src SRC --work W --results R --label gnu-cpu --model Hubbard --exe ... --cpu
python3 .../release_gate.py compare  --gpu R/measure-a30-Hubbard-<id>.json.m --cpu R/measure-gnu-cpu-Hubbard-<id>.json.m --results R
python3 .../release_gate.py ed       --src SRC --work W --results R --label a30 --exe ... --gpu-lock <lock>
python3 .../release_gate.py clean    --tree <checkout of the release branch> --label branch --results R
python3 .../release_gate.py report R_all/ --out GATE_REPORT.md
```

MPI and STAB variants: build with the variant's configure line (label `a30-mpi`, `a30-stab3`, `a30-log`), then
`measure --model Hubbard --label a30-mpi --mpiexec "mpiexec -n 2"` and `compare` against the default CPU measurement.

Planted defects (`--plant ID`, the result is marked and counts only as evidence): `syntax` and `cpu-weight` (source
patches, `build`), `no-exact` (`build --ctest`), `global-moves` (`coverage`), `host-backend` (`build --label <gpu>
--config "... GPU=host" --plant host-backend`, then `coverage` with that build), `shift-coupling` and `stale-seeds`
(`measure`), `device-update` (source patch of the device local update, `build`, then `measure` with that build),
`nompi-binary` (`build --label <gpu>-mpi --plant nompi-binary` with the MPI configure line: the gate builds it noMPI;
then `measure --label <gpu>-mpi --mpiexec "mpirun -n 2"` with that build), `ed-shift-U` (`ed`), `process-file` (`clean`).

Self-test of the statistics, the spec reader and the decision: `release_gate_selftest.py` (ctest `release-gate-selftest`).
