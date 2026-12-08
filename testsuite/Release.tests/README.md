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
- A failed statistical check is investigated, never re-run until green.
- Null calibration (two CPU runs with fresh seeds, gate settings): see the PR of #59 for the p-values.

## Running

```
python3 testsuite/Release.tests/release_gate.py pack --out alf.tar.gz        # on the release branch, clean tree
# on each machine: unpack into SRC, then (examples)
python3 SRC/testsuite/Release.tests/release_gate.py build --src SRC --work W --results R --label a30 \
    --config "PGI noMPI GPU=nvidia NO-INTERACTIVE" --setup ". <nvhpc env> && export ALF_GPU_CC=cc80" --ctest --gpu-lock <lock>
python3 .../release_gate.py coverage --src SRC --work W --results R --label a30 --exe W/build-a30/Prog/ALF.out --gpu-lock <lock>
python3 .../release_gate.py measure  --src SRC --work W --results R --label a30 --model Hubbard --exe ... --gpu-lock <lock>
python3 .../release_gate.py measure  --src SRC --work W --results R --label gnu-cpu --model Hubbard --exe ... --cpu
python3 .../release_gate.py compare  --gpu R/measure-a30-Hubbard.json.m --cpu R/measure-gnu-cpu-Hubbard.json.m --results R
python3 .../release_gate.py ed       --src SRC --work W --results R --label a30 --exe ... --gpu-lock <lock>
python3 .../release_gate.py clean    --tree <checkout of the release branch> --label branch --results R
python3 .../release_gate.py report R_all/ --out GATE_REPORT.md
```

MPI and STAB variants: build with the variant's configure line (label `a30-mpi`, `a30-stab3`, `a30-log`), then
`measure --model Hubbard --label a30-mpi --mpiexec "mpiexec -n 2"` and `compare` against the default CPU measurement.

Planted defects (`--plant ID`, the result is marked and counts only as evidence): `syntax` and `cpu-weight` (source
patches, `build`), `no-exact` (`build --ctest`), `global-moves` (`coverage`), `host-backend` (`coverage` with a GPU=host
build), `shift-coupling` and `stale-seeds` (`measure`), `device-update` (source patch of the device local update,
`build`, then `measure` with that build), `ed-shift-U` (`ed`), `process-file` (`clean`).

Self-test of the statistics, the spec reader and the decision: `release_gate_selftest.py` (ctest `release-gate-selftest`).
