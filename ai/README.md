# AI guide to ALF

This directory is for an AI assistant (and a human in a hurry) working on ALF. It is short on purpose: read all three
files before you change code.

| File | What it holds |
|---|---|
| `README.md` (this file) | what ALF and ALF Warp are, the map of the repository, how to build and test |
| [`DESIGN.md`](DESIGN.md) | the design choices: layers, slots and variants, settings, correctness rules, device coverage |
| [`AGENT_INSTRUCTIONS.md`](AGENT_INSTRUCTIONS.md) | the rules for changing code: where things go, code rules, checks before "done" |

Next to this directory: [`GLOSSARY.md`](../GLOSSARY.md) (the words; use them as defined there), [`docs/adr/`](../docs/adr/)
(one file per design decision, with the reasons), [`KNOWN_ISSUES.md`](../KNOWN_ISSUES.md) (known bugs and limits; read
it before you touch stabilisation, the Green function computation, large systems or the device path) and the user
documentation in `Documentation/` (LaTeX; `sampling.tex` names the file of each Monte Carlo step).

## What ALF is

ALF (Algorithms for Lattice Fermions) is an auxiliary-field quantum Monte Carlo code for lattice fermion models, written in
Fortran 2008. A run reads `parameters` (what is simulated: model, lattice, couplings, statistics) and writes observables in
bins; `Analysis/` turns bins into means and errors.

**ALF Warp** is the GPU release of ALF: the same algorithm, with every algorithm step behind a slot whose variant can run
on a GPU. For the seven supported models (Hubbard, Hubbard_Plain_Vanilla, Kondo, tV, Spin_Peierls, Z2_Matter, LRC), at
finite temperature with sequential updates and Ltau 0 or 1, every algorithm step and observable runs on the device. The
projector code, Langevin/HMC, global updates and tempering run partly on the host (see `KNOWN_ISSUES.md`).

## Map of the repository

| Path | Contents |
|---|---|
| `Prog/main.F90` | the whole Monte Carlo loop (bins, sweeps), calls only |
| `Prog/init/` | start and end of a run, set-up, run-time parameters (`&VAR_QMC`) |
| `Prog/montecarlo/` | walker state, sweeps, propagation, local updates, stabilisation, time-displaced step, tempering, the device path |
| `Prog/model/`, `Prog/Hamiltonians/` | model state, operators, predefined lattices, hoppings and observables (`Prog/model/predefined_obs/`); the models (`Hamiltonian_<Name>_smod.F90`, list in `Prog/Hamiltonians.list`) |
| `Prog/observables/` | the measurement step, host and device |
| `Prog/debug/` | traces, profiling, replay of accept/reject decisions |
| `Libraries/common`, `parallel`, `io`, `lattice`, `linalg` | helpers, MPI (`comm_mod`), HDF5 (`io_adapter_mod`), lattices, BLAS/LAPACK (`linalg_mod`) |
| `Libraries/accelerate/` | slots, device memory, kernel table, settings (`config/`), backends per technology (`backends/<technology>/`) |
| `Analysis/` | error analysis (`jackknife/`) and analytic continuation (`maxent/`) |
| `testsuite/` | unit, structure, exact and GPU tests (CMake/ctest) |
| `Scripts_and_Parameters_files/` | example inputs (`Start/`), job scripts and machine files (`Accel_<machine>`), `Debug_default` |

Every folder under `Prog/` and `Libraries/` has a README with one line per file: look there first to find a file.

## Build and test

```bash
source configure.sh GNU noMPI NO-INTERACTIVE      # MACHINE [MPI|noMPI|Tempering|PP] [STAB1|STAB2|STAB3|LOG] [HDF5] [GPU=...] [DEBUG|REPLAY]
make -j8 all                                       # programs in build/bin/; Prog/ALF.out and Analysis/*.out link there
cmake -S testsuite -B testsuite/tests && cmake --build testsuite/tests -j8
ctest --test-dir testsuite/tests -j6 --output-on-failure
```

- `configure.sh` must be sourced. `make clean` when you switch options (objects carry the macros).
- `GPU=none` (default) is the CPU code. `GPU=host` builds the device path with OpenMP offload running on the host: use it to
  test device code without a GPU (`OMP_NUM_THREADS=1`). `GPU=intel` (OpenMP offload + SYCL/oneMKL), `GPU=nvidia` (OpenMP
  offload + CUDA libraries) and `GPU=amd` (HIP; compiled, not tested) build for real devices.
- `DEBUG` reads the debug namelist (fault injection, self-tests, traces, replay) and says so in red; `REPLAY` is a
  production build that reads only the replay key of it. Other builds stop on a debug namelist.
- A run: copy `Scripts_and_Parameters_files/Start/` into a directory and run `Prog/ALF.out` there. How a run is computed
  (update scheme, variants, device settings) goes into the acceleration file named by `Accel_file` in `&VAR_QMC`; machine
  files are ready-made acceleration files.
