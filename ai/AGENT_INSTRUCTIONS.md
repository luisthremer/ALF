# Instructions for an AI assistant changing ALF

Read [`README.md`](README.md) and [`DESIGN.md`](DESIGN.md) first. Use the words of [`GLOSSARY.md`](../GLOSSARY.md): say
"host variant", not "fallback" or "CPU path"; "walker", not "chain"; "slot" and "variant" as defined there.

## Before you change anything

- Find the file through the README of its folder; `grep -n "subroutine <Name>"` finds a routine.
- Read the decision record in `docs/adr/` that covers the area, and the entries of `KNOWN_ISSUES.md` that name it.
- Work test-first: write the test that fails before the change. Expected values come from an independent source (exact
  result, analytic limit, the host variant), never from the code under test.

## Where things go

| Kind of code | Place |
|---|---|
| The Monte Carlo loop | `Prog/main.F90`: calls only, no logic, no new state, no `#if` (guarded calls go through `Prog/montecarlo/qmc_hooks_mod.F90`) |
| A run-time parameter (what is simulated) | `Prog/init/QMC_runtime_var_mod.F90` (namelist, default, broadcast, getter) and `Prog/init/default_parameters_generic.py` |
| A speed setting (how it is computed) | declared next to its variant (`Accel_declare_*`), read with `Accel_get_*`; never a `&VAR_QMC` key or an environment variable |
| A debug switch | `Libraries/accelerate/config/debug_config_mod.F90` and `Scripts_and_Parameters_files/Debug_default`; read by `DEBUG` builds only |
| A model | `Prog/Hamiltonians/Hamiltonian_<Name>_smod.F90` (copy `Hamiltonian_##NAME##_smod.F90`) and a line in `Prog/Hamiltonians.list`; model state is written only by Hamiltonian submodules |
| A device variant | next to the host code of its slot; vendor code only in `Libraries/accelerate/backends/<technology>/` |
| Device arrays and copies | `Libraries/accelerate/device_memory_mod.F90` (`Dev_map_*`, `Sync_to_device`, `Sync_to_host`); never `!$omp target update` or `enter/exit data` in `Prog/` |
| BLAS/LAPACK, MPI, HDF5 | `linalg_mod` (`la_z*`), `comm_mod`, `io_adapter_mod`; add a wrapper there if one is missing |
| A new source file | the role folder, the file name in `SRCS` of `Prog/Makefile` or `Libraries/Modules/Makefile`, one line in the folder's README |
| A test | `testsuite/<Area>.tests/`, registered in its `CMakeLists.txt`; it must build in every STAB, LOG and MPI variant |
| A known bug or limit | `KNOWN_ISSUES.md`: an index row and, if needed, a section; a fixed entry keeps its row with the fix |

## Code rules (checked by CI or review)

1. Fortran 2008, free form, `Implicit none`, `Kind=Kind(0.d0)`; keep the style of the file.
2. Every `USE` in `Prog/` outside `Prog/Hamiltonians/` has an `ONLY:` list.
3. No initialisation of a local variable in its declaration (implicit `SAVE`); use an assignment.
4. No `STOP` or `ERROR STOP`: `Terminate_on_error(ERROR_*, __FILE__, __LINE__)`.
5. No vendor, machine or model name in general code; no `#if` outside the classes of ADR 0007.
6. Do not change interfaces, input files or output files unless that is the task. A refactor leaves results bitwise
   identical; a new feature leaves the default path bitwise identical.
7. A Doxygen header (`!> @brief`, `!> @details`) on every new module and public routine.

## Checks before you say "done"

```bash
source configure.sh GNU noMPI NO-INTERACTIVE && make -j8 all
cmake -S testsuite -B testsuite/tests && cmake --build testsuite/tests -j8 && ctest --test-dir testsuite/tests -j6
```

- Repeat with `MPI` (and `Tempering` or `PP` when MPI code changed), with `STAB3` and `LOG` when stabilisation changed,
  and with `GPU=host` (`OMP_NUM_THREADS=1`) when device code changed; a `DEBUG` build runs the fault and replay tests.
- Run the structure checks from the repository root: `python3 testsuite/Build.tests/check_<name>.py .` for
  `library_layers`, `accel_settings`, `env_reads`, `device_memory`, `gpu_model_free`, `vendor_names`.
- Host change: compare the output of a `Scripts_and_Parameters_files/Start` run before and after, bit for bit (same
  compiler and flags; the info file differs only in times and the git block).
- Device change: the replay test on a real device, and the variant against the host variant.
- Report what you ran with its numbers, and what you did not run. A failed statistical check is investigated, not re-run
  until it passes.
