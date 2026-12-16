# AGENTS.md: rules for working on ALF

The one instruction file for AI agents (Codex reads it directly, Claude Code through `.claude/CLAUDE.md`) and a short
guide for people. It holds current rules only: no status, no history. Details are in the linked files; read the one
your task needs, not all of them.

**Integration branch:** `Code-modularity-GPU-luis` on the fork `luisthremer/ALF`.

## Never

- Never push to `ALF-QMC/ALF` (upstream). Check `git remote get-url --push <remote>` before a push.
- Never merge the integration branch into another line of development. A work branch starts from it, may merge its
  tip in to stay current, and merges back into it.
- Never delete or move a file that also exists on `master` of `ALF-QMC/ALF` without the maintainer's OK for that file
  (the fork's `master` mirrors it: `git cat-file -e <fork remote>/master:<path>`).
- Never edit a decision record in `docs/adr/`; a changed decision is a new record. Never delete a row of
  `docs/KNOWN_ISSUES.md`.
- Never add a documentation file or a status file. Put the text into an existing file (list in
  `testsuite/Build.tests/check_ai_docs.py`, checked by CI); replace an outdated rule instead of adding one next to it.

## Read what you need

| You need | Read |
|---|---|
| How work is organised: issues, handoff, long jobs, several agents, branches, commits, bug classes | [`docs/ai/WORKFLOW.md`](docs/ai/WORKFLOW.md) |
| The full table of what goes where | [`docs/ai/WHERE.md`](docs/ai/WHERE.md) |
| The design and its rules; why the code looks like this | [`docs/ai/DESIGN.md`](docs/ai/DESIGN.md), [`docs/adr/`](docs/adr/) |
| What ALF is, the folders, which module does what, call graph | [`docs/ai/CODEMAP.md`](docs/ai/CODEMAP.md) |
| Slots, device variants, backends, device memory | [`docs/ai/codemap/accelerate.md`](docs/ai/codemap/accelerate.md) |
| Build options, tests, CI jobs, the "bitwise identical" check | [`docs/ai/codemap/build.md`](docs/ai/codemap/build.md) |
| The words (use them as defined) | [`docs/GLOSSARY.md`](docs/GLOSSARY.md) |
| Known bugs and limits: read before stabilisation, the Green function, large systems, the device path | [`docs/KNOWN_ISSUES.md`](docs/KNOWN_ISSUES.md) |
| How code is written (every rule with its check) | [`docs/CODING_CONVENTIONS.md`](docs/CODING_CONVENTIONS.md) |
| Trying a speed-up (a new slot variant); ideas for speed | [`docs/ai/EXPERIMENT_PROTOCOL.md`](docs/ai/EXPERIMENT_PROTOCOL.md), [`docs/ai/OPTIMIZATION.md`](docs/ai/OPTIMIZATION.md) |

## Before you change anything

- New to the code: read `docs/ai/CODEMAP.md` and part 1 of `docs/ai/DESIGN.md` once.
- Find the file through the README of its folder (`Prog/`, `Libraries/`: one line per file); `grep -rn "subroutine <Name>"`
  finds a routine.
- Read the decision record that covers the area and the `KNOWN_ISSUES` rows that name it.
- Use the glossary words: "host variant", not "fallback" or "CPU path"; "walker", not "chain"; "slot" and "variant".
- Work test-first: write the test and see it fail before the change. Expected values come from an independent source
  (exact result, analytic limit, the host variant), never from the code under test.
- Work that outlives one session lives in an issue and a branch, with a handoff comment (`docs/ai/WORKFLOW.md`).

## Where things go (short; full table in `docs/ai/WHERE.md`)

| Kind of code | Place |
|---|---|
| The Monte Carlo loop | `Prog/main.F90`: calls only, no logic, no new state, no `#if` (guarded calls go through `Prog/montecarlo/qmc_hooks_mod.F90`) |
| A run-time parameter (what is simulated) | `Prog/init/QMC_runtime_var_mod.F90` and `Prog/init/default_parameters_generic.py` |
| A speed setting (how it is computed) | declared next to its variant (`Accel_declare_*`), read with `Accel_get_*`; never a `&VAR_QMC` key or an environment variable |
| A debug switch | `Libraries/accelerate/config/debug_config_mod.F90` and `Scripts_and_Parameters_files/Debug_default` |
| A model | `Prog/Hamiltonians/Hamiltonian_<Name>_smod.F90` and a line in `Prog/Hamiltonians.list`; model state is written only by Hamiltonian submodules |
| A device variant | next to the host code of its slot; vendor code only in `Libraries/accelerate/backends/<technology>/` |
| Device arrays and copies | `Libraries/accelerate/device_memory_mod.F90`; never `!$omp target update` or `enter/exit data` in `Prog/` |
| BLAS/LAPACK, MPI, HDF5 | `linalg_mod` (`la_z*`), `comm_mod`, `io_adapter_mod`; add a wrapper there if one is missing |
| A new source file | the role folder, the file name in `SRCS` of `Prog/Makefile` or `Libraries/Modules/Makefile`, one line in the folder's README |
| A test | `testsuite/<Area>.tests/`, registered in its CMake file; it builds in every STAB, LOG and MPI variant |
| A user-visible, incompatible change or a critical bug | `CHANGELOG.md` |

## Code rules (checked by CI or review)

1. Every `USE` in `Prog/` outside `Prog/Hamiltonians/` has an `ONLY:` list (exceptions: `mpi`, `hdf5`, `h5lt`, `alf_hdf5`).
2. No implicit `SAVE`: never initialise a local variable in its declaration.
3. No `STOP` or `ERROR STOP`: `Terminate_on_error(ERROR_*, __FILE__, __LINE__)`.
4. BLAS/LAPACK only through `linalg_mod`, MPI only through `comm_mod`, HDF5 only through `io_adapter_mod`.
5. No vendor, machine or model name in general code; `#if` only in the module its class allows (ADR 0007), none in
   `main.F90`.
6. Do not change interfaces of existing routines, the Hamiltonians, input files or output unless that is the task. A
   refactor leaves results bitwise identical; a new feature leaves the default path bitwise identical.
7. Keep the style of the file you edit (Fortran 2008, free form, `Implicit none`, `Kind=Kind(0.d0)`); new code follows
   `docs/CODING_CONVENTIONS.md`.
8. A Doxygen header (`!> @brief`, `!> @details`) and the licence header (`tools/license_header.py add <file>`) on every
   new module; a Doxygen header on every new public routine.

## Checks before you say "done"

```bash
source configure.sh GNU noMPI NO-INTERACTIVE && make -j8 all
mkdir -p testsuite/tests && cd testsuite/tests && cmake .. && make -j8 && ctest -j6      # same shell as configure.sh
```

- Repeat with `MPI` (and `Tempering`, `PP` when MPI code changed), with `STAB3` and `LOG` when stabilisation changed, and
  with `GPU=host` (`OMP_NUM_THREADS=1`) when the device path changed. A `DEBUG` build runs the fault and replay tests.
  `make clean` when you switch options.
- From the repository root: `tools/lint_new_code.sh`, and `python3 testsuite/Build.tests/check_<name>.py .` for
  `ai_docs`, `library_layers`, `accel_settings`, `env_reads`, `device_memory`, `target_reduction`, `target_collapse`,
  `gpu_model_free`, `vendor_names`.
- A host change: output bit for bit the same as before (procedure in `docs/ai/codemap/build.md` §2). A device change:
  the variant against the host variant, and the replay test on a real device.
- Report what you ran, with numbers, and what you did not run. A failed statistical check is investigated, not re-run
  until it passes.

## Agent skills

- The set-up of both tools, the shared skills and the prompts: [`.agents/README.md`](.agents/README.md).
- Issue tracker: GitHub Issues on `luisthremer/ALF` with `gh` (`docs/agents/issue-tracker.md`); triage labels
  (`docs/agents/triage-labels.md`); domain documents are `docs/GLOSSARY.md` and `docs/adr/` (`docs/agents/domain.md`).
