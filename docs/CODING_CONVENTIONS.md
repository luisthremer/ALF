# Coding conventions

How code in ALF is written. This is the one place for these rules: `AGENTS.md` repeats the short list that agents
need in context, `docs/ai/DESIGN.md` holds the design rules (what goes where and why), `docs/ai/WHERE.md` the placement
table. Each rule below has a reason and says how it is checked: a CI job of `.github/workflows/tests.yml`, a ctest, or
"review" (by someone who did not write the change, `docs/ai/WORKFLOW.md` section 4).

**Scope.** The rules hold for new code and for the lines a change touches. Existing code, and files that also exist
on `ALF-QMC/ALF` `master`, are not reformatted: a mass edit makes every merge with upstream harder and hides the real
change in the diff. In an old file keep that file's style (indentation, case, `1.d0`).

## Tier 1: required (correctness)

| # | Rule | Reason | Check |
|---|---|---|---|
| 1 | `implicit none` in every module and program. Not `implicit none (type, external)`: that is Fortran 2018, and the builds use `-std=f2008`. | A typo becomes a compile error, not a new variable. | Fortitude C001 (`lint_fortitude`) |
| 2 | `intent(in)`, `intent(out)` or `intent(inout)` on every dummy argument. Exception: `bind(C)` interfaces to device kernels (listed in `tools/fortitude.toml`). | The compiler catches writes to inputs; the reader sees the data flow. | Fortitude C061 |
| 3 | `select case` always has `case default`; an impossible value calls `Terminate_on_error`. | An unknown option fails loudly instead of doing nothing. | Fortitude C011 |
| 4 | Pointer components of a derived type are initialised `=> null()`. | `associated()` on an undefined pointer is undefined. | Fortitude C101 |
| 5 | A `stat=`, `iostat=` or `cmdstat=` that is requested is checked; add `errmsg=` / `iomsg=` for the message. | A failed allocation or read must not run on. | Fortitude C181; `errmsg=` review |
| 6 | No implicit `SAVE`: never initialise a local variable in its declaration; use `parameter` or an assignment. | The value is silently kept between calls. | `report_save_state` (whole tree) |
| 7 | No `STOP` or `ERROR STOP`; call `Terminate_on_error(ERROR_*, __FILE__, __LINE__)`. | MPI runs end cleanly, with an error code and the place. | `lint_stopcommands` (not in `Analysis/`, `testsuite/`) |
| 8 | Every `USE` has an `ONLY:` list (exceptions: `mpi`, `hdf5`, `h5lt`, `alf_hdf5`); intrinsic modules as `use, intrinsic :: iso_fortran_env, only: ...`. | The reader sees where a name comes from; no name clashes. | `report_use_only` in `Prog/` outside `Prog/Hamiltonians/`; elsewhere review |
| 9 | Real kinds as `Kind=Kind(0.d0)` or a named constant (`dp`); never a literal kind (`real(8)`, `1.0_8`, `complex*16`). | Literal kinds are not portable between compilers. | review |
| 10 | Assumed-shape dummy arrays `a(:)`, not assumed-size `a(*)`; exception: interfaces to C and to BLAS/LAPACK. | The shape is passed and can be checked (`-fcheck=bounds`); `size()` works. | review |
| 11 | A new module is `private` by default and lists its `public` names. | The interface of a module is visible in one place. | review |
| 12 | Files are opened with `open(newunit=u, ..., action=...)`; standard output is `output_unit`, errors go to `error_unit`. | Fixed unit numbers collide between modules. | review |
| 13 | Nested loops that use `exit` or `cycle` are named. | It is clear which loop is left. | review |
| 14 | No new module variable for data that may differ per walker: reach it through the walker (DESIGN rule 17). Module work arrays are allocated once, not per call. No local name shadows a module name. | Walker groups and device residency require explicit ownership. | `check_walker_ownership.py` and review |
| 15 | BLAS/LAPACK only through `linalg_mod` (`la_z*`), MPI only through `comm_mod`, HDF5 only through `io_adapter_mod`; add a wrapper there if one is missing. | One place to change a backend or a library. | `report_use_only` (direct BLAS calls), ctest `platform-blocks`, `check_library_layers.py` |
| 16 | No vendor, machine or model name and no technology `#if` outside `Libraries/accelerate/backends/`; `#if` only in the module its class allows (ADR 0007), none in `main.F90`. | The algorithm stays one source for every machine (DESIGN rules 7, 14, 15). | `check_vendor_names.py`, `check_gpu_model_free.py`, ctests `platform-blocks`, `variant-blocks`, `main-calls-only` |
| 17 | Device arrays and host/device copies only through `device_memory_mod.F90`. | Copies are named and counted (DESIGN rule 16). | `check_device_memory.py`, `check_target_reduction.py`, `check_target_collapse.py` |
| 18 | A speed setting is declared next to its variant (`Accel_declare_*`); no environment variable is read. | One acceleration file says how a run is computed (DESIGN rules 19-21). | `check_accel_settings.py`, `check_env_reads.py` |

For rule 14, `check_walker_ownership.py` scans free-form source in `Prog/` and `Libraries/`. It flags
retired interfaces, persistent walker types, direct pointer aliases to walker data and persistent
indices into walker arrays. It recognises `SAVE`, initialised locals, `THREADPRIVATE` and simple
`USE, ONLY` renames. Component declarations in owner types and shared parameters are valid.
Review indirect data flow, preprocessing, target lifetimes, view order and device completion by
hand. The [group guide](ai/readability/notes/walker-groups.md) lists the shared resources.

## Tier 2: when the line is touched anyway (modernisation)

`==`, `<` instead of `.eq.`, `.lt.`; `[1, 2]` instead of `(/1, 2/)`; `end subroutine <name>`; `::` in every
declaration; no `save` statement at module level (module variables are saved anyway); in `Libraries/parallel/`
`use mpi_f08` instead of `use mpi` when that file is reworked. Reason: easier to read, results unchanged. Check: review.

## Tier 3: not required (style)

Indentation, keyword case, line length, spacing, quotes, trailing whitespace, `1.d0` versus `1.0_dp`. There is no
formatter; do not reformat lines you do not change. Many arguments or a long routine are a hint to split, not a rule.
Check: none.

## Documentation, headers, tests

- Every new module and every new public routine has a Doxygen header (`!> @brief`, `!> @details`). Reason: the
  reference manual is generated from it (`tools/doxygen/Doxyfile`). Check: review.
- Every new source file under `Prog/`, `Libraries/`, `Analysis/` starts with the ALF copyright and GPL notice
  (Fortran: the full notice of `Prog/main.F90`; other languages: one line), with the year the file was written:
  `Copyright (C) <year> The ALF project`. Existing headers keep their years; third-party code keeps its own notice
  (LAPACK in `Libraries/linalg/qrref/`, see `LICENSES/`). `tools/license_header.py add <file>` writes it. Check:
  `license_headers` (new files only).
- Every new routine with logic gets a test in `testsuite/<Area>.tests/`, written first, with the expected value from an
  independent source; it builds in every STAB, LOG and MPI variant. Check: review; the CI matrix builds the variants.
- A comment says why, not what; a workaround names the compiler and its version. Check: review.

## Other languages

Python (scripts and tests), shell, C/C++/CUDA/HIP/SYCL kernels and the CI workflows have no enforced style: keep the
style of the file. Kernels sit only under `Libraries/accelerate/backends/<technology>/` (`check_vendor_names.py`,
`check_library_layers.py`). A check script in `testsuite/Build.tests/` comes with a `*_test.py` that shows it fails on
a planted violation. Check: review.

## How the lint works

`lint_fortitude` runs `tools/lint_new_code.sh` with Fortitude 0.10.1 (pinned) and the rule set of
`tools/fortitude.toml`: rules 1-5 above plus E001 (syntax error). For every changed or added `*.F90` under `Prog/` and
`Libraries/` it counts the hits per rule at `HEAD` and at the merge-base with the integration branch, and fails only
if `HEAD` has more. Legacy hits never fail. Locally: `pip install fortitude-lint==0.10.1`, then
`tools/lint_new_code.sh [BASE_REF]`; without Fortitude it prints a message and exits 0.

An exception to a lint rule is an entry in `[check.per-file-ignores]` of `tools/fortitude.toml` with a comment that
gives the reason. Check: review.

Known gaps:
- Fortitude stops at the first syntax error of a file. It reads `Operator` in `use ..., only: Operator` as a keyword,
  so 12 files under `Prog/model/` and `Prog/montecarlo/` are checked only up to that line (a new syntax error still
  counts as a new E001 hit).
- A new file has no base, so code moved from an old file into a new one brings its legacy hits along as new hits.
  Fix them in the move, or say in the review why not.
- `testsuite/` and `Analysis/` are not linted; `Prog/Hamiltonians/` is outside the `ONLY:` check.
