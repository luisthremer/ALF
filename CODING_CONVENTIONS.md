# Coding conventions for Fortran (ALF Warp)

Derived from the Fortitude 0.10.1 run (luisthremer/ALF#210, rationale in #228). Three tiers.
Upstream ALF-QMC code is not reformatted: in an old file keep that file's style.

## Tier 1 - required for new and changed code (correctness)
- `implicit none` in every module and procedure (preferred: `implicit none (type, external)`).
- `intent(in/out/inout)` on every dummy argument (exception: `bind(C)` GPU interfaces).
- Assumed-shape `a(:)`, not assumed-size `a(*)`.
- `use mod, only: x`; `use, intrinsic :: iso_fortran_env`.
- Modules `private` by default, explicit `public`.
- `select case` always with `case default`.
- Pointers initialised `=> null()`.
- `stat=` / `iostat=` checked (with `errmsg=` for `allocate`).
- `open(newunit=u, action=...)`, no fixed unit numbers; `output_unit` instead of units 5/6.
- Named loops for `exit`/`cycle` in nested loops.
- No new mutable module variables, no shadowed names.
- Named kind parameters (`dp`), not `real(8)` / `1.0_8`.

## Tier 2 - when touching the code anyway (modernisation)
- `==`, `<` instead of `.eq.`, `.lt.`; `[1,2]` instead of `(/1,2/)`.
- `end subroutine name`; `::` in declarations.
- No `save` in modules; `use mpi_f08`.

## Tier 3 - not required (style)
`1.d0` -> `1.0_dp`, indentation, keyword case, line length, spacing, quotes, trailing whitespace.
Too many arguments / too complex routines are design hints only.

## What CI enforces
Only a subset of tier 1, with Fortitude 0.10.1 (pinned), configured in `fortitude.toml`:
`E001` (syntax error), `C001` (implicit typing), `C101` (pointer without `=> null()`), `C181` (unchecked `stat`),
`C011` (`select case` without `case default`), `C061` (missing `intent`).
The job `lint_fortitude` in `.github/workflows/tests.yml` runs `release_tools/lint_new_code.sh`: for every changed or
added `*.F90` under `Prog/` and `Libraries/` it counts hits per rule at HEAD and at the merge-base with
`origin/Code-modularity-GPU-luis`, and fails only if HEAD has more hits than the base. Legacy hits never fail.
Style rules and tiers 2 and 3 are not enforced.

Run it locally (`pip install fortitude-lint==0.10.1`): `release_tools/lint_new_code.sh [BASE_REF]`. Without Fortitude it
prints a message and exits 0.

Known gap: Fortitude cannot parse a bare `Operator` in `use ..., only: Operator` and some cpp-split statements, so
about 15 files are only partly checked (a syntax error hides all other hits of that file; a new syntax error counts as a new E001 hit).

## File headers
Every new source file under `Prog/`, `Libraries/`, `Analysis/` starts with the ALF copyright and GPL notice
(Fortran: the full notice of `Prog/main.F90`; other languages: one line), with the year the file was written:
`Copyright (C) <year> The ALF project`. Existing headers keep their years. `tools/license_header.py add <file>` writes the
header; CI (`license_headers`) checks new files. Third-party code keeps its own notice (LAPACK in
`Libraries/linalg/qrref/`, see `LICENSES/`).

