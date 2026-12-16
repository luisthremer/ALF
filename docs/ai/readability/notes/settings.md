# Settings tracer bullet (ticket #15, branch cm/dev/readability-15) - notes for #17 and #18

## What exists
- `Libraries/accelerate/config/accel_config_mod.F90`: `Accel_declare_slot(slot, default_variant)`,
  `Accel_declare_variant(slot, variant, ACCEL_STABLE|ACCEL_EXPERIMENTAL)`, `Accel_declare_int(slot, variant, name, default,
  lo, hi)` (several variants may declare the same setting; default/range must agree), `Accel_read_file`, `Accel_load(text,
  source)`, `Accel_check()`, `Accel_get_str(slot)` (chosen variant, lower case), `Accel_get_int(name)`,
  `Accel_write_info(unit)` (GPU INFO box). `Accel_get_*` before `Accel_check` stops (programming error).
  Built-in key `allow_experimental` (logical). Only integer settings so far: add `Accel_declare_real/_log` +
  getters when #18 needs them (and teach `testsuite/Build.tests/check_accel_settings.py` the new declare names:
  it takes the LAST string literal of `Accel_declare_<type>(...)` as the name, the first for `_slot`).
- File format: `&ACCEL` ... `/`, one `name = value` per line, `!` comments, trailing comma ok, names case-insensitive,
  quotes stripped. Not a real Fortran namelist read (declarations are dynamic).
- `Accel_file` in `&VAR_QMC` (default ""), path relative to the folder of the parameters file (Temp_<g>/ with
  PARALLEL_PARAMS). Root of the parameter set reads it, MPI_BCAST of the text in `read_and_broadcast_QMC_var_and_ham_name`,
  every rank `Accel_load`s.
- `Setup_accel` (qmc_setup_mod) = all `*_declare_settings` calls + `Accel_check`; called by `QMC_init` right after the
  parameters. #18: add each slot's declare routine there. Unit tests that run `Setup_update_schemes` must call
  `Setup_accel()` first (GPU.tests 50-54 do).
- Box written at the end of `Write_info_parameters`. Device info today: backend label (#if ALF_LA_*) + OpenMP device
  count/default; vendor device name/memory not yet (needs the accelerate interface).

## Tests
- `testsuite/Accel.tests/accel_startup.py` (ctest `accel-startup`, not in TEMPERING builds; MPI builds via mpiexec -n 1):
  table `CASES` (name, VAR_QMC line, accel text, stop/run, regex). Add #17's debug-namelist cases here. It also runs
  every `Scripts_and_Parameters_files/Accel_*` machine file.
- `accel-config-*` (Fortran, test slot with an experimental variant), `accel-settings-read` (CI check, also in the
  workflow job report_use_only).
- Harnesses that need a scheme write an `accel` file: `gpu_e2e.prepare` (keys in `ACCEL_KEYS` go to the file; replay
  copies it into Temp_<k>/), `compare_schemes.with_scheme` (comment marker + `write_accel` in `prepare`; `accel` is
  in `IGNORED`), `exact_lib.run_alf`, `fuzz_inputs.p()`. For #18: extend `ACCEL_KEYS` in those helpers when env
  switches used by tests become file keys.

## Pitfall
- A key set twice in `&VAR_QMC` is legal Fortran: the later one wins silently. The Start files now have
  `Accel_file = ""`; a script that adds `Accel_file = "accel"` must REPLACE that line, not insert another (cost me one
  S1 round).

## Inventory
`docs/archive/reports/readability/ENV_INVENTORY.md`: every env read with target P/A/D/X; the four open ones classified.
