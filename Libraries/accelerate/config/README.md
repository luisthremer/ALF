# accelerate/config

How a run is computed (ADR 0004): the acceleration settings, their declarations and the start-up checks.

| File | Content |
|---|---|
| `accel_config_mod.F90` | declarations (`Accel_declare_slot/_variant/_int`), the acceleration-file reader (`Accel_read_file`, `Accel_load`), the start-up checks (`Accel_check`), the values (`Accel_get_str/_int`), the GPU INFO box (`Accel_write_info`) |

## The acceleration file

Named in `parameters` by `Accel_file` in `&VAR_QMC` (relative to the folder of that parameters file; `""` = built-in
defaults, shown as "untuned"). Namelist style, one `name = value` per line:

```
&ACCEL
Sequential_scheme = "submatrix"   ! the slot "local update": standard, delayed, submatrix, auto
N_delay           = 64            ! used by delayed, submatrix, auto: >= 1 fixed, 0 automatic, -1 timed
/
```

Ready-made files per machine (machine files) sit next to the job scripts in `Scripts_and_Parameters_files/`
(`Accel_<machine>`). The run stops at start-up on an unknown name, a value of the wrong type or out of range, a
setting the chosen variant does not use, a name set twice, and an experimental variant without
`allow_experimental = .true.`. Tests: `testsuite/Accel.tests/` (ctest `accel-startup`, `accel-config-*`).

## Adding a setting

Declare it next to the variant's code (see `Lowrank_declare_settings` in
`Prog/montecarlo/update/local/lowrank_update_mod.F90`), call that routine from `Setup_accel`
(`Prog/init/qmc_setup_mod.F90`), and read it with `Accel_get_*('<name>')`. CI fails if a declared setting is read by no
`Accel_get_*` (`testsuite/Build.tests/check_accel_settings.py`). A new variant that is not yet tested against the host
is declared `ACCEL_EXPERIMENTAL`.

## Environment variables

This folder is the only place that may read environment variables (design principle 21). Today's reads are still
spread over the code; the inventory with the target of each is
[`docs/ai/readability/ENV_INVENTORY.md`](../../../docs/ai/readability/ENV_INVENTORY.md).
