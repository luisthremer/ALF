# common

Code every other library folder may use. Uses nothing from `linalg/` or `accelerate/`.

- `runtime_error_mod.F90`: `Terminate_on_error`, `ERROR_*` codes, `alf_exit`.
- `precdef_mod.F90`: precision kinds.
- `philox_mod.F90`: host Philox4x32-10 blocks and a bounded raw-word iterator.
- `random_wrap_mod.F90`: per-walker random streams, versioned state, prepared decisions and Analysis wrappers.
- `natural_constants_mod.F90`: physical and mathematical constants.
- `walker_report_mod.F90`: per-walker control statistics, replay and trace events.
- `field_state_mod.F90`: Auxiliary field storage and operations shared by models and slots.
