# common

Code every other library folder may use. Uses nothing from `linalg/` or `accelerate/`.

- `runtime_error_mod.F90`: `Terminate_on_error`, `ERROR_*` codes, `alf_exit`.
- `precdef_mod.F90`: precision kinds.
- `philox_mod.F90`: host Philox4x32-10 blocks and a bounded raw-word iterator.
- `random_wrap_mod.F90`: per-walker random streams, versioned state, prepared decisions and Analysis wrappers.
- `restart_schema_mod.F90`: staged v2 walker records, extent checks and restart inventory validation.
- `natural_constants_mod.F90`: physical and mathematical constants.
- `walker_report_mod.F90`: per-walker control statistics, replay and trace events.
- `field_state_mod.F90`: Auxiliary field storage and operations shared by models and slots.
- `identity_text_mod.F90`: canonical key and value lines of the model identity (#373).
- `vertex_rules_mod.F90`, `vertex_rules.inc`: the rules of a local update (weight, decision, phase), written once for host and device.
