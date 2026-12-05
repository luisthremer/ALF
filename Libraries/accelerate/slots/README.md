# accelerate/slots

The slots of the algorithm steps (ADR 0001): the interface through which the algorithm in `Prog/` reaches the hardware.
One module per slot; `accelerate_mod` re-exports them. How to add a slot or a variant: `docs/ai/readability/notes/slots.md`.

| File | Content |
|---|---|
| `accel_slot_mod.F90` | the variant list of a slot (`accel_variants_t`: names, status, on device, the chosen one; default = first device variant, else first) |
| `slot_propagate_mod.F90` | slot `propagate_slice`: G of a walker group through the hopping of one time slice (`Propagate_slice`, `Propagate_slice_add/_declare/_pick/_on_device`) |
| `slot_measure_mod.F90` | slot `measure`: equal-time and time-displaced measurements of a walker group on one slice (`Measure_eq`, `Measure_tau`, `Measure_add/_declare/_pick/_on_device`) |
| `slot_local_update_mod.F90` | slot `local_update` (acceleration key `Sequential_scheme`): the local update of one vertex for a walker group (`Local_wrap`, `Local_ratio`, `Local_accept`, `Local_flush`, the optional `Local_pass` (whole slice on the device), `Local_gstore_host`, `Local_update_add/_declare/_pick/_on_device`) |

The stabilisation slot is not here: its arguments are Prog types (walker, UDV states); it lives with its dispatcher in
`Prog/montecarlo/stabilisation/stabilisation_mod.F90` (ticket #24). For the same reason the slots `langevin_forces`
(`Prog/montecarlo/update/continuous/slot_forces_mod.F90`) and `walker_sync` (`Prog/montecarlo/slot_walker_sync_mod.F90`)
live in Prog (ticket #29).
