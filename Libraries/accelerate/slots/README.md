# accelerate/slots

The slots of the algorithm steps (ADR 0001): the interface through which the algorithm in `Prog/` reaches the hardware.
One module per slot; `accelerate_mod` re-exports them. How to add a slot or a variant: `docs/ai/readability/notes/slots.md`.

| File | Content |
|---|---|
| `accel_slot_mod.F90` | the variant list of a slot (`accel_variants_t`: names, status, on device, the chosen one; default = first device variant, else first) |
| `slot_propagate_mod.F90` | slot `propagate_slice`: G of a walker group through the hopping of one time slice (`Propagate_slice`, `Propagate_slice_add/_declare/_pick/_on_device`) |
| `slot_local_update_mod.F90` | slot `local_update` (acceleration key `Sequential_scheme`): the local update of one vertex for a walker group (`Local_wrap`, `Local_ratio`, `Local_accept`, `Local_flush`, `Local_update_add/_declare/_pick/_on_device`) |
