# Prog/montecarlo/update/local

Local, site-by-site updates of the fields.

- `upgrade_mod.F90`: The Metropolis update of one vertex (Upgrade2: ratio, random number, decision, phase,
  accept), written once. It calls the slot local_update (`Libraries/accelerate/slots/slot_local_update_mod.F90`,
  acceleration key `Sequential_scheme`). The variant standard (the rank-r update on the explicit G) is in this file.
- `lowrank_update_mod.F90`: The variants delayed, submatrix and auto of the slot (pending low-rank updates of G),
  offered by `Lowrank_declare_settings`.
- `gpu_update_mod.F90`: Device variants of the slot `local_update` (`standard`, `delayed`, `submatrix`, `auto` on the device-resident G; ticket #23), plus the optional op `Local_pass` (vertex blocks). The host variants are `standard_host`, ... in a GPU build.
- `gpu_lowrank_mod.F90`: Delayed and submatrix local updates on the device (used by gpu_update_mod).
- `gpu_vxblock_mod.F90`: Device vertex blocks for models with non-diagonal vertices; the kernel is `alf_vxb_body.h`, wrapped by every backend.
