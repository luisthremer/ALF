# Prog/montecarlo/device

The device engine (GPU builds). It offers one variant for every slot of the sweep, generic OpenMP target code without a vendor library. The shell calls the slots and does not know a device: the Green functions of a group are one mapped array, `group%ctx%G`.

- `dev_kernels_mod.F90`: Target kernels on explicit-shape arguments, no state.
- `dev_hop_mod.F90`, `dev_hop.inc`, `dev_hop_line.inc`, `dev_hop_kernel.inc`: The hopping as a short list of passes over whole matrices: joined checkerboard factors, or modes, blocks, modes for a hopping with a translation, found from the matrix.
- `dev_group_mod.F90`: Tables of the model (hopping and vertex factors) and the state of one walker group on the device; mapping and copies.
- `dev_stack_mod.F90`: UDV stack of a group, Green functions, determinants, time-displaced solve.
- `dev_tile_mod.F90`: The block update of a slice: runs of commuting vertices, panels of at most 64 sites, the pending low-rank update. The decisions are made on the device or, with the same tile, on the host for models whose action or flavour rule needs their own procedures.
- `dev_tile_kernels_mod.F90`, `dev_tile.inc`, `dev_chain.inc`: Kernels of the block update; the algebra on a tile is written once for host and device.
- `dev_update_mod.F90`: Device variants of the slots of the local update and of the hopping, vertex by vertex on the explicit G for global tau moves and MALA, and the forces of the continuous updates.
- `dev_tau_mod.F90`: Device variant of the time-displaced pass.
- `dev_measure_mod.F90`: Device variant of the measurement: symmetric half step, flavour reconstruction, observables, and their copy to the host once per bin.
- `dev_obs_plan_mod.F90`: What the measurements of a model consist of: the recorded calls of the `Predefined_Obs` helpers, checked, and their tables.
- `dev_obs_kernels_mod.F90`: Kernels of the observables and of the flavour reconstruction, one launch per group.
- `dev_engine_mod.F90`: Start and end of the engine, the variants it offers, the coverage box and the time by stage in the info file.

A model whose measurement reads the Green function outside the helpers is evaluated on the host with the Green functions of the group copied once per measured slice; the coverage box names the reason.
