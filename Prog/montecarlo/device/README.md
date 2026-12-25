# Prog/montecarlo/device

The device engine (GPU builds). It offers one variant for every slot of the sweep, generic OpenMP target code without a vendor library. The shell calls the slots and does not know a device: the Green functions of a group are one mapped array, `group%ctx%G`.

- `dev_kernels_mod.F90`: Target kernels on explicit-shape arguments, no state.
- `dev_group_mod.F90`: Tables of the model (hopping and vertex factors) and the state of one walker group on the device; mapping and copies.
- `dev_stack_mod.F90`: UDV stack of a group, Green functions, determinants, time-displaced solve.
