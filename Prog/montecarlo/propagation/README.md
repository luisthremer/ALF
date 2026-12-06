# Prog/montecarlo/propagation

Moving the Green function from one time slice to the next, including the hopping part.

- `Wrapgr_mod.F90`: WRAPGRUP and WRAPGRDO: wrap G over a slice and call the local update on each vertex.
- `wrapul_mod.F90`: Propagates the stack of UDV states to the left (from the right) with stabilisation.
- `wrapur_mod.F90`: Propagates the stack of UDV states to the right with stabilisation.
- `Hop_mod.F90`: Exponential of the hopping matrix and products of it with a matrix (the hopping wrap); host variant of the slot `propagate_slice`.
  Also `Propagate_slice_noop`: experimental example variant of the slot (calls the host variant), the worked example of `docs/ai/EXPERIMENT_PROTOCOL.md`; covered by S3 (`58-slot-propagate`) and S4 (`accel-startup`).
- `gpu_wrap_mod.F90`: Device variant `openmp_offload` of the slot `propagate_slice` and the device hopping and vertex wraps used by the other device variants.
