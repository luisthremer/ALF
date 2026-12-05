# The Monte Carlo algorithm is written once; hardware is reached through slots

Today the GPU line restates the CPU algorithm (WRAPGRUP, CGR, CGR2_2, TAU_M, lowrank updates, observables) in
`gpu_*_mod.F90` and reaches it through three different seams (`#ifdef ALF_GPU` branches, procedure pointers, a
parallel gpu-only world). We decided on three layers: the algorithm exists once in `Prog/` and calls slots at the
granularity of one algorithm step; the slots' variants live in per-technology backends under
`Libraries/accelerate/`; every speed setting lives in one acceleration file. The host is a backend like the others
and is the reference. A fused kernel may only fuse inside one slot; if fusing across slots pays off, the slot
boundary is moved instead. Slot boundaries follow the research in `docs/ai/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md`
(libraries for $O(N^3)$ work, fused kernels for the $O(N^2)$ glue).

## Considered Options

- Each CPU routine branches into its GPU twin (`if (gpu) ... else ...`): keeps two copies of every algorithm.
- Separate GPU code paths (today): same duplication, plus model-specific special cases.

## Consequences

- The GPU code may know about a model only what the CPU engine knows (`Op_V`, `Op_T`, fields, the `ham_base`
  bindings); no model names or `Obs_eq` layouts.
- Every host<->device copy happens at a named synchronisation point, and bytes moved per sweep are counted and
  printed in the info file.
