# Spike: remaining steps to the Hubbard bin in one go (throwaway, nothing is merged)

BASE = 887c794cabee6e816fe012b00a0d6864cb4e71f9 (origin tip b425eb63, already with #541, plus #539, #555, #554, #549, #548).
Started 2026-12-25 16:48. Merge conflicts: `qmc_sweep_mod` (Prepare_group: tip's call kept, Sweep_group_plan gone),
`Wrapgr_mod` (#554's file, the four Coverage_untraced calls of #548 put into it), two list files (both sides).

## Guesses, one line each
- S11: `device_memory_gb` lowers the backend's own number; without a query and without the setting one `omp_target_alloc` of the planned total decides.
- S11: the 80 % margin applies to a reported or set size, not to the trial allocation (the trial is the planned total itself).
- S11: GPU=offload loses its limits `walkers` and `philox` although neither has run on a card yet.
