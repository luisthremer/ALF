# Prog/montecarlo/sweep

One sweep over the imaginary time.

- `qmc_sweep_mod.F90`: Sweep_up and Sweep_down of a walker group, the group plans and the sweep set-up.
- `qmc_group_mod.F90`: the walker groups (`walker_group_t`: walkers and group context): `Groups_build`, and the brackets `Group_begin` / `Group_end` of a slot call for a whole group.
- `slice_update_mod.F90`: the update step of a slice (propagation of G and local updates, `Wrap_slice`).
- `slice_stabilise_mod.F90`: the stabilisation steps for a group of any width (start of a sweep, recomputation at `Stab_nt`).
- `weight_phase_mod.F90`: the phase of the weight from the determinant phases (`Assemble_phase`) and the end of a stabilisation step: precision guard and phase (`Finish_phase`).
- `stack_rebuild_mod.F90`: the UDV stack from scratch and the Green function and phase on slice 0 that follow from it, and the host variants of the stack operations of the slot langevin_forces.
- `slice_measure_mod.F90`: the equal-time measurement step of a slice (`Measure_slice`).
- `tau_walk_mod.F90`: the time-displaced walks of the sweep (`Tau_p_group`, `Tau_m_group`).
- `measure_schedule_mod.F90`: the measurement schedule of a run as data: for each walk of a sweep how often it runs, which slices it measures at equal time and whether it is time displaced. Built once per run (`Measure_schedule_build`), read by the sweep, `qmc_driver_mod` and `restart_set_mod`.
- `group_schedule_mod.F90`: the order in which the walker groups advance, in turn or at the same time (`Schedule_groups`).
- `visit_mod.F90`: the visit order of the vertices of a slice and the proposals.
- `shell_trace_mod.F90`: trace of the slot calls of a sweep, for the structure tests.
