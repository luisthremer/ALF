# Prog/montecarlo

The Monte Carlo run. Sub-folders hold one step each; this folder holds what they share.

- `qmc_driver_mod.F90`: Tempering exchange, global moves, Langevin, HMC and global MALA steps of a run, each for a walker group (the Monte Carlo driver).
- `slot_walker_sync_mod.F90`: Slot `walker_sync`: the synchronisation points around a host-only step (tempering exchange, global moves), the host sweeps of MALA and the points of the sweep before a host reader of G; host variant = no copies.
- `qmc_hooks_mod.F90`: One-line `Device_*` wrappers for the calls main.F90 used to guard with `#if` (no `#if` left here).
- `device_path_mod.F90`: Program variant device path (`ALF_GPU`, ADR 0007): offers the device variants of the slots, sets up and releases the device state, loads and stores per-walker device slots, flushes device observables; does nothing without a device path.
- `tempering/`: The tempering exchange step and the other TEMPERING / PARALLEL_PARAMS code of the Monte Carlo part (see its README).
- `qmc_walker_mod.F90`: State, samplers, stream, diagnostics and workspaces of one walker, UDV layout, owner checks and field views (walker groups: `sweep/qmc_group_mod.F90`).
- `control_mod.F90`: Run statistics (acceptance, precision of G, phase checks) used by sweep, updates, stabilisation, time-displaced and global moves; hence at this level.
- `gpu_execution_mod.F90` checks the resident schedule, hands each walker to its mapped range and reconciles work, widths and transfers with the setup plan.
- `gpu_state_mod.F90`: Device-resident copy of the data of a run (device mirror of the model and walkers, the device path on/off decision). The device arrays are declared, mapped and copied by `Libraries/accelerate/device_memory_mod.F90` (ticket #21).
- `device/`: The device engine: the numerics of every sweep step for a walker group, as variants of the slots (GPU builds, see its README).
