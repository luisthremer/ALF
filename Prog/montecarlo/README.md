# Prog/montecarlo

The Monte Carlo run. Sub-folders hold one step each; this folder holds what they share.

- `qmc_driver_mod.F90`: Tempering exchange, global moves, Langevin, HMC and global MALA steps of a run, each for a walker group (the Monte Carlo driver).
- `qmc_hooks_mod.F90`: The calls of main.F90 that depend on the build or a debug switch (`Engine_begin`, `Engine_end`, `Flush_diagnostics`); no `#if` here.
- `device_path_mod.F90`: Program variant device path (`ALF_GPU`, ADR 0007): offers the variants of the device engine, sets up and releases the device state of the walker groups, fetches the device observables at the end of a bin; the timers of the shell trace.
- `tempering/`: The tempering exchange step and the other TEMPERING / PARALLEL_PARAMS code of the Monte Carlo part (see its README).
- `qmc_walker_mod.F90`: State, samplers, stream, diagnostics and workspaces of one walker, UDV layout, owner checks and field views (walker groups: `sweep/qmc_group_mod.F90`).
- `control_mod.F90`: Run statistics (acceptance, precision of G, phase checks) used by sweep, updates, stabilisation, time-displaced and global moves; hence at this level.
- `device/`: The device engine: the numerics of every sweep step for a walker group, as variants of the slots (GPU builds, see its README).
