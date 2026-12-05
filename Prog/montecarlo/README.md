# Prog/montecarlo

The Monte Carlo run. Sub-folders hold one step each; this folder holds what they share.

- `qmc_driver_mod.F90`: Langevin, HMC and global MALA steps of a run (the Monte Carlo driver).
- `slot_walker_sync_mod.F90`: Slot `walker_sync`: the synchronisation points around a host-only step (tempering exchange, global moves); host variant = no copies.
- `qmc_hooks_mod.F90`: One-line `Device_*` wrappers for the calls main.F90 used to guard with `#if`; empty unless built with a GPU. Dissolves into the GPU adapter (ADR 0007).
- `tempering/`: The tempering exchange step and the other TEMPERING / PARALLEL_PARAMS code of the Monte Carlo part (see its README).
- `qmc_walker_mod.F90`: State of one walker (Green function, UDV stacks, phase), its storage layout (Nwrap, changeable between sweeps).
- `control_mod.F90`: Run statistics (acceptance, precision of G, phase checks) used by sweep, updates, stabilisation, time-displaced and global moves; hence at this level.
