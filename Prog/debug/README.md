# Prog/debug

Aids for finding faults; not part of the physics.

- `Trace_updates_mod.F90`: Trace of the Metropolis decisions of the local update.
- `replay_mod.F90`: Records and replays the accept/reject decisions of a run.
- `gpu_uprof_mod.F90`: Timers of the GPU path (debug, `gpu_uprof = "1"`): per-slot timers of the sweep (wrap+update, stabilisation parts, measure, tau pass) and phase timers of the update and the tau pass, written to the info file. Off by default.
