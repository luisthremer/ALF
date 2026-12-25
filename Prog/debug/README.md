# Prog/debug

Aids for finding faults; not part of the physics.

- `Trace_updates_mod.F90`: One row per Metropolis decision of every kind of move (walker, move, slice, vertex, ratio, weight, draw, decision, phase), a single writer per rank.
- `replay_mod.F90`: Per-walker accept/reject events with rank-owned record and replay files.
