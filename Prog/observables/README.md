# Prog/observables

Measurement storage and the host variant of the measurement slot.

- `observables_mod.F90`: Per-walker observable sets and channel types. Accumulate, normalise bins, average ranks and write output.
- `measure_mod.F90`: host variant of the slot `measure` (Symm, reconstruction, `ham%Obser` / `ham%ObserT` for a walker group); `Measure_declare_settings` offers it.
