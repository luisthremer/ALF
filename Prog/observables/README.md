# Prog/observables

Measurement storage, and the host variant of the measurement slot.

- `observables_mod.F90`: Observable types: accumulate, average over bins and ranks, write to file.
- `measure_mod.F90`: host variant of the slot `measure` (Symm, reconstruction, `ham%Obser` / `ham%ObserT` for a walker group); `Measure_declare_settings` offers it.
