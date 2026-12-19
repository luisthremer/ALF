# Prog/observables

Measurement storage and the host and device variants of the measurement slot.

- `observables_mod.F90`: Per-walker observable sets and channel types. Accumulate, normalise bins, average ranks and write output.
- `measure_mod.F90`: host variant of the slot `measure` (Symm, reconstruction, `ham%Obser` / `ham%ObserT` for a walker group); `Measure_declare_settings` offers it.
- `gpu_measure_mod.F90`: Device variant `openmp_offload` of the slot `measure` (ticket #28): records the model's plan of `Predefined_Obs` helper calls once and evaluates it on G_d / GT0_d; knows no model (CI `check_gpu_model_free.py`).
