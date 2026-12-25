# Prog/montecarlo/sweep

One sweep over the imaginary time.

- `qmc_sweep_mod.F90`: Sweep_up and Sweep_down of a walker group, with the per-slice steps that loop over the group.
- `measure_schedule_mod.F90`: the measurement schedule of a run as data: for each walk of a sweep how often it runs, which slices it measures at equal time and whether it is time displaced. Built once per run (`Measure_schedule_build`), read by the sweep, `qmc_driver_mod` and `restart_set_mod`.
