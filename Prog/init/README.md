# Prog/init

Set-up of a run: reading parameters and seeds, building the model and the update schemes, writing the info file.

- `qmc_init_mod.F90`: `QMC_init` and `QMC_finalize`: everything before the first bin (MPI, RUNNING lock, parameter-set groups, info file, the set-up calls in order) and after the last one (clean-up).
- `qmc_setup_mod.F90`: Sets up the model, fields and update schemes, and writes the info file.
- `QMC_runtime_var_mod.F90`: Run-time parameters (namelists VAR_QMC, VAR_TEMP): defaults, reading, broadcast, get/set, lock.
- `model_identity_mod.F90`: the text that identifies the model and update settings of a run.
- `restart_preflight_mod.F90`: checks the restart names of every participating folder and refuses on all ranks before anything is changed.
- `restart_set_mod.F90` reads, checks and publishes restart sets (version 2 records and their manifest).
- `rng_selection_mod.F90` chooses the generator from the checked restart inventory and reports the selection.
- `langevin_step_mod.F90`: the record of the adaptive Langevin step next to plain checkpoints.
- `Set_random_mod.F90`: Reads the seed file and hands one random-number seed to each MPI rank.
- `default_parameters_generic.py`: Default parameters of the generic namelists, for pyALF (not used by the Fortran build).
