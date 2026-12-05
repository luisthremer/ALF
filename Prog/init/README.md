# Prog/init

Set-up of a run: reading parameters and seeds, building the model and the update schemes, writing the info file.

- `qmc_setup_mod.F90`: Sets up the model, fields and update schemes, and writes the info file.
- `QMC_runtime_var_mod.F90`: Run-time parameters (namelists VAR_QMC, VAR_TEMP): defaults, reading, broadcast, get/set, lock.
- `Set_random_mod.F90`: Reads the seed file and hands one random-number seed to each MPI rank.
- `default_parameters_generic.py`: Default parameters of the generic namelists, for pyALF (not used by the Fortran build).
