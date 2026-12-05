# Prog/montecarlo/tempering

Program variants: parallel tempering (TEMPERING) and parallel parameters (PARALLEL_PARAMS). The only module of the Monte Carlo part with these switches.

- `tempering_mod.F90`: The exchange step `Tempering_exchange` (own algorithm step of the main program), its acceptance observable, set-up checks, parameter-set folder `Temp_<g>/` and info lines. Without TEMPERING the routines do nothing. Still elsewhere: namelist reading (`QMC_runtime_var_mod`), `control_mod`, `observables_mod`, `udv_state_mod`, `Fields_mod`, `Predefined_Hop_mod`, Hamiltonians (ctest `variant-blocks` lists them).
