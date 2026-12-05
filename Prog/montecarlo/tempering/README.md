# Prog/montecarlo/tempering

Program variants: parallel tempering (TEMPERING) and parallel parameters (PARALLEL_PARAMS). The only files with these switches (ctest `variant-blocks`; `Predefined_Hop_mod` is exempt, the spec leaves it untouched).

- `program_variant_mod.F90`: The constants `tempering_enabled` and `parallel_params_enabled` and the folder name `Tempering_folder(igroup)` (`Temp_<g>/` or empty). No dependencies; every module may use it.
- `tempering_mod.F90`: The exchange step `Tempering_exchange` (own algorithm step of the main program, run when `Tempering_due`), its acceptance observable, the &VAR_TEMP namelist and its settings, set-up checks, `Temp_<g>` directory check and info lines. All communication goes through `comm_mod`. Without TEMPERING the routines do nothing.
