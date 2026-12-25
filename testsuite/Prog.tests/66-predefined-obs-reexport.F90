! Story 15 of spec ALF#2 / ticket #12: `Use Predefined_Obs` still gives a model every name the module imported before
! it was split (an external model may rely on this). The test is a fake model; it fails to compile if a name is missing.
Program predefined_obs_reexport_test
  Use Predefined_Obs
  Use Predefined_Obs, only: Terminate_on_error, ERROR_GENERIC, ERROR_MISSING_OBS, Operator, Obser_Vec, Obser_Latt, &
       &                    Lattice, Unit_cell, output_unit, error_unit, &
       &                    Calc_Mutual_Inf_indep, Calc_Mutual_Inf_gen_fl, Calc_Mutual_Inf_gen_all, &
       &                    Calc_Renyi_Ent_indep, Calc_Renyi_Ent_gen_fl, Calc_Renyi_Ent_gen_all, &
       &                    Predefined_Obs_eq_Green_measure, Predefined_Obs_tau_Green_measure, &
       &                    Predefined_Obs_eq_SpinSUN_measure, Predefined_Obs_tau_SpinSUN_measure, &
       &                    Predefined_Obs_eq_SpinMz_measure, Predefined_Obs_tau_SpinMz_measure, &
       &                    Predefined_Obs_eq_Den_measure, Predefined_Obs_tau_Den_measure, Predefined_Obs_V_Int, &
       &                    Predefined_Obs_scal_Renyi_Ent, Predefined_Obs_scal_Mutual_Inf, &
       &                    Predefined_Obs_dimer_kin0_eq, Predefined_Obs_dimer_kin_eq, Predefined_Obs_dimer0_eq, &
       &                    Predefined_Obs_dimer_eq, Predefined_Obs_dimer_tau, Predefined_Obs_Cotunneling
  Use Predefined_Obs, only: Obs_weights, Obs_count_sign   ! every model calls them (luisthremer/ALF#458)
  Implicit none
  Type (Obser_Vec)  :: Obs_s
  Type (Obser_Latt) :: Obs_l
  Type (Operator)   :: Op
  Type (Lattice)    :: Latt
  Type (Unit_cell)  :: Latt_unit
  Integer :: k
  k = ERROR_GENERIC + ERROR_MISSING_OBS
  write(output_unit,*) 'PASS: Predefined_Obs re-exports', k
End Program predefined_obs_reexport_test
