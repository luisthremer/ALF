# Final folder map of Prog/ (ticket #5, branch cm/dev/readability-5)

Every file moved with `git mv`, none renamed. Objects/.mod/ALF.out stay flat in `Prog/`. Each folder has a README
(one line per file). `main.F90`, `Makefile`, `gen_deps.py`, `parse_ham*.py`, `Hamiltonians.list*`, `Git_config.sh`,
(`Doxyfile`, `Start_Doxygen`, `Wick1.nb` stayed in `Prog/` then; deleted later, #182/#183.) `Prog/Hamiltonians/` stays (build scripts name it).

- init/: qmc_setup_mod, QMC_runtime_var_mod, Set_random_mod, default_parameters_generic.py
- montecarlo/: qmc_driver_mod, qmc_walker_mod, control_mod (borderline: used by sweep, update, stabilisation, tau, global, main -> shared level)
  - sweep/: qmc_sweep_mod
  - propagation/: Wrapgr_mod, wrapul_mod, wrapur_mod, Hop_mod
  - update/local/: upgrade_mod, lowrank_update_mod; update/global/: Global_mod; update/continuous/: Langevin_HMC_mod
  - stabilisation/: udv_state_mod; stabilisation/householder_qr/: cgr1_mod, QDRP_decompose_mod, UDV_WRAP_mod
  - time_displaced/: tau_m_mod, tau_p_mod, cgr2_2_mod
- model/: Hamiltonian_main_mod, Operator_mod, OpTTypes_mod, DynamicMatrixArray_mod, ContainerElementBase_mod,
  OpT_time_dependent, Fields_mod, WaveFunction_mod, matTypes_mod, Predefined_{Hop,Int,Latt,Obs,Trial}_mod,
  Cotunneling_dimer_obs (must stay beside Predefined_Obs_mod: #include). #6 adds the operator matrix routines here.
- observables/: observables_mod
- debug/: Trace_updates_mod, replay_mod
- gpu/: all gpu_*_mod.F90 (11 files), temporary; dissolved by later tickets (not in the spec's final layout)

Open for later tickets: Wrapgr_mod is placed in propagation (WRAPGRUP/DO) although it also drives the local update;
qmc_walker_mod/qmc_driver_mod sit at montecarlo/ root; the spec has no folder for the GPU modules until they dissolve.
Path comments updated in tests, docs/ai/codemap, Documentation; historical docs/ai/phase2 and KNOWN_ISSUES left as written.
