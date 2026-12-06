# Walker groups (ticket #31, W1) - notes for later tickets

- Setting: `walker_group_size` (acceleration file, `Accel_declare_number`, default 1, stable), declared by
  `Walker_declare_settings` (qmc_walker_mod) in `Setup_accel`; `Walker_group_check` stops unless it divides `N_walkers`.
  `N_walkers` stays in `&VAR_QMC` (number of chains = what is simulated); the group size says how many advance together.
- Groups = consecutive walkers: `Walker_group_count()`, `Walker_group_first/last(ig)`. main: `DO ig` with
  `associate (group => walkers(first:last))`, every step called with `group`.
- Activation: a group of one is activated once around its sweep (`Walker_group_enter/_leave`), so the calls are those of
  the code before groups (host bitwise, S1 5 variants). In a larger group each step loops `Walker_select(group, iw)` ...
  `Walker_release(group, iw)`; that is the one place where per-walker model data is swapped in (fields, RNG; W2: add the
  couplings there).
- Where the walker loops are: qmc_sweep_mod (`Stab_begin_group`, `Wrap_slice`, `Stabilise_group`, `Measure_slice`,
  `Tau_p_group`, `Tau_m_group`), qmc_driver_mod (`Tempering_step`, `Global_step`, `Langevin_update`, `HMC_update`,
  `MALA_update`), qmc_hooks_mod (`Device_load/_store(walkers, first, last)`, `Device_host_sweep(group, on)`). A batched
  variant replaces one loop by one slot call with nw = size(group).
- Not done (speed phase / optimisation list): slot variants keep one-walker interfaces (Prog-type slots) or nw = 1
  (library slots); the device path refuses `walker_group_size > 1` (`Device_setup`); Langevin/HMC/MALA and tempering
  still refuse `N_walkers > 1` (cached forces).
- Gate: `testsuite/walkers/walker_gate.py` cases G2/G4 (confout byte-identical to independent walkers, acceptance 1e-13,
  observables 1e-10; measured 0 on the printed files for 10 scenarios). S4: accel_startup.py `walker-group-*`.
