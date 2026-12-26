# Prog/model/predefined_obs

One module per physical observable; equal-time and time-displaced forms together. `../Predefined_Obs_mod.F90`
(module `Predefined_Obs`) re-exports all of them, so models keep writing `Use Predefined_Obs`.

- `Predefined_Obs_Common_mod.F90`: prologue shared by the eight lattice routines below (module `Predefined_Obs_common`: list and file checks, not re-exported). It passes on `Obs_weights` (weight and sign of a measurement) and `Obs_count_sign` (its count) from `Observables`; `Predefined_Obs` re-exports these two for the models.
- `Predefined_Obs_Green_mod.F90`: Green function, `Predefined_Obs_eq_Green_measure`, `Predefined_Obs_tau_Green_measure`.
- `Predefined_Obs_SpinSUN_mod.F90`: SU(N) spin-spin correlations (equal time and time displaced).
- `Predefined_Obs_SpinMz_mod.F90`: spin Z / XY correlations (equal time and time displaced).
- `Predefined_Obs_Den_mod.F90`: density-density correlations (equal time and time displaced).
- `Predefined_Obs_Int_mod.F90`: interaction observable `Predefined_Obs_V_Int`.
- `entanglement_mod.F90`: the entanglement replica code (module `entanglement_mod`: `Init_Entanglement_replicas`, `Calc_Renyi_Ent`, `Calc_Mutual_Inf`); MPI only through `comm_mod`, BLAS only through `linalg_mod`; test `68-entanglement`.
- `Predefined_Obs_Entanglement_mod.F90`: Renyi entropy and mutual information (generic `Predefined_Obs_scal_Renyi_Ent`, `Predefined_Obs_scal_Mutual_Inf`).
- `Predefined_Obs_Dimer_mod.F90`: dimer and cotunnelling observables.
- `Predefined_Obs_Dimer_lattice_mod.F90`: their lattice correlations over a bond table (`Predefined_Obs_eq_Dimer_measure`, `_tau_Dimer_measure`, `_tau_Cotunneling_measure`; ticket #28). The model counts the measurement.
- `Predefined_Obs_Scal_mod.F90`: the scalar and local formulas models wrote inline in `Obser` (module `Predefined_Obs_Scal`, ticket #28): `Predefined_Obs_GRC`, `_density`, `_onsite_pair`, `_onsite_ph`, `_spin_exchange`, `_density_interaction`, `_OpV_energy`, `_bond_sum`, `_local_diff`. They do not count the measurement (the model does).
- `Predefined_Obs_Device_mod.F90`: where the helpers evaluate (module `Predefined_Obs_device`): on the host (default), or recorded and run on a device by the device variant of the slot measure. A model opts in with `Predefined_Obs_set_helpers_only` (its `Obser`/`ObserT` read G only through helpers); a helper without a device form records a host step (`Obs_dev_host_only`), and a formula that reads G outside the helpers shows in the recording; either way the model is then measured on the host. Knows no model and no device.
- `Predefined_Obs_SpinDen_mod.F90`: Green, spin and density correlations of a one-orbital two-flavour lattice in one pass (`Predefined_Obs_eq_SpinDen_measure`, `_tau_SpinDen_measure`; Plain_Vanilla, ticket #28). Device form: the predefined Green, SpinMz (no background) and Den correlations.
- `Predefined_Obs_Parity_mod.F90`: site parity (1 - 2 n_i)^N_SUN times field factors (sum and correlation) and the Green function with site signs (Z2_Matter, ticket #28). Device form: steps with the field weights given per measurement.
- `Predefined_Obs_Recon_mod.F90`: flavour reconstruction (Calc_Fl) in the copy and the particle-hole form (`Predefined_Obs_reconstruct`, `_reconstruct_tau`); a model's GR_reconstruction / GRT_reconstruction calls them, so a device variant can reconstruct on the device.
