# Prog/montecarlo/stabilisation

Numerical stabilisation of the products of B matrices. One sub-folder per stabilisation scheme.

- Step: "stabilise" at a stabilisation slice (wrap the UDV state over Nwrap slices, swap it with the storage, recompute
  G and the phase); the sweep calls it for a walker group (`Stabilise_group` in `../sweep/slice_stabilise_mod.F90`).
- Scheme: the numerical method of that step (today `householder_qr/`); chosen by `stab_scheme` in the acceleration file.
- Variant: one implementation of a scheme: `host` (the reference) and, in GPU builds, `openmp_offload` (device, ticket #25,
  `householder_qr/householder_qr_device_mod.F90`; offered for the layouts the device path supports and the default
  variant there; with the device path off at run time it runs the host variant).

The STAB switches of configure.sh (default, STAB1, STAB2, STAB3, LOG) fix the storage layout at compile time
(`UDV_LAYOUT`); a scheme lists the layouts it supports and the run stops at start-up on a mismatch. A new scheme: a
sub-folder with its module and README, `Stab_scheme_add` / `Stab_variant_add` / `Stab_apply_add` in its `<Scheme>_declare_settings`
(called from `Setup_accel`), status `ACCEL_EXPERIMENTAL` until it graduates, the file in `SRCS` of `Prog/Makefile`.

- `stabilisation_mod.F90`: The dispatcher and slot: picks scheme and variant; `Stab_apply` carries out a list of
  operations (reset, advance, store, Green function) for a walker group, `Stab_step_ops` is the one place that says which
  operations a step has and in which order. `Stab_begin`, `Stab_step`, `Stabilise` are the whole steps per walker that the
  device variant still offers (luisthremer/ALF#513).
- `udv_state_mod.F90`: The UDV state (stack entry) shared by every scheme; `UDV_LAYOUT` of the build.
