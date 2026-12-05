# Prog/montecarlo/stabilisation

Numerical stabilisation of the products of B matrices. One sub-folder per stabilisation scheme.

- Step: "stabilise" at a stabilisation slice (wrap the UDV state over Nwrap slices, swap it with the storage, recompute
  G and the phase); the sweep calls it through `Stabilise`.
- Scheme: the numerical method of that step (today `householder_qr/`); chosen by `stab_scheme` in the acceleration file.
- Variant: one implementation of a scheme (host, later a device one); the host variant is the reference.

The STAB switches of configure.sh (default, STAB1, STAB2, STAB3, LOG) fix the storage layout at compile time
(`UDV_LAYOUT`); a scheme lists the layouts it supports and the run stops at start-up on a mismatch. A new scheme: a
sub-folder with its module and README, `Stab_scheme_add` / `Stab_variant_add` in its `<Scheme>_declare_settings`
(called from `Setup_accel`), status `ACCEL_EXPERIMENTAL` until it graduates, the file in `SRCS` of `Prog/Makefile`.

- `stabilisation_mod.F90`: The dispatcher and slot (`Stab_begin`, `Stab_step`, `Stabilise`): picks scheme and
  variant, applies the precision guard (`Control_PrecisionG_vals`) and the phase after every variant.
- `udv_state_mod.F90`: The UDV state (stack entry) shared by every scheme; `UDV_LAYOUT` of the build.
