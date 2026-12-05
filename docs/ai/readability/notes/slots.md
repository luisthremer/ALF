# Slots (ticket #20, branch cm/dev/readability-20) - the pattern for #21-#28

First slot: `propagate_slice` = G of a walker group through the hopping of one time slice (B_T G B_T^-1 up, B_T^-1 G B_T
down). Called by WRAPGRUP, WRAPGRDO, the Langevin force pass, and (until #22/#29 delete them) their device copies
gpu_wrapgrup, gpu_wrapgrdo, lg_wrap_forces. Op_V wraps stay with the local update (#21/#22).

## Declaring a slot (Libraries/accelerate/slots/)
- One module per slot, `slot_<step>_mod.F90`, copy `slot_propagate_mod.F90` (about 60 lines of code):
  - `abstract interface` `<step>_if`: the arguments of the step for a **walker group**: arrays get a trailing walker
    dimension (`G(n, n, nfl, nw)`); callers pass a group of one (nw = 1). Explicit-shape dummies: the actual (walker%GR,
    G_d, an assumed-shape dummy) is passed by address, no copy (gfortran checks contiguity at run time, no copy happens).
    Only library-level types (no qmc_walker_t, no model types: Libraries cannot use Prog).
  - `procedure(<step>_if), pointer, protected :: <Step> => null()` = the slot. A slot call is this one indirect call.
  - `type(accel_variants_t) :: variants` (accel_slot_mod: names, status, on_device, chosen) + `procs(ACCEL_MAX_VARIANTS)`.
  - `<Step>_add(name, proc, status, on_device)`, `<Step>_declare()` (Accel_declare_slot('<key>', default) with the key as a
    **literal**: check_accel_settings.py looks for literals), `<Step>_pick([name])` (Accel_get_str('<key>') literal; the
    optional name is for tests), `<Step>_on_device()`.
- Add the file to SRCS in `Libraries/Modules/Makefile`, a line in `slots/README.md` and the table in `accelerate/README.md`.
- `accelerate_mod`: re-export the public names; one line each in `Accel_declare_slots` and `Accel_dispatch`.
- Default variant (accel_slot_mod): the first variant offered with on_device = .true., else the first one. So a GPU build
  runs its device variant untuned, a host build the host variant; no #if needed for the default.

## Dispatch order (Setup_accel, Prog/init/qmc_setup_mod.F90)
`Accel_init` -> every `<Module>_declare_settings` (variants call `<Step>_add`, settings `Accel_declare_*`) ->
`Accel_declare_slots` -> `Accel_check` -> `Accel_dispatch`. A test that runs the algorithm without Setup_accel must offer
the host variant and pick it: `call Hop_declare_settings(); call Propagate_slice_pick('host')` (MALA measurement_cache does).
A null slot pointer = segfault: that is the symptom of a missing registration.

## Variants
- Host variant: next to the host code it wraps (propagate_slice: `Propagate_slice_host` in Prog/montecarlo/propagation/Hop_mod.F90,
  registered by `Hop_declare_settings`). It is the reference.
- Device variant: today in Prog/gpu (propagate_slice: `gpu_propagate_slice` in gpu_wrap_mod, offered in `Wrap_declare_settings`,
  name `openmp_offload`, on_device = .true.). Variants that read model data (Op_T tables, Op_V, nsigma) cannot sit in
  Libraries/accelerate/backends yet (dependency direction); they move when the model data reaches them through the group (#30/#31).
  A backend-native variant (no model data) can offer itself in its `Backend_install` (the HIP backend already declares its
  settings there, #19 follow-up) - Accel_init runs before the declarations.
- **Residency rule (until #21 brings synchronisation points)**: a device variant works on device-resident data and hands host
  data to the host variant, like the la_* device variants of #19. propagate_slice tests `gpu_is_g_d(G)` (gpu_state_mod: address
  of G_d). This keeps the host paths of a GPU run (GPU path off, MALA host sweeps, host Langevin, gpu_noupdate) bit for bit as
  before. A host variant cannot see device data, so choosing `host` while the GPU path is active stops at start-up
  (gpu_wrap_hook: "propagate_slice = host needs the GPU path off (gpu_disable = .true.)"). #21 can lift that with sync points.
- Settings of a variant: `Accel_declare_int(slot, variant, name, default, lo, hi)` next to the variant (see N_delay in
  lowrank_update_mod); the run stops if the file sets one the chosen variant does not use. Settings shared by several slots'
  kernels (gpu_tl, gpu_tr, gpu_vb, gpu_hopd serve propagate, stabilisation and tau wraps) stay free settings
  (`Accel_declare_number/_flag`, experimental) until those slots exist; then make them variant settings of each.
- A variant that takes or moves an accept/reject decision must call Replay_decision/Replay_force (replay.md).

## Tests
- S3: `testsuite/GPU.tests/58-slot-propagate.F90` (ctest slot-propagate, slot-propagate-dense, slot-propagate-refuse; GPU builds):
  random G, slices 1, Ltrot/2, Ltrot, both directions; device variant on G_d vs host variant through the slot (1e-12 relative
  Frobenius; on GPU=host it is 0), device variant on host data = host bit for bit, opposite direction must be told apart
  (control: the hopping of Hubbard does not depend on the slice, so "another slice" is NOT a valid control).
  Copy it for the next slot: setup as 51-gpu-wrap, `<Step>_pick('host')` / `<Step>_pick('<device>')`.
- S4: `testsuite/Accel.tests/accel_startup.py` GPU_CASES `propagate-*`, CPU_CASES `cpu-propagate-default`, `cpu-no-offload-variant`.
- The GPU INFO box gains one line per slot (`propagate_slice = openmp_offload (untuned default)`): the info files of S1 differ
  by that line only.

## Second slot: local_update (ticket #22)
- Key `Sequential_scheme` (unchanged acceleration file). Four operations chosen together (`slot_local_update_mod`):
  `Local_wrap` (Op_V wrap of one vertex, N_Type 1/2, up/down), `Local_ratio`, `Local_accept`, `Local_flush` (FLUSH_NOW,
  SLICE_BEGIN/END, SWEEP_END). The decision (ratio -> weight -> ranf_wrap -> Replay_decision -> phase -> accept) exists once,
  in Upgrade2; a variant never draws a random number.
- `explicit_g = .true.`: G must be the explicit Green function for this vertex (global tau, MALA, PlaceGR, Langevin): a
  pending variant flushes and takes the standard update. Upgrade2's optional `explicit_g` defaults to .true.
- Host variants: standard (`Upgrade_*_host` in upgrade_mod), delayed / submatrix / auto (`Lowrank_*_slot`, one set of
  operations, Lowrank_init picks the scheme). All offered in `Lowrank_declare_settings`, which calls `Local_update_declare`
  early (its `N_delay` setting needs the variants declared). A test without Setup_accel:
  `call Lowrank_declare_settings(); call Local_update_pick('standard')` (36-lowrank-unit, exact-fixed-config).
- S3: `36-lowrank-unit slot` (ctest slot-local-update): delayed/submatrix/auto (N_delay 1, 3, 1000) against standard
  through the slot, 7 vertex cases, up and down; control row (one N_Type 1 wrap in the wrong direction) must differ.
  Note for controls: the N_Type 2 wrap is the identity for diagonal vertices, so it is NOT a valid control.
- Device variants: #23, see .readability-notes/slot-update.md.
