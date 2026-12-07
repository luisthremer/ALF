# Device coverage is one plan, printed at start-up; `coverage_strict` stops a run with a host variant

Status: accepted (decision 2026-12-07). luisthremer/ALF#40, luisthremer/ALF#37.

Which steps and observables of a run use a device variant and which a host variant was spread over six modules, each with
its own info line and its own refusal. We decided: one plan per run (`accel_coverage_mod`, `Libraries/accelerate/config/`),
built from what the code registers, printed as the DEVICE COVERAGE box of the info file.

- **Sources, no list of names.** Slots: every slot whose variants were declared with `on_device` gives a row with the chosen
  variant (the slot modules do it, `Accel_declare_variant`). Steps and observables: the module that decides at start-up
  registers them with `Coverage_add(slot, item, state, reason)`; the observables are registered by the engine of the slot
  measure, by name, so a model that moves an observable from a host to a device helper changes the report without an edit of
  it. Vendor routines: a backend declares in its `Backend_install` the routines it knows to be host-assisted
  (`Coverage_declare_assisted`); it cannot be detected. Today: `la_zqrpp` (norm test and ordering on the host) on every
  backend; the report prints them under the slot that calls them. `la_zgeqp3` is not a backend routine: in STABLOG and
  STAB3 builds the stabilisation and the tau pass call plain LAPACK on the host for every backend, so those two setups
  register it (see below).
- **Two levels (decision 2026-12-07).** A host variant stops a strict run; a host-assisted entry is reported and never stops it.
  Host variant: the step or observable runs on the host (a slot with a host variant, an observable that reads G outside the
  `Predefined_Obs` helpers (own loop), an observable that nothing fills (no helper call writes it and the model's code leaves
  it empty: `not measured`, ticket #41), a helper without a device form, an inactive device path, the sweeps and determinants
  that are host code by construction). Host-assisted: runs on the device with a share on the host (the accept decision of
  the device update, a vendor routine such as `la_zqrpp`, the host QR `la_zgeqp3` of STABLOG / STAB3) or is an optional host
  switch the user can turn on: such an entry is printed with the name of its setting (for example the Fourier transform
  with `gpu_hostft = .true.`). Device is the third state. The local update names its form (`local update: vertex blocks`, or `local update: per-vertex`
  with the host-assisted accept decision; ticket #41), so that the coverage matrix test sees a model lose the vertex-block update.
- **Setting:** `coverage_strict`, logical, default `.false.` (report only), declared with the other device settings in
  `Gpu_declare_settings`, in the acceleration file only (ADR 0004). A host build does not know it (unknown setting, like
  `gpu_disable`): there is no device run to stop. `.true.`: a device run with at least one host variant ends at the end of
  `Device_setup` with the list on the terminal and in the info file. Host-assisted entries are listed and never stop the
  run (two levels, above).
- **Host code by construction.** Where a run accepts them, `Device_setup` registers as host variants the sweeps of sequential
  and global-tau MALA (`gpu_host_sweep`), the global moves, and the determinants of HMC and global MALA: they run on the host
  and strict stops them. In STABLOG and STAB3 builds the pivoted QR of the CGR (`gpu_stab_setup`, `la_zgeqp3 (CGR)`) and of the tau pass
  (`gpu_tau_setup`, `la_zgeqp3 (CGR2_2)`) is plain LAPACK on the host (D->H, ZGEQP3, H->D) on every backend and on GPU=host:
  registered as host-assisted entries, as the vendor routines (listed, strict does not stop: the two levels above;
  the count of `Coverage_n_host` stays on host variants); the tau pass itself is then listed as host-assisted, not as device. The exchange step of
  tempering (`Exchange_Step`, bracketed by `walker_sync`) is registered as a host variant when a device run has tempering on
  (tempering stays out of the port; the report says so). Time-displaced observables are host variants when the tau pass is on the host (for example
  `time_displaced = host`). With an inactive device path every slot row is printed as a host variant.
- **Time of the report.** After the device path, the stabilisation, the observables and the tau pass are set up (end of
  `Device_setup`); a host build writes it in `Write_info_parameters`.

Considered and rejected: a table of slots and models in the report code (new models and the work of #44 would need an edit
of it); detecting host assistance by timing or counters (not reliable); making host-assisted entries stop the run (decided 2026-12-07: they never stop it).
