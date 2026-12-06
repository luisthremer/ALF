# Device coverage is one plan, printed at start-up; `coverage_strict` stops a run with a host variant

Status: proposed, for owner review (ticket luisthremer/ALF#40, spec #37, 2026-12-06).

Which steps and observables of a run use a device variant and which a host variant was spread over six modules, each with
its own info line and its own refusal. We decided: one plan per run (`accel_coverage_mod`, `Libraries/accelerate/config/`),
built from what the code registers, printed as the DEVICE COVERAGE box of the info file.

- **Sources, no list of names.** Slots: every slot whose variants were declared with `on_device` gives a row with the chosen
  variant (the slot modules do it, `Accel_declare_variant`). Steps and observables: the module that decides at start-up
  registers them with `Coverage_add(slot, item, state, reason)`; the observables are registered by the engine of the slot
  measure, by name, so a model that moves an observable from a host to a device helper changes the report without an edit of
  it. Vendor routines: a backend declares in its `Backend_install` the routines it knows to be host-assisted
  (`Coverage_declare_assisted`); it cannot be detected. Today: `la_zqrpp` (norm test and ordering on the host) on every
  backend, `la_zgeqp3` (no device path) on oneMKL; the report prints them under the slot that calls them.
- **Three states.** Device; host variant (the step or observable runs on the host: a slot with a host variant, an observable
  that reads G outside the `Predefined_Obs` helpers (own loop), a helper without a device form, the Fourier transform with
  `gpu_hostft`, an inactive device path); host-assisted (runs on the device with a share on the host: the accept decision of
  the device update, a vendor routine).
- **Setting:** `coverage_strict`, logical, default `.false.` (report only), declared with the other device settings in
  `Gpu_declare_settings`, in the acceleration file only (ADR 0004). A host build does not know it (unknown setting, like
  `gpu_disable`): there is no device run to stop. `.true.`: a device run with at least one host variant ends at the end of
  `Device_setup` with the list on the terminal and in the info file. Host-assisted entries are listed and do not stop the
  run: the accept decision of the per-vertex device update is host-assisted in every device run today, so counting it would
  make the setting useless until the vertex-block pass or a device decision covers every model; the owner may tighten this
  (open question for review).
- **Time of the report.** After the device path, the stabilisation, the observables and the tau pass are set up (end of
  `Device_setup`); a host build writes it in `Write_info_parameters`.

Considered and rejected: a table of slots and models in the report code (new models and the work of #44 would need an edit
of it); detecting host assistance by timing or counters (not reliable); making host-assisted entries stop the run (see above).
