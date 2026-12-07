# Design of ALF Warp

The choices behind the code, in short. Each has a decision record in [`docs/adr/`](../docs/adr/) with the reasons and the
options that were rejected (`ADR nnnn` below). Words as in [`GLOSSARY.md`](../GLOSSARY.md).

## Three layers

1. **The algorithm exists once, in `Prog/`** (ADR 0001). `Prog/main.F90` shows the whole bin and sweep loop and only
   calls (ADR 0008). Each algorithm step (propagate a slice, local update, stabilise, time-displaced step, measure, ...)
   reaches the hardware through a **slot**: one procedure pointer per step, filled at start-up by the dispatcher with one
   of the step's **variants**. A fused kernel may fuse work only inside one slot.
2. **Backends are named after technologies**, not vendors or machines (ADR 0002): `Libraries/accelerate/backends/`
   `host`, `cuda`, `hip`, `sycl_onemkl`, plus the generic OpenMP offload code. One build compiles one backend. Vendor,
   machine and library names and technology `#if` appear only there (CI: `check_vendor_names.py`). A backend can replace
   single device routines through the **kernel table** (`accel_kernels_mod.F90`); an empty entry runs the generic body.
3. **Settings in one acceleration file** (ADR 0004): `parameters` says what is simulated, the acceleration file
   (`Accel_file` in `&VAR_QMC`) says how it is computed: update scheme, variant per slot, device switches, walker group
   size. Each variant declares its own settings next to its code; an unknown name, a value out of range or a setting the
   chosen variant does not use stops the run. No environment variables (CI: `check_env_reads.py`). Built-in defaults are
   marked "untuned" in the info file. A **machine file** is a measured acceleration file for one machine.

Dependency direction: `common <- linalg <- accelerate <- Prog`, and `Analysis <- linalg` (ADR 0003; CI:
`check_library_layers.py`). BLAS/LAPACK go through `linalg_mod`, MPI through `comm_mod`, HDF5 through `io_adapter_mod`.

## Structure rules

- Files keep their historical names; they are grouped by role into folders, each with a one-line-per-file README (ADR 0006).
- `#if` is confined by class (ADR 0007): platform switches (MPI, HDF5, GPU technology) only in `Libraries/` adapters;
  program variants (TEMPERING, PARALLEL_PARAMS, the device path `ALF_GPU`) only in their one module (`device_path_mod.F90`
  for the device path); numerical variants (STAB1/2/3, STABLOG) where they were; compiler capabilities as macros in
  `Libraries/accelerate/omp_capabilities.inc`. None in `main.F90`.
- Algorithm steps take a **walker group**; a single walker is a group of one (ADR 0005). Data that may differ per walker
  is reached through the walker.
- GPU code names no model and knows only what the host engine knows (CI: `check_gpu_model_free.py`). A model that needs
  special treatment declares a property instead, for example `S0_slice_local` (ADR 0010).

## The device path

- **Device residency:** walker data (Green function, UDV stacks, fields) stays on the device between algorithm steps.
  Copies happen only at named **synchronisation points** (slot `walker_sync`, `Sync_to_device` / `Sync_to_host` in
  `device_memory_mod.F90`); every device array is declared there. Bytes per sweep are counted; a test fails if they grow
  (`testsuite/GPU.tests/sync_bytes.json`).
- **Local update on the device:** the **vertex-block update** visits vertices in the same order as the sequential update
  (same Markov chain) but keeps exact only the Green function on a block's sites and applies the rest at the end of the
  block. It needs a slice-local bare action; models without one (Z2_Matter, LRC) use the **per-vertex update** (ADR 0010).
  `Sequential_scheme = "auto"` picks submatrix when every vertex is diagonal (Hubbard-like) and the standard update
  otherwise (Kondo, tV, Spin_Peierls); the info file prints the choice.
- **Device coverage** (ADR 0011): at start-up the info file gets a DEVICE COVERAGE box that lists per slot and per
  observable whether it runs on the device, is **host-assisted** (on the device with a share on the host: a vendor routine,
  the accept decision, a host switch the user turned on) or runs as a **host variant**, with the reason. With
  `coverage_strict = .true.` a device run that would use a host variant stops at start-up; host-assisted entries never
  stop it. The report is built from what the code registers (`Coverage_add`), not from a list of names.
- **Measurement:** models call the `Predefined_Obs_*` helpers; on the device the measurement records a plan of helper
  calls once and replays it per measurement. An observable computed in a model's own loop is a host variant.

## Correctness

- **Host path bitwise identical** (ADR 0009): every change leaves the output of a host run bit for bit the same
  (same input, seeds, compiler and flags). A refactor that merges duplicated arithmetic is checked with strict flags
  (`-fno-fast-math -ffp-contract=off`, `testsuite/Build.tests/strict_s1.py`) plus identical accept/reject decisions.
- **Other backends within the tolerance rule.** Device results cannot be bitwise (other summation orders). Per number of
  every output file except `confout`: $|x-y|/\max(1,|y|) \le \max(10^{-11},\ 100\,\overline{PG},\ 30\,\mathrm{null})$, with
  $\overline{PG}$ the mean "Precision Green" of the host run and null the largest difference between two host runs of the
  same case with `Nwrap` halved (the case's own round-off floor). `confout` must be byte-identical. Implemented in
  `testsuite/GPU.tests/gpu_e2e.py` (`tolerance_rule`).
- **Three levels of device checks:** each variant against the host variant on the same data (unit tests, CI on
  `GPU=host`); the **replay test** (`testsuite/GPU.tests/gpu_replay.py`): a host run records its accept/reject decisions,
  the device run replays them from the same configuration, compared sweep by sweep under the tolerance rule; and a
  statistical comparison of device and host runs (means within errors, never bin by bin).
- Every check is shown to fail on a planted defect (fault injection through the debug namelist, `gpu_fault = ...`).

## Adding a variant (trying a speed-up)

1. Write the procedure with the slot's interface (`Libraries/accelerate/slots/slot_<step>_mod.F90`) next to the code it
   replaces, and offer it with `<Step>_add(name, proc, ACCEL_EXPERIMENTAL, on_device)` in that module's
   `*_declare_settings` routine. Its settings: `Accel_declare_int/flag/number(...)` with literal names, next to it.
2. Test it against the host variant through the slot (copy `testsuite/GPU.tests/58-slot-propagate.F90`), with a control
   that must fail. Never widen a tolerance to make a variant pass.
3. Start-up cases in `testsuite/Accel.tests/accel_startup.py`: selecting it without `allow_experimental = .true.` stops.
4. A variant that touches device data or accept/reject decisions gets a replay case (and calls `Replay_decision` /
   `Replay_force` at the same point of the random-number order).
5. Measure (median of several runs, `Nwrap` 10); a variant becomes `ACCEL_STABLE` only after its tests pass and the
   measurement shows a gain. A machine file switches it on where it is faster.

The worked example is `noop`, an experimental variant of `propagate_slice` in `Prog/montecarlo/propagation/Hop_mod.F90`
that calls the host variant, with its cases in `58-slot-propagate.F90` and `accel_startup.py`.

A new slot: copy `slot_propagate_mod.F90`, add it to `Libraries/Modules/Makefile`, the READMEs and the declare/dispatch
lists of `accelerate_mod`; the default variant is the first one offered `on_device` in a device build, else the first.
