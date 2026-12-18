# ALF design: overview and rules

Part 1 explains the design. Part 2 lists rules checked in review or CI. See [ADRs 0001–0011](../adr/)
and [Part 3](#part-3-architecture-decisions) for decisions from 0012 onward.
Terms follow the [glossary](../GLOSSARY.md). Ideas for later live in
[`OPTIMIZATION.md`](OPTIMIZATION.md).

# Part 1: overview

## Three layers

1. **The algorithm exists once, in `Prog/`** (ADR 0001). `Prog/main.F90` shows the whole bin and sweep loop and only
   calls (ADR 0008). Each algorithm step (propagate a slice, local update, stabilise, time-displaced step, measure, ...)
   reaches the hardware through a **slot**: one procedure pointer per operation of the step, filled at start-up by the dispatcher with one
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
  program variants (TEMPERING, PARALLEL_PARAMS) only in their one module; the device path `ALF_GPU` only in
  `device_path_mod.F90` and the device modules (list `DEVICE_MODULES` in `check_vendor_names.py`); numerical variants (STAB1/2/3, STABLOG) where they were; compiler capabilities as macros in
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

## Adding a variant or a slot

A variant (trying a speed-up) is added by the steps of [`EXPERIMENT_PROTOCOL.md`](EXPERIMENT_PROTOCOL.md): declare it
next to the code it replaces with status `ACCEL_EXPERIMENTAL`, test it against the host variant through the slot with a
control that must fail, add the start-up cases and, if it touches device data or accept/reject decisions, a replay case;
measure; it becomes `ACCEL_STABLE` only after its tests pass and the measurement shows a gain.

The worked example is `noop`, an experimental variant of `propagate_slice` in `Prog/montecarlo/propagation/Hop_mod.F90`
that calls the host variant, with its cases in `58-slot-propagate.F90` and `accel_startup.py`.

A new slot: copy `slot_propagate_mod.F90`, add it to `Libraries/Modules/Makefile`, the READMEs and the declare/dispatch
lists of `accelerate_mod`; the default variant is the first one offered `on_device` in a device build, else the first.

# Part 2: the rules

The rule numbers are fixed: other files cite them ("rule 13"). A new rule gets the next number.

## Rules: Correctness

1. Every change keeps the host path bitwise identical. ([0009](../adr/0009-correctness-host-bitwise-devices-replay.md))
2. Every other backend meets `docs/gpu-tolerance-rule.md`, shown by the replay test for each model and
   simulation type. ([0009](../adr/0009-correctness-host-bitwise-devices-replay.md))
3. Input files, output files and the Hamiltonian interfaces do not change, except where a decision record says so
   (the acceleration file, [0004](../adr/0004-speed-settings-only-in-acceleration-file.md)).
4. No measurable speed loss on the existing benchmarks.

## Rules: Structure

5. Files keep their names; they are grouped into folders by role, and each folder has a README with one line per
   file. ([0006](../adr/0006-group-files-do-not-rename.md))
6. `main.F90` contains the init call, the full bin and sweep loop with a comment per section, and the finalize call;
   nothing else. ([0008](../adr/0008-main-loop-stays-visible.md))
7. `#if` only in the module its class allows: platform switches in `Libraries/` adapters, program variants in their
   own module, numerical variants unchanged for now. None in `main.F90`; in new code only in the module its class allows.
   ([0007](../adr/0007-preprocessor-switch-classes.md))
8. One file per independent unit (for example one predefined observable per file); a thin module re-exports them so
   callers do not change.
9. Dependency direction: common <- linalg <- accelerate <- Prog; Analysis <- linalg. Nothing in `linalg/` or
   `Analysis/` uses `accelerate/`. ([0003](../adr/0003-linalg-below-accelerate.md))

## Rules: No duplicate code

10. An algorithm's control flow exists exactly once, in `Prog/`. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
11. Code shared by several routines goes into one helper (for example `Predefined_Obs_helper_mod`), not into copies.
12. A fused kernel exists once per slot; backends wrap it, they do not copy it.

## Rules: Acceleration

13. The algorithm reaches the hardware only through slots, one slot per algorithm step; a variant may fuse only
    inside its slot. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
14. Backends are named after technologies; no vendor or machine name appears outside `accelerate/backends/` and the
    machine files. ([0002](../adr/0002-backends-by-technology.md))
15. The algorithm and the GPU code know about a model only what the host engine knows: no model names, no
    observable layouts. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
16. Walker data stays on the device between algorithm steps; every copy happens at a named synchronisation point,
    and bytes moved per sweep are counted and printed. ([0001](../adr/0001-algorithm-written-once-behind-slots.md))
17. Algorithm steps take a walker group; a single walker is a group of size one. Model data that may differ per
    walker is reached through the walker. ([0005](../adr/0005-walker-groups.md))
18. Every variant passes the same test against the host variant before it can be selected. New variants and schemes
    live at their final place with status `experimental`, each with a short README, and are selectable only when the
    acceleration file allows it. Alternatives that look useless stay experimental instead of being deleted.

## Rules: Settings

19. `parameters` (`VAR_QMC`) says *what* is simulated: model, physics, statistics and `Nwrap`. The acceleration file
    says *how* it is computed: every choice of method or implementation, even one that changes rounding. The
    precision guard checks that the how does not break the what.
    ([0004](../adr/0004-speed-settings-only-in-acceleration-file.md))
20. Each variant declares its own settings next to its code. Unknown names, values out of range and settings the
    chosen variant does not use stop the run; a setting no variant reads fails CI.
    ([0004](../adr/0004-speed-settings-only-in-acceleration-file.md))
21. No environment variable is read outside `accelerate/config/` (CI check). Debug switches live in the debug namelist, read only by a debug build, which says so in red (a `REPLAY` build reads its key `replay` only).
    ([0004](../adr/0004-speed-settings-only-in-acceleration-file.md))
22. The info file shows the device and every acceleration setting with its source (file or untuned default).

## Rules: Optimisation

23. A speed-up goes to the lowest level that solves it: tuning, then a new variant, then algorithm research. New
    ideas are added to [`OPTIMIZATION.md`](OPTIMIZATION.md), not lost in chat.

# Part 3: Architecture decisions

- [0012 · Walker state and measurements](#adr-0012-each-walker-owns-its-state-and-its-measurements)
- [0013 · Resident device groups](#adr-0013-extend-the-existing-device-variants-across-resident-walkers)
- [0014 · Random streams and restarts](#adr-0014-preserve-random-streams-across-scheduling-and-restart)

Decisions 0012–0014 define the target of
[Phase A](https://github.com/luisthremer/ALF/issues/339) and
[Phase B](https://github.com/luisthremer/ALF/issues/340). The code map describes the implementation.
The supported combinations remain those declared and checked at setup.

## ADR 0012: Each walker owns its state and its measurements

Accepted for Phase A, 2026-12-18. Extends [ADR 0005](../adr/0005-walker-groups.md).

**Context.** Swapping fields into a module variable works only while one walker has exclusive use of the model.
A thread-local selector still ties a walker's identity to where it runs. A shared accumulator can hide two errors
that cancel in a pooled bin.

**Decision.** Pass the required state explicitly. A stable walker ID identifies the fields, generator state, Green
function, determinant phases, UDV stack, pending updates, rollback data, replay position and persistent caches.
Each walker allocates its own complete set of enabled observables, including signs, weights and counts, for the bin.
A group can store these in disjoint slices. Shared model data is read-only during parallel work. An execution
context may reuse temporary storage only after the last operation completes and pending updates have been applied.

**Consequences.** Model routines receive the fields and measurement destination they use. This changes the model
interface. Optional state costs memory only when enabled. Finish device writes before combining raw contributions
in stable ID order at bin end. Normalise once through the existing output path. Averaging walker means would give
the wrong answer for unequal counts. Keep the existing rank reduction and review any change in summation order
under [ADR 0009](../adr/0009-correctness-host-bitwise-devices-replay.md).

## ADR 0013: Extend the existing device variants across resident walkers

Accepted for Phase A, 2026-12-18. Extends [ADR 0001](../adr/0001-algorithm-written-once-behind-slots.md)
and [ADR 0011](../adr/0011-device-coverage-report-and-strict-setting.md).

**Context.** One call to a slot can still launch individual kernels for each walker. A separate grouped update
with a host copy of G at every slice duplicates the algorithm and makes the transfer part of every sweep.

**Decision.** Give the existing device state and numerical operations a walker dimension. Width one preserves
the single-walker behaviour. For supported groups, keep fields, G, phases, stacks and measurement buffers resident
through the bin. Propagation, updates, stabilisation and measurements use grouped kernels and suitable batched
linear algebra through the existing adapters. Keep the order of dependent operations within each walker.

**Consequences.** Budget the actual allocation shapes before starting. Track validity and outstanding operations
per walker and flavour or an equivalent disjoint range. Count named transfers through `device_memory_mod`.
Report execution width separately from host assistance. Only actual grouped device work counts as batching.
A supported loop remains labelled as such. Apply existing refusals and strict coverage semantics. Confirm each
claimed backend with real offload, replay and transfer evidence. Measure speed separately from correctness.

## ADR 0014: Preserve random streams across scheduling and restart

Accepted for Phase B, 2026-12-18. Extends [ADR 0004](../adr/0004-speed-settings-only-in-acceleration-file.md).

**Context.** Selecting a generator can change the trajectory at fixed seed. A restart needs enough information
to reproduce the next draw even when the walker moves to a different position in a group.

**Decision.** Phase A isolates the existing Fortran generator behind a compatibility adapter. Phase B adds
`rng` in the acceleration file because it selects an implementation. Record its effect on reproducibility.
For fresh runs `auto` initially selects `fortran`. Explicit `philox` uses Philox4x32-10 with a versioned mapping
from seed input and persistent ID to a disjoint stream. Any later change to `auto` requires a separate decision.
Continuation restores the recorded generator and state. A conflicting choice fails. Only an explicit configuration
import in the run input starts a new stream from saved fields and rebuilds dependent state.

**Consequences.** Validate the complete restart inventory before changing any walker. Keep legacy Fortran files
where the existing mapping and format suffice. Report legacy runtime compatibility limits. Otherwise use versioned
text or HDF5 with separate format and RNG versions, walker ID, complete state including any partially consumed
block or saved variate, fields and compatible caches. Reject unknown or damaged records. Never reseed on restore,
even for a valid leading zero. The format follows the state automatically.
