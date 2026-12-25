# ALF design: overview and rules

Part 1 explains the design. Part 2 lists rules checked in review or CI. See [the decision records](../adr/)
for the reasoning behind these rules. [Part 3](#part-3-architecture-decisions) links to the walker decisions.
[Part 4](#part-4-why-alf-has-one-sweep-for-cpu-and-gpu) tells how the design with one sweep for CPU and GPU came about.
Terms follow the [glossary](../GLOSSARY.md). Ideas for later live in
[`OPTIMIZATION.md`](OPTIMIZATION.md).

# Part 1: overview

## Three layers

1. **The algorithm exists once, in `Prog/`** (ADR 0001). `Prog/main.F90` shows the whole bin and sweep loop and only
   calls (ADR 0008). Each algorithm step (propagate a slice, local update, stabilise, time-displaced step, measure, ...)
   reaches the hardware through a **slot**: one procedure pointer per operation of the step, filled at start-up by the dispatcher with one
   of the step's **variants**. A fused kernel may fuse work only inside one slot.
   Every slot takes a walker group of $N \ge 1$ walkers and has a CPU default and a generic OpenMP-offload default.
   Vendor kernels are optional replacements of numerical work (target of ADR 0018; state in
   [#407](https://github.com/luisthremer/ALF/issues/407)).
2. **Backends are named after technologies**, not vendors or machines (ADR 0002): `Libraries/accelerate/backends/`
   `host`, `cuda`, `hip`, `sycl_onemkl`, and `shared` for source that several of them compile. One build compiles one
   backend. The device modules in `Prog/` contain generic OpenMP offload code, but no build runs on a GPU with that code
   alone: `configure.sh` offers `GPU=none`, `host`, `intel`, `nvidia` and `amd`, `GPU=host` is a CPU test build of the
   device path, and the other three take dense linear algebra from a vendor library. A build with the generic default
   and vendor-free linear algebra is being built in M5 (target of ADR 0018; state in #407). Vendor,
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
  is reached through the walker. Outside a slot, no step refuses a width or loops over walkers; special handling of width
  one is allowed only inside a slot (target of ADR 0018; state in #407).
- GPU code names no model and knows only what the host engine knows (CI: `check_gpu_model_free.py`). A model that needs
  special treatment declares a property instead, for example `S0_slice_local` (ADR 0010). The sweep and the slots work
  from properties derived from `Op_T` and `Op_V` and from optional declarations; every declaration has a default that is
  correct and may be slow (target of ADR 0018; state in #407). One exception exists today: the setting `gpu_vxb_host`
  is a list of model names. It is to be removed in M5.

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

True today and replaced in M5 (ADR 0018, #407):

- One walker and a group of several walkers take two different device implementations. The one-walker route refuses a
  group, and the group route needs at least two walkers. Replaced in M5 (ADR 0018).
- The vertex-block kernel has its own copy of the acceptance decision, in C++. Replaced in M5 (ADR 0018).
- Observables from a model's own loop are host variants, and device groups refuse them. Replaced in M5 (ADR 0018).
- The group route makes three blocking host transfers per vertex and group: factors, ratios and decisions. Replaced in
  M5 (ADR 0018).

## Correctness

- **Host path bitwise identical** (ADR 0009): every change leaves the output of a host run bit for bit the same
  (same input, seeds, compiler and flags). A refactor that merges duplicated arithmetic is checked with strict flags
  (`-fno-fast-math -ffp-contract=off`, `testsuite/Build.tests/strict_s1.py`) plus identical accept/reject decisions.
  This is the amendment of ADR 0009. It also covers the copies of the physics rules that M5 merges.
- **The host is the reference for verification.** This does not make the CPU code the parent of the GPU code: both are
  defaults of the same slots (ADR 0018).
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
- **Mutation tests** (target of ADR 0018; state in #407): test builds break the acceptance rule, the visit order and the
  visibility of a pending update, one at a time. Each must fail on CPU and GPU, at widths 1 and 4. The runs are not
  forced, because a forced replay hides a wrong acceptance. They are compared with a stored decision record of the
  unbroken CPU code, because CPU and GPU share the broken rule and still agree with each other.
- **Interior slices** (target of ADR 0018; state in #407): the deviation of the Green function is also checked inside a
  stabilisation block. The deviation at the stabilisation points is not taken as a bound for the slices between them.
- **Width one on the CPU** may become at most 5 % slower. If it is slower after tuning inside the slot, the project
  owner is told (ADR 0018).

## Adding a variant or a slot

A variant (trying a speed-up) is added by the steps of [`EXPERIMENT_PROTOCOL.md`](EXPERIMENT_PROTOCOL.md): declare it
next to the code it replaces with status `ACCEL_EXPERIMENTAL`, test it against the host variant through the slot with a
control that must fail, add the start-up cases and, if it touches device data or accept/reject decisions, a replay case;
measure; it becomes `ACCEL_STABLE` only after its tests pass and the measurement shows a gain.

The worked example is `noop`, an experimental variant of `propagate_slice` in `Prog/montecarlo/propagation/Hop_mod.F90`
that calls the host variant, with its cases in `58-slot-propagate.F90` and `accel_startup.py`.

A new slot: copy `slot_propagate_mod.F90`, add it to `Libraries/Modules/Makefile`, the READMEs and the declare/dispatch
lists of `accelerate_mod`. Today the default variant is the first one offered `on_device` in a device build, else the
first. The target is an explicit kind per variant: CPU default, generic offload default or vendor replacement (target of
ADR 0018; state in #407).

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
    walker is reached through the walker. ([0005](../adr/0005-walker-groups.md)) (tightened by rule 25)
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

## Rules: One sweep

New code follows these rules. Existing code that breaks them is brought into line in M5
([#407](https://github.com/luisthremer/ALF/issues/407)).

24. One shell holds the order of all steps. It contains no test on width, hardware, vendor or model.
    ([0018](../adr/0018-one-universal-sweep.md))
25. Every slot takes a group of $N \ge 1$ walkers through a group context that owns the state and scratch of that group.
    A slot variant keeps no module-wide state. ([0018](../adr/0018-one-universal-sweep.md))
26. Every slot has a CPU default and a generic OpenMP-offload default. Vendor kernels replace numerical work only.
    ([0018](../adr/0018-one-universal-sweep.md))
27. Each physics rule has one home: acceptance weight, phase, ratio assembly, visit order, measurement schedule and
    measurement weights. A backend copies none of them. ([0018](../adr/0018-one-universal-sweep.md))
28. No model name in the sweep, a slot, a kernel or a fast path, only properties.
    ([0018](../adr/0018-one-universal-sweep.md))
29. A feature that does not suit groups or a device runs through the same sweep on a slow default; the reason and the
    cost are shown to the owner, who decides what happens to it. A refusal is temporary: it stops with a clear message
    and an issue number. ([0018](../adr/0018-one-universal-sweep.md))
30. Width one on the CPU becomes at most 5 % slower than before the rewrite; a larger loss that remains after tuning
    inside the slot is reported to the owner. This is the owner's bound for M5 and narrows rule 4 for this one case.
    ([0018](../adr/0018-one-universal-sweep.md))
31. A speed-up is chosen automatically from a property and the size, and keeps a general route behind it.
    ([0018](../adr/0018-one-universal-sweep.md))

# Part 3: Architecture decisions

- [0012 · Walker state and measurements](../adr/0012-walker-state-ownership.md)
- [0013 · Resident device groups](../adr/0013-resident-walker-batching.md)
- [0014 · Random streams and restarts](../adr/0014-random-stream-continuity.md)
- [0015 · Continue from the published set](../adr/0015-continue-from-the-published-set.md)
- [0017 · Import a configuration in the same folder](../adr/0017-import-in-the-same-folder.md)
- [0018 · One universal sweep](../adr/0018-one-universal-sweep.md)

Decisions 0012–0014 define the target of
[Phase A](https://github.com/luisthremer/ALF/issues/339) and
[Phase B](https://github.com/luisthremer/ALF/issues/340). The code map describes the implementation.
The supported combinations remain those declared and checked at setup.

## Random streams under ADR 0014

### Philox4x32-10, stream version 1

A stream belongs to one persistent pair `(parameter_group, logical_id)`. Both are integers in
`[0, 2^31-1]`. Assign the group number to the named parameter set and the ID within that set once,
before placement. Carry both with the walker. Reject missing or duplicate owners across the complete
requested inventory, even for different seeds. Check bounds before narrowing. A new job with the
same tuple deliberately reproduces the stream. Independent jobs must reserve distinct tuples.

For a fresh Philox stream take the **value** of the seed line, a signed integer in
`[-2^31, 2^31-1]`. Zero is literal. In the run root, `seeds` has one integer per line. Lines
start at 1, groups and logical IDs at 0. Let `R` be the total number of MPI ranks (1 in serial),
`m` the ranks per parameter set and `w = N_walkers` the walkers per rank. Walker `j` of rank
`r` within group `g` has ID `i = r*w + j`.

- With one walker per rank, `Set_Random_number_Generator` distributes seeds in descending
  **world** rank order. Read line `R - (g*m + i)`. With two sets on one rank each, group 0
  takes line 2 and group 1 takes line 1. Tempering and parallel parameter sets require `w = 1`.
- With several walkers per rank, there is one group (`g = 0`, `m = R`). `Chain_seed` reads
  line `m*w - i`. Two ranks with two walkers each take lines 4, 3 and 2, 1 respectively.

For an import use the same mapping with new seeds. Continuation restores the saved stream.
Once the seed is assigned, only the value, group and ID enter the mapping. Moving a walker
between ranks or lanes preserves its pair. Renaming a file cannot change a v2 record's pair.

All tuples below are in array order, starting at index zero, independent of byte order. Each word
is an unsigned integer in `[0, 2^32-1]`. Use nonnegative signed 64-bit storage on the host. For a
fresh stream set

```text
K = (seed modulo 2^32, 0)
C = (0, 0, logical_id, parameter_group)
p = 0
has_spare = false
spare = +0.0
```

The pair `(C2,C3)` is immutable. The low two words address exactly `2^64` blocks for that pair,
with C0 least significant. Distinct owners cannot share a counter because at least one immutable
word differs. Distinct seeds have distinct K0 since the source interval spans exactly one residue
system. Thus the sets of (key, counter) inputs are disjoint. This proves separation of addresses.
Individual random values can coincide. The standalone block primitive also accepts arbitrary
four-word counters and two-word keys for [Random123 known answers](https://github.com/DEShawResearch/random123/blob/main/tests/kat_vectors).

Compute a block on copies of C and K, with hexadecimal constants as in
[Random123 Philox](https://github.com/DEShawResearch/random123/blob/main/include/Random123/philox.h).
Use simultaneous assignment and bitwise XOR. Every block starts with the original key.

```text
x = C
k = K
for r = 1..10
    (h0,l0) = high_and_low_32(D2511F53 * x0)
    (h1,l1) = high_and_low_32(CD9E8D57 * x2)
    x = (h1 xor x1 xor k0, l1, h0 xor x3 xor k1, l0)
    if r < 10
        k = ((k0 + 9E3779B9) modulo 2^32, (k1 + BB67AE85) modulo 2^32)
return (x0,x1,x2,x3)
```

For example, split each factor into high and low base-`B=2^16` digits, with low digits a0 and b0.
Set `t=a0*b0` and `u=a1*b0+a0*b1+floor(t/B)`. Return `(a1*b1+floor(u/B), (u mod B)*B+t mod B)`,
where the last sum means `((u mod B)*B)+(t mod B)`. Each intermediate is below `2^33`.
Never form a full unsigned product in signed 64-bit arithmetic or rely on signed wraparound.

### Draw order and continuation

C addresses the **current** block. Position p is the index of its next word, 0 through 3.
Only the exhausted final block can have p = 4. Generate or reconstruct the block from (K,C).
Advance immediately after word 3, including on an exact block boundary.

```text
word()
    require p < 4
    result = block(K,C)[p]
    p = p + 1
    if p == 4 and (C0,C1) != (FFFFFFFF,FFFFFFFF)
        if C0 == FFFFFFFF
            C0 = 0
            C1 = C1 + 1
        else
            C0 = C0 + 1
        p = 0
    return result

uniform()
    require 2 words available
    a = word()
    b = word()
    j = a * 2^20 + floor(b / 2^12)
    return (2*j + 1) * 2^-53

gaussian()
    if has_spare
        result = spare
        (has_spare,spare) = (false,+0.0)
        return result
    require 4 words available
    u = uniform()
    v = uniform()
    radius = sqrt(-2 * log(u))
    angle = 6.283185307179586 * v
    (has_spare,spare) = (true,radius * sin(angle))
    return radius * cos(angle)
```

The 52-bit midpoint conversion gives exactly representable binary64 values from `2^-53` through
`1-2^-53`. For integer choice require `1 <= n <= 2^31-1` and use one uniform, returning
`1 + min(n-1, floor(n*uniform()))` with a binary64 product and a wide integer conversion.
No other operation consumes or discards a Gaussian spare. Preflight each request before advancing.
At the final block require at least the requested number of remaining words. A saved spare is
available even after exhaustion. No wrap, partial failed draw, implicit reseed or carry into C2.
Compare words, uniform bits, positions and restored spare bits exactly. For freshly computed
Gaussian values require finite binary64 and absolute error at most `2^-44` against a high-precision
evaluation of the specified transform with the binary64 angle constant. This allows for argument
rounding and elementary functions at radius below 9. It grants no tolerance for stream drift or
simulation outputs. Apply ADR 0009 and the existing device rule to those outputs separately.

Use a single ordered sequence per owner, starting with model and field initialisation. Do not rewind
Philox after model draws. Execute proposal draws in algorithm order. A skipped decision consumes
no acceptance uniform. At a reached decision draw once, even on rejection or forced replay. A
prepared ticket already owns that draw. Retire it exactly once in order, checking owner, generation
and ordinal. Neither rollback of fields nor replay restores consumed random numbers. The event
position counts scalar uniforms (two for an uncached Gaussian, zero for a spare) independently of
the raw cursor. Guard signed event and ticket counters before overflow. These counters do not
define the block address.

**Example.** Seed 0, group 0, ID 0 start at key `(00000000,00000000)` and the zero counter.
The first block is `6627e8d5 e169c58d bc57ac4c 9b00dbd8`. A proposal uniform uses the first
two words and leaves p = 2. If its gate skips acceptance, a snapshot there resumes at `bc57ac4c`.
If the gate opens, the acceptance uniform uses the last two words and leaves C = (1,0,0,0),
p = 0, even on rejection. In the skipped case a Gaussian now uses the last pair of block 0
and the first pair of block 1. Save C = (1,0,0,0), p = 2, the sine result and its valid bit.
After restore a uniform consumes the last pair of block 1. The next Gaussian returns that saved
sine without moving C = (2,0,0,0), p = 0. The uniform count is four.

**Checkpoint invariants.** The key is `(K0,0)` and the counter is
`(C0,C1,walker_id,parameter_group)`, with every word in `[0,2^32-1]`. Require ten rounds,
`p` in 0 through 3, or `p = 4` only with `C0 = C1 = FFFFFFFF` (hex). The spare is finite and
has the positive-zero bit pattern when the flag is 0. `rng/position` is a separate signed
64-bit count, initially zero. A uniform increments it by one, a new Gaussian pair by two,
and consuming the spare by zero. Raw word probes advance only the cursor.

For a fresh stream consuming only whole two-word uniforms, before exhaustion,
`C0 + 2^32*C1 = floor(position/2)` and `p = 2*(position mod 2)`. This describes ordinary run
output. A reader checks that `position` is nonnegative, with no parity or equality check
against the cursor. Restore both as recorded. The next word depends on `K,C,p` alone.

### State boundary and generator selection

- Keep the explicit `Random_Wrap` interface in `common` with no dependency on acceleration.
  Callers hold one live handle per owner. Only export or replace it when all prepared decisions
  are retired. In-memory state version 1 includes algorithm, stream version, owner, scalar
  position and the complete
  algorithm payload. Invalidate old tickets on install. Validate a staged record against the
  expected owner before replacing anything. Reject unknown versions, algorithms, lengths, ranges,
  nonfinite spares, inconsistent key layout, counter prefix or cursor and incompatible runtimes.
  Failure leaves the live handle unchanged.
- For Philox save rounds (10), original key, current counter, p, spare flag and exact binary64
  spare (positive zero when absent). A cached block is redundant. For Fortran preserve the full
  native vector and its length for the same runtime. Legacy file restore resets the diagnostic
  position. Pass every saved word, including a leading zero, through native PUT/GET without seed
  expansion. Fresh Fortran retains the historical zero substitution, expansion, descending world
  distribution for one walker per process, `Chain_seed` order for several, second fresh start after
  model setup, scalar intrinsic draws and cosine-only Box–Muller without a spare. Keep the
  serialized intrinsic adapter and the handle-free Analysis entry points.
- The acceleration setting `rng` accepts `auto`, `fortran` and `philox`. Fresh `auto` uses Fortran on
  every backend. Continuation uses the saved generator and complete state. Fail on conflict or
  incompatible inventories before advancing any owner. A generator request never implies an import.
  For Philox, `Philox_check` checks the field types, model description, update scheme and
  backend. CPU builds and individual walkers with `GPU=host` support types 1 to 4, MPI,
  tempering and parallel parameter sets, projector, Propose_S0, sequential, global and
  global-tau moves, Langevin, HMC and global MALA. Sequential and global-tau MALA use
  host sweeps, so strict device coverage still refuses them. For Philox with
  sequential sweeps and device forces, HMC or global MALA rebuilds the stack at the first
  sweep of each bin so restart and uninterrupted proposals see the same inputs.
  Resident groups and the `GPU=nvidia` device path require a serial build and plain
  sequential sweeps at finite temperature. See
  `testsuite/Prog.tests/restart_philox.py` for the whole-run checks. A backend states what its
  checks cover as limits that `Philox_check` reads: `philox` (no Philox), `philox_builds` (only
  builds without tempering, parallel parameter sets, HDF5, STAB1/2/3 and LOG) and
  `philox_individual` (on the device path, individual walkers only with plain sequential sweeps in serial
  builds; fields of type 4, continuous fields and MALA not even with `gpu_disable`).
  `GPU=intel` declares `philox_builds`: single walkers run as with `GPU=host`, in serial and MPI
  builds. On the Intel Max 1550 (#421) a build with `Devel` gives wrong results on the device with
  either generator (ifx run-time checks in offloaded code; jobs 580743 and 580863), so the device
  evidence has to come from `DEBUG` and production builds. That evidence is the whole-run cases
  `restart-philox-device` registers for this backend (Hubbard and Spin_Peierls; sequential sweeps,
  projector, `Propose_S0`, global moves, Langevin, HMC and the MALA kinds; fresh start and restart;
  serial and 2 ranks), device against the host variant: job 580879 in the production build, job
  580878 in the `DEBUG` build with the host decisions replayed, after job 580863 (three cases). The
  limit sees the build options, not the model or the kind of start, so it is wider than what ran:
  other models, `Sequential_scheme = "auto"`, an import or a changed `Nwrap` with anything but
  Hubbard Mz sequential sweeps, more than 2 ranks, a `REPLAY` build with one walker, a build that
  is not compiled ahead of time for the card and other Intel cards are open without a run; no
  NVIDIA card was run.
  Several walkers per process follow the same pattern in `gpu_state_mod`: the limits `walkers` (none),
  `walkers_builds` (only serial builds with plain files and the default stabilisation) and
  `walkers_plain` (without resident groups only plain sequential sweeps at finite temperature with the
  scheme `standard` and discrete fields on single sites, `plain_sweeps`; the resident route refuses everything
  else itself). Every start asks them in `Setup_walker_fields`, before the generator is selected and the
  start is accepted, and the device set-up asks again. `GPU=intel` declares the last two (#402),
  run on the Max 1550 with `DEBUG` and `REPLAY` builds and the Hubbard model (Mz and SU(2)) only.
  An import into Philox refuses only the key of its direct source; no list of ancestors is stored. The user
  must not return to seeds used earlier in the chain; equal source and equal new seeds give equal runs.
- Bind this payload to validated fields, caches and identity, with separate file format,
  algorithm, state version and Fortran runtime metadata. Legacy files cannot prove the originating
  runtime or a remapped identity. All ranks must agree on the entire inventory before installation.
  Map one state per owner, preserve partially used blocks and spare bits, and complete
  pending decisions and transfers before export. Neither placement nor vectorisation may reorder
  requests within an owner. Changing this stream definition requires a new stream version.

### Version 2 restart record

Both readers stage a `restart_record_t` from `restart_schema_mod`. Obtain the expected
`restart_target_t` independently from model setup and the requested owner mapping. Never fill
it from file metadata. The target describes one owner, vertex types in operator order, time
extent, model identity and the required cache identity and length. Model identity must cover
the model, parameters, operator order, field protocols and update settings affecting continuation.
Cache identity includes its layout version and dependencies. Compare the complete canonical bytes
including their length, subject to the [`Nwrap` rule](#model-and-cache-identities) for restart sets.
Equal array sizes alone prove neither identity. ALF refuses exact
continuation for a model without sufficient metadata or a check for its required cache.

Use the following order in text and the same names at the HDF5 root or in its `rng` group.
The first text line is exactly `#ALF_RESTART 2`. The HDF5 root has a scalar `H5T_STD_I64LE` attribute
`restart_version` equal to 2. Each name below denotes a separate dataset. A slash denotes
membership in the sole group `rng` and is a literal character of the text label. The reader records its
encoding in memory (1 text, 2 HDF5). Only the header sets the format version.

| Entries in order | Contents |
|---|---|
| `walker_id parameter_group` | Persistent pair, stored once in `rng%logical_id` and `rng%parameter_group`. |
| `generation bins sweeps equal_count tau_count` | Positive publication generation, completed bins, completed sweeps and cumulative equal-time and time-displaced measurement counts. Counts are nonnegative per owner at a complete bin boundary. |
| `n_op n_time cache_length model_id` | Field dimensions (`n_op >= 0`, `n_time = Ltrot > 0`, each below `2^31-1`), cache element count and exact model identity bytes. |
| `cache_id` | Exact cache identity bytes. Omit both this entry and `restart_cache` for zero length. |
| `rng/algorithm rng/state_version rng/stream_version rng/position` | Algorithm 1 Fortran or 2 Philox, independent state and stream versions (both currently 1), nonnegative scalar uniform count. |
| For Philox only, `rng/rounds rng/key rng/counter rng/p rng/has_spare rng/spare` | Ten rounds, two and four unsigned 32-bit values in array order, current block cursor as defined above, flag 0 or 1, exact finite binary64 spare including its sign. Require positive zero when absent. Reconstruct unused words from the key and current block. |
| For Fortran only, `rng/runtime rng/word_bits rng/word_count rng/words` | Bytes of `compiler_version()`, `storage_size(0)` in bits, length from `Get_seed_Len` and that many signed native words. Retain leading zero. The same compiler identity cannot prove an unchanged runtime library. |
| `configuration` | Binary64 real and imaginary pairs, varying operator first, then time. HDF5 shape in C order is `[n_time,n_op,2]`, in Fortran `[2,n_op,n_time]`. Discrete components are exact, even in text. Type 4 has an independent finite imaginary component. |
| `restart_cache` | Finite binary64 vector in the model's declared order, if required. Validate its semantics against the staged fields separately. |

Use signed 64-bit integers on disk for all integer values including flags and unsigned
Philox words. HDF5 types are `H5T_STD_I64LE`, `H5T_IEEE_F64LE` and `H5T_STD_U8LE` for byte
strings. Use scalar dataspaces for scalars and rank-one vectors for keys, counters, native
words, caches and byte strings. Only `configuration` has rank three. Strings have no padding
or terminator. Check stored types, ranks and extents before conversion.
Text uses one ASCII line per name, including a final LF. Separate the label and values
with single spaces, with no leading or trailing whitespace. Emit decimal integers
without leading plus or redundant zeroes, byte strings as uppercase hex pairs and each binary64
as 16 uppercase hex digits of its bit pattern, most significant digit first. The names
`configuration` and `restart_cache` each stand alone followed by one pair or one value per line,
respectively. Require exactly the declared tokens and rows through EOF. Reject unknown, malformed,
duplicate or missing entries, null tokens, invalid flags, conversion losses and trailing data.

Bound record lengths by the known names, required element counts and encoded widths. Before any
allocation compare lengths to setup, the runtime and fixed vector counts in wide integers.
Use `Restart_extents` on external dimensions before narrowing. Bound both byte totals and any
intermediate work buffers, counts and loop indices for the selected API. Guard multiplication,
addition, allocation status and every read and close. A codec error invalidates the whole stage.

For the first walker of the synthetic codec fixture, take group and ID zero, generation 7,
`model_id` = `fixture-A`, `cache_id` = `L4-A`, cache values (1.25, −0.5), three bins, nine sweeps,
18 equal-time and nine time-displaced measurements, vertex types (1,4,2) and four times.
The four time slices, operator 1 to 3 in each, are (1,0), (2,−0.5), (−1,0), then (−1,0), (−2,0.25),
(1,0), then (1,0), (−1,−0.75), (1,0), then (−1,0), (1,0.375), (−1,0).
With zero key and counter, p = 2, position one and no spare the next raw words are
`BC57AC4C 9B00DBD8`. The next uniform has bits `3FE78AF58993601B` and leaves
C = (1,0,0,0), p = 0. See `testsuite/Prog.tests/restart_schema.F90` for the full logical case.

#### Configuration values

The model supplies the vertex type of each operator, constant over time. The record carries
no per-operator type array. Both components must be finite. For v2 and for field imports,
discrete values are exact and either sign of zero counts as zero.

| Type | Real part | Imaginary part | Legacy text row |
|---|---|---|---|
| 1 | ±1 | 0 | integer |
| 2 | ±1 or ±2 | 0 | integer |
| 3 | any finite real | 0 | real |
| 4 | ±1 or ±2 | any finite real | `(real,real)` |

For `n_op = 0` the v2 text label `configuration` still appears, with no rows. The v2 HDF5
dataset still exists with shape `[n_time,0,2]`. Legacy writers omit the field rows or dataset.

#### Model and cache identities

Compare both identities byte for byte with those built at setup. Only when continuing a
restart set may the positive decimal value of `q:nwrap` differ. Every walker in a parameter
group must have the same saved value. Refuse any other change to a stored model or update
parameter, even alongside `Nwrap`. Support for more general parameter changes remains open (#423).

On a change, the group root writes a warning with both values to `info` after collective
acceptance. Restore the fields and random streams. Validate the cache as usual, then discard
the forces and determinants. Keep the last Langevin step because it weights the preceding
move. Build the stabilisation points and stacks with the new interval as at any start.
Publish the current identity. Publication readback still requires an exact match.

The following describes the production writer.
`model_id` is ASCII with one LF after **every** line. Order and repeated keys matter.

1. `ALF-model/1`, then `ham=<Hamiltonian name>`.
2. The model's parameters, in the order generated by `Prog/parse_ham_mod.py`, use lower-case
   keys `p:<namelist>.<parameter>`. A typed line is `key=tag:value`. Tag `i` means decimal
   integer, `l` means `T` or `F`, `r` means 16 uppercase hex digits of binary64 bits, and `s`
   means two uppercase hex digits per character after trimming trailing spaces. Arrays give
   one line per element, appending `(1)`, `(2)`, ... to the key. Examples include
   `p:var_lattice.l1=i:4` and `p:var_model_generic.dtau=r:3FB999999999999A`.
3. Typed `dims(1)` through `dims(7)` give `Ndim, N_SUN, N_FL, Ltrot, size(Op_V,1),
   size(Op_T,1), Thtrot`. Then come `projector`, `symm`, one `calc_fl` per flavour,
   `q:` update settings in `Add_update_settings` order, and for tempering or parallel parameter sets the `t:`
   settings `parallel_params`, `n_exchange_steps`, `n_tempering_frequency`, `tempering_calc_det`
   and `mpi_per_parameter_set`.
4. `ops=<16 uppercase hex digits>` is the FNV-1a 64 digest defined below. Its input consists
   of native bytes of signed int64 integers and complex binary64 values (real then imaginary).
   Visit all `Op_T` then all `Op_V`, flavour outermost, operator innermost. For each, feed
   `N`, then for `Op_V` only `type` and `Flip_protocol`. For each column `j` feed `P(j)` and
   the column `O(:,j)` in row order over the first `N` entries. Then feed `g`, `alpha` and,
   for `Op_V` if allocated, the entries of `g_t`. For a projector append the paired left
   and right trial wave function entries, flavour, column, then row, left before right.

For `Add_update_settings` in `Prog/init/model_identity_mod.F90`, read the table top to bottom,
including only rows whose conditions hold. Prefix each key with `q:`. For example, the
two limits on the sequential sweep are `q:nt_sequential(1)` and `q:nt_sequential(2)`.

| Condition | Keys in order |
|---|---|
| Always | `nwrap`, `sequential`, `global_moves`, `langevin`, `hmc`, `global_mala_moves` |
| Global moves | `n_global` |
| Sequential | `propose_s0`, `nt_sequential(1)`, `nt_sequential(2)`, `global_tau_moves` |
| Sequential with global tau moves | `n_global_tau` |
| Sequential | `sequential_mala` |
| Sequential with sequential MALA | `max_force_mala_sequential`, `delta_t_mala_sequential` |
| Sequential | `global_tau_mala_moves` |
| Sequential with global tau MALA | `n_global_tau_mala`, `max_force_mala_global_tau`, `delta_t_mala_global_tau` |
| Type 3 or 4 present and either sequential or global moves | `amplitude` |
| Langevin or HMC | `delta_t_langevin_hmc` |
| Langevin | `max_force` |
| HMC | `n_hmc_sweeps` |
| HMC or global MALA | `leapfrog_steps` |
| Global MALA | `n_global_mala_sweeps`, `max_force_mala_global`, `delta_t_mala_global` |
| Langevin, HMC or any MALA scheme | `ltau` |

`cache_id` is ASCII on one line **without** an LF. The following is an actual example.

```text
ALF-cache/1 main=hmc mala=T nop=4 nt=10 ndim=4 nfl=2 step=F
```

Use exactly this order and one blank between words. `main` is `langevin` or `hmc`, `mala` is
`T` for HMC with global MALA and `F` otherwise. The four decimal integers are `n_op`, `n_time`,
`Ndim` and `N_FL`, respectively. Only Langevin sets `step=T`.

#### Layout of `restart_cache`

The vector holds binary64 values. Without Langevin or HMC, including global MALA alone,
`cache_length = 0` and both cache entries are absent. For other runs define the following blocks.

* A force block of length `F = 1 + 2*n_op*n_time` starts with a validity flag. A valid block
  starts with `1 + Ltau`, then all real parts of `Forces`, then all imaginary parts. Within
  each part, vary operator first, then time.
* A determinant block of length `D = Ndim*N_FL + 2*N_FL` contains `Det_vec_old(Ndim,N_FL)`
  in Fortran order (first index fastest), then all real parts of `Phase_Det_old(N_FL)`,
  then all imaginary parts. There is no second flag.

A zero flag means the writer fills that whole force block and its associated determinant
block, if any, with zeroes. This includes both pairs in the mixed HMC and global MALA case.
The adaptive step is separate from the flag. The order and lengths below follow
`Langevin_HMC_cache_pack` and `Set_publish_walkers`.

| Run | Contents in order | v2 length |
|---|---|---|
| Langevin | force block, adaptive step | `F + 1` |
| HMC | force block, determinant block | `F + D` |
| HMC with global MALA | HMC pair followed by the MALA pair | `2*(F + D)` |

For the example above, `F = 81`, `D = 12` and the vector has 186 values. Legacy caches have
the same layout except that the Langevin step is stored separately.

### Legacy (version 1) checkpoints

There is no header or manifest. Each walker has a `confout_<id>` or `confout_<id>.h5` file,
renamed to `confin_<id>` or `confin_<id>.h5` for continuation. The file supplies no model,
walker ID, version, runtime, stream position or progress counters. Determine dimensions,
vertex types and the number `K` of native Fortran seed words independently. Use
`random_seed(size=K)` from the matching runtime (8 words in the GNU 14.2 samples).

**Text.** Lines end in LF. On input CRLF and a final line without a newline are also accepted.
Treat tabs as spaces, skip blank lines and trim surrounding spaces. A seed line must be shorter
than `max(256,32*K)` characters and all other lines shorter than 256, before trimming.
An integer is one or more decimal digits with optional leading sign, in default-integer range.
A real matches the following expression and must convert to finite binary64. Preserve signed zero.

```text
[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([EeDd][+-]?[0-9]+|[+-][0-9]+)?
```

1. Read exactly `K` integers over one or more lines, separated by whitespace or commas.
   A token `r*v` repeats integer `v` a positive, unsigned decimal number `r` of times.
   Reject empty comma items, trailing commas and extra values on the last seed line.
2. Read exactly `n_time*n_op` field rows, time outermost and operator innermost, using the
   table above. A type 4 pair has parentheses and one comma, with optional spaces around
   each real. There is no label before the first field.
3. Optionally read the literal line `#restart_cache`, a nonnegative integer count on its own
   line and exactly that many real rows, one value each. The writer uses `ES25.17E3`.
   No other nonblank line may follow.

The plain continuation reader also recognises optionally signed `NaN`, `Inf` and `Infinity`
in cache rows (case insensitive, subject to runtime conversion). A nonfinite or wrong-sized
cache cannot be reused. The staged legacy reader requires a finite cache of length zero or
the expected length when present. An import discards a finite cache of any supported length.
For ordinary legacy continuation `Fields_test` retains its existing `1e-8` checks on magnitudes
and imaginary parts for types 1 and 2, and on the real magnitude for type 4.

**HDF5.** The root holds only the following datasets, with no attributes, subgroups, aliases,
soft links or external links. Shapes use C order.

| Name | Writer | Additional input accepted |
|---|---|---|
| `seed` | `[K]` signed native integers | Either byte order, signed or unsigned integer storage up to 8 bytes if every word fits the signed native range. |
| `configuration` | `[n_time,n_op,2]` binary64, real then imaginary, omitted for zero operators | A real `[n_time,n_op]` dataset supplies imaginary zero. A matching empty dataset is allowed for zero operators. |
| `restart_cache` | Optional rank-one binary64 vector | Same order as the text cache, with the length given by the extent. |

### Text staging

`restart_text_mod` exposes `Restart_read_text(path,target,record,ok)` and
`Restart_write_text(path,target,record,ok)`. Supply a `restart_target_t` from setup. Both text and HDF5
readers take an allocatable scalar `restart_record_t` as the destination. Check allocation of
a private record and transfer the whole scalar with `move_alloc` only after consuming the file,
validating it and closing successfully. A failed read leaves an unallocated destination
unallocated and a populated destination unchanged, including all nested strings and arrays.
For implicit v1 the runtime and owner come from the current environment and file mapping.
The event count starts at zero and the progress fields remain unknown. A missing cache stays
unallocated. A nonempty staged cache must match the expected length. A separate model decision
must establish whether an absent or legacy cache can be reconstructed.

A writer takes an unused path, creates it exclusively and reads back the complete file after
flush and close. A false result invalidates the candidate even if a partial file exists.
The caller owns cleanup, durability and publication. Only legacy input permits a final line
without a newline. A new stage requires all line endings. Legacy text omits the imaginary
zero for field types 1–3. Readback checks all stored bits, including the signs of other zeros.
For plain output, `Fields_mod` writes and checks a new sibling file before replacing a stale
temporary name or the destination. For a restart set, `restart_set_mod` stages the numbered file.

### HDF5 staging

`io_adapter_mod` exposes `Restart_read_hdf5(path,target,record,ok)` and
`Restart_write_hdf5(path,target,record,ok)` with the same destination and caller duties as the
text interface above. The code is its submodule `io_adapter_restart_smod`; both refuse in a
build without HDF5. A file with a `restart_version` attribute is read as v2 only. A link of
that name, or an `rng` link beside no attribute, is never read as legacy.

Every HDF5 status is checked. A record is moved to the caller only after all handles closed and
the record passed validation. The writer creates an unused path exclusively, writes, flushes,
closes, reads the file back and compares every bit. The v2 reader requires the exact set of
members, types and extents of the layout above, datasets stored in the file itself, and no
soft, external or second hard link. Stored extents are compared with the target before they
size an allocation.

For legacy HDF5, write the datasets listed in [Legacy checkpoints](#legacy-version-1-checkpoints)
under a new `<file>.tmp.<clock>` name, check the readback and rename over `<file>.tmp` and
then `<file>`. A failed create, write, close, readback or rename stops the run and keeps the
previous checkpoint. For v2, `restart_set_mod` uses the same generation and manifest protocol
as for text.

A nonempty dataset is read only if its space status proves it was written (`Restart_h5_written`). One
chunk or contiguous data: anything but "not allocated". HDF5 1.10.6, 1.10.7 and 1.12.1 compare
stored bytes with the raw size and report a complete compressed chunk as "partly allocated"
(1.10.11 and 1.14.6 count chunks). Several chunks: "allocated" only, so those versions
also refuse complete compressed or edge-chunked datasets of several chunks. ALF writes legacy configuration data in one
chunk. Version 2 uses contiguous datasets.

If a real write fails at flush, HDF5 1.14.6 cannot close the file and keeps it open. The caller
gets `ok=.false.`; the production writer then stops the run. Other versions are not tested.

A killed or failed write can leave `confout_*.h5.tmp.<stamp>`. Nothing reads it; delete it.

The `Restart_h5_*` hook and accounting routines exist for the tests only. Their state lives in the
submodule: GCC 12 and 14 do not export a private contained procedure of the parent to it.

### Checkpoint selection and publication

All ranks agree on the presence of `confout.manifest` (M) and `confout.manifest.import`
(I) in the run root (ADRs 0015 and 0017). M selects the published set. When M stands alone,
continuation ignores any old plain inputs. Reject damage, never search by generation
or select a recovery copy automatically. Without either manifest or any recovery copy,
use the plain inventory, with exactly one legacy input per walker, canonical IDs starting
at zero and one encoding per parameter set, or start fresh if no input is present.

Before creating `RUNNING`, probing the parameter directories or setting up the model,
`Set_preflight` checks the manifest, file digests, record headers, walker counts and, for
continuation, the RNG choice collectively. Starts may write `info` and `info_git`. After
model setup, check the full records against the actual field layout. Continuation also
requires the same model and cache layout.

`Restart_inventory` can validate a sparse in-memory target. The production manifest reader
`Set_input_file` requires exactly one record for each pair `(g,i)` in the run, with dense IDs
`0 .. m*w-1` per group. It verifies the folder, length and digest. For continuation,
`Set_read_record` also compares the record's generation and all four progress counters with
the manifest. Require one encoding, generation and bin count across the set, and equal sweep
and measurement counts within each group. All ranks must agree on the start and generator
before installing saved state. Refuse a conflicting request. Only an explicit import takes
the fields and starts fresh streams, caches, adaptation and statistics. For a set, pass
the checked file names to `Stage_field_import`. It validates the source format, owner,
field layout and values without requiring the old model identity, generator choice or
cache layout to match the new run. Check Philox seeds against the immediate source.
The same reader accepts plain inputs for an import without a manifest. Plain continuation
requires legacy records.

#### Import and interruption

For an import from a set, every participating folder must be clear of measurements
(`data.h5`, `*_scal`, `*_eq`, `*_tau`) and plain `confin_<id>` or `confout_<id>` files
(including `.h5`). A script could otherwise promote old output to input for the new run.
After validation and setup, before creating `data.h5` or taking measurements, all ranks
meet. World rank zero renames the old `.previous` and `.start`, if present, to
`confout.manifest.import.previous` and `confout.manifest.import.start` in that order.
It then renames M to I atomically and syncs the run folder. No rank proceeds on failure.
A retry from I syncs again. The old numbered files stay intact through the first durable
publication. With plain output the user keeps the backup until explicitly retiring it.

This order keeps the missing-manifest check intact. If M is missing beside an active
`.previous` or `.start`, refuse even if I exists. Once M has become I, neither old copy
can be mistaken for a checkpoint of the new run. If M still exists alone, an accepted
continuation restores each copy to its original name and syncs the folder. An accepted
import completes the moves instead. Before moving either copy, reject a dangling
backup or a pair with both names occupied. Neither direction overwrites a backup.
An ordinary continuation with no import backups keeps the ADR 0015 behaviour.
It treats a dangling `.previous` or `.start` link as absent and replaces it on publication.

The table covers a process kill at each change of state. The suffixes below are relative
to M. Both old and shipped move scripts act only on plain files. Assume the run has stopped,
the user has checked measurements against the last bin and removed any stale `RUNNING`.
A switch on requires new seeds and no measurement output in any participating folder.

| State on disk after interruption | Switch off | Switch on |
|---|---|---|
| Old M, before either backup move | Continue M. | Import M after clearing plain files. |
| M, after moving `.previous` or `.start` aside | Restore either or both copies and continue M. | Finish setting copies aside and import M. |
| M, partway through restoring copies or at the following directory sync | Finish restoring and continue M. | A continuation can already have created `data.h5`. Move it away before importing M. |
| I, before or after directory sync or during setup cleanup, no plain or measurement files | Refuse, never start fresh. | Retry I. |
| I, after creating `data.h5` or appending measurements, before the first checkpoint | Refuse without plain input. | Refuse until measurements are moved away. |
| I, during numbered file writes, file or directory sync, the vote, or writing or syncing the temporary M | Refuse without plain input. | Ignore unfinished generations. Retry I after clearing measurements. |
| New M and I, before or after directory sync | Continue M and finish rotation. | Refuse and request switch off. |
| M and I, during pruning or after removal of either old backup | Finish rotation and continue M. | Refuse and request switch off. |
| New M, I renamed to `.start`, before or after directory sync | Continue M. | Refuse while measurements remain. A subsequent clean import uses M. |
| I, plain write marker present, before the first walker rename, between walkers, during step update or before marker removal | Refuse even after the script. | Retry I only after clearing measurements and all plain files. |
| I, marker removed, plain output present or only partly moved | Refuse. Check the bin and finish `out_to_in` first. | Refuse. Plain output can be newer. |
| I, complete plain inputs after a move, no marker or plain output | Continue the plain inputs. | Refuse even with measurements removed. Import the newer inputs separately or retire I first. |
| I, next bin appended before the plain write marker, earlier complete input or output | Check for a repeated bin and move any complete output before continuing. | Refuse beside plain files or measurements. |
| M missing beside an active backup, both M and I missing beside an import backup, or a duplicate or dangling backup before a move | Refuse. | Refuse. |
| Both manifests with plain files, active recovery copies or M no newer than I | Refuse ambiguous rotation. | Refuse. |

**Why the plain marker is needed.** After a Fortran import, the script moves walkers 0
and 1 to `confin_0` and `confin_1`. A continuation advances both walkers and appends a
bin. It replaces `confout_0` and dies before replacing `confout_1`. An old job runs
`out_to_in.sh` and moves only walker 0 over its input. There are now two valid inputs
and no outputs, exactly the names of a complete move, but walker 1 is one bin behind.
The same problem occurs if a later bin partly replaces an earlier bin's outputs.
Neither the inventory nor a check for remaining output can detect this.

While I is retained, each group root creates `confout.import.partial` in its own folder
before any walker replaces output. The writers agree on creation and wait for all
checkpoints and any Langevin step records before removing the marker. Synchronisation
covers the world except for independent parallel parameter sets, which use their group.
A failed bin exits before marker creation. A kill or error during a write leaves the
marker intentionally. At restart, a marker in any group blocks plain continuation for
all groups, including those that finished writing. Neither move script matches it.
An accepted retry from I removes it before starting either generator, after rejecting
any remaining plain files and measurements. Ordinary plain runs never inspect, create
or remove it. This guard covers process interruption only. It cannot undo a measurement
append or guarantee durability of plain files after power loss.

For a retry from I, move unfinished measurements and plain files away. To go back instead,
set aside the new run's files including any partial marker, restore the original parameters
and measurements, switch import off and run `mv confout.manifest.import confout.manifest`.
To retire I after a verified plain restart, archive the numbered files named by I and
its two backups, then the backups, then I last. Preserve any files another manifest names.
With no remaining manifests or backups an empty plain inventory starts fresh.
For a separate import copy just M and its listed files unchanged, preserving parameter
folders, or supply plain inputs alone.

#### Progress and publication

`equal_count` counts equal-time measurement calls. `tau_count` counts time-displaced passes
regardless of the number of displacements. Both count scheduled events independently of sign
or acceptance. At publication, `Check_counters` requires the four counters to equal the
values restored at startup plus the increments that the measurement schedule of the run
(`measure_schedule_mod`, `Measure_per_sweep`) gives for the number of completed bins and sweeps.
The sweep reads the same schedule, so this check finds a skipped or repeated measurement but not a
wrong schedule; the test `88-measure-schedule` compares the schedule with counts worked out by hand. A difference stops publication. At startup
require nonnegative counts, `bins <= sweeps`, zero measurement counts for zero sweeps and
`tau_count <= 2*sweeps`. The current `NSweep` and measurement interval need not describe
earlier segments.

Publish v2 for Philox and for continuation of any v2 set. A Fortran import writes legacy
checkpoints. Run all parameter sets publishing together with equal effective `NBin` and
coordinate the `CPU_MAX` stop across ranks. A malformed manifest, including either recovery
copy, blocks publication. The generation of a damaged copy cannot be trusted.

1. For the first publication take one more than the maximum of zero, the generation being
   continued and those in `confout.manifest`, `.import`, `.previous`, `.start`,
   `.import.previous` and `.import.start`. Then increment
   by one per completed bin. Only the manifest commits a generation.
2. After measurement output and the bin checks, stage each numbered file, replacing any
   unfinished file at the chosen name. Check creation, writes, flush, close and readback.
   Sync each file and its folder. All ranks vote before the manifest changes.
3. World rank zero computes lengths and digests. Remove obsolete files while the old
   `.previous` still names them, protecting the current and saved start generations.
   Skip pruning if only `.import` exists. Copy the current manifest, if present, to
   `confout.manifest.previous`. On the first publication also stage the same bytes for
   `confout.manifest.start`.
4. Publish `confout.manifest` by atomic rename and sync its directory. Until the rename,
   any old current manifest selects the checkpoint. After it, the new one does.
5. On the first publication after an import, prune the files of `.import.previous` and
   `.import.start` while each copy still names them. Protect the generations of both M
   and I. Remove each obsolete copy after pruning it, then rename I to `.start` and
   sync the directory. All these steps can
   be repeated after a kill. The next accepted continuation with both manifests first
   syncs the directory and finishes this rotation before publishing again.
6. On the first publication of an ordinary continuation, retire the preceding segment's start files while
   `.start` still names them. Protect both the newly committed generation and this segment's
   input, which `.previous` now names. Rename the staged start copy to `.start` and sync the
   directory. All manifest replacements use synced, checked temporary files. Report the
   result to all ranks.

A kill during pruning can leave an obsolete backup incomplete. During ordinary rotation,
`.previous` holds the start of this segment until `.start` takes over. Check completeness
and bin numbers before restoring either copy. With ALF stopped, use
`mv confout.manifest.previous confout.manifest` for one checkpoint back or
`mv confout.manifest.start confout.manifest` for the segment's input. Both commands leave
all later measurement bins on disk. Restore matching measurements or move them aside.

### Restart set files, byte by byte

`Prog/init/restart_set_mod.F90` writes the manifest. Its version number (1) is independent
of the [walker record version](#version-2-restart-record) (2). The manifest and step record
are ASCII with LF after every line, no trailing blanks and no bytes after the final LF.

**`confout.manifest`** lives in the run root. The recovery copies and `.import` use the same bytes.

```text
ALF-restart-manifest 1
owner <group> <id> <generation> <folder> <suffix> <bytes> <digest> <bins> <sweeps> <equal> <tau>
end
```

One `owner` line per walker of the run, fields separated by one blank, in this order:

| Field | Form |
|---|---|
| `group`, `id` | parameter group and logical walker ID, decimal without leading zeros |
| `generation` | publication number, decimal, at least 1; the same on every line |
| `folder` | `.`, or the parameter set's folder such as `Temp_0` (no blank, no slash at the end) |
| `suffix` | `-` for a text file, `h5` for HDF5 |
| `bytes` | size of the file in bytes, decimal |
| `digest` | 16 hexadecimal digits, upper case, zero-padded |
| `bins`, `sweeps`, `equal`, `tau` | the walker's completed bins, sweeps, equal-time and time-displaced measurement counts, decimal |

The order of the `owner` lines carries no meaning. The folder is `.` for an ordinary run
and `Temp_<group>` for tempering and parallel parameter sets. Use decimal IDs and generations
without padding. For the current manifest, I and their backups the path is
`<folder>/confout_<id>.g<generation>[.h5]`. The suffix selects the extension.

**Digest.** Use 64-bit FNV-1a over all file bytes. Start with `h = CBF29CE484222325`. For each
byte `b`, `h = ((h xor b) * 00000100000001B3) mod 2^64`. Example: the four bytes `41 4C 46 0A`
(`ALF` and LF) give, after each byte, `AF63FC4C860222EC`, `09085607B5A0D5E0`, `F9FFD519A04B0912`,
`18C0328B5F8073C8`. A manifest naming such a file (not a valid checkpoint, only an example for the
digest) reads:

```text
ALF-restart-manifest 1
owner 0 0 1 . - 4 18C0328B5F8073C8 1 1 1 0
end
```

The manifest holds no identity of the run: files of two runs with the same owners and generations are
told apart only by size and digest.

#### Legacy Langevin step record

`Prog/init/langevin_step_mod.F90` writes `Langevin_step_<id>` in the walker's folder
(127 bytes). A Langevin run publishing restart sets writes no such record. Its adaptive
step is the last value of `restart_cache`.

```text
ALF-Langevin-step 1
start <digest> <step>
checkpoint <digest> <step>
end
```

`<digest>` occupies 16 characters. Use the same digest over the full bytes of
`confin_<id>[.h5]` for `start` and of `confout_<id>[.h5]` for `checkpoint`. A missing
entry uses `none` followed by 12 blanks. The following separator is one additional blank.
`<step>` takes 25 characters in Fortran `es25.17e3` format (one blank, one digit, point,
17 digits, `E`, sign and three digits, for example ` 1.00000000000000006E-001`). A step
associated with a digest must be finite and positive.

Before the first bin, write the starting input and its step, retaining the previous
checkpoint entry if valid. An import skips this write and carries over neither entry.
After each plain output rename, replace the step record through a checked temporary file
and rename. A failed sync alone is nonfatal for this legacy record. A kill between the
two renames can leave the new output without a matching step.

On continuation compare the actual input digest with `checkpoint` first, then `start`.
Refuse a damaged record or a match with neither entry. The original input can still
match `start` until the script overwrites it. Only a missing record permits use of
`Langevin_time_steps`, with one finite positive step per world rank in ascending rank order.

# Part 4: why ALF has one sweep for CPU and GPU

This part explains how the design in [ADR 0018](../adr/0018-one-universal-sweep.md) came about. It is a summary, not a
transcript. The rules themselves are in the ADR and in Part 2. Quotes are the project owner's words.

## The problem

Computing centres are moving to GPUs. A Monte Carlo code that runs only on CPUs will get less and less computing time.
ALF therefore had to be ported to GPUs. The CPU version had to keep working and to keep giving the same results.

The algorithm does not make this easy. Within one walker, each local update depends on the previous one. If the CPU has
to ask the GPU for a number before every decision, the GPU mostly waits. More parallel work comes from three places:

- several independent walkers can advance at the same time;
- the matrix operations of one walker can use many GPU threads;
- accepted updates can be collected and applied together.

ALF gained walker groups, GPU kernels and a random stream for each walker. The project then asked whether the code had
the structure it was meant to have. The answer was: only in part. The main loop passed groups to the sweep, but deeper
down a group of one took a different route from a larger group. The NVIDIA backend ran mostly generic OpenMP kernels,
but like every GPU build it still needed a vendor library for dense linear algebra. So no generic GPU build existed.
Many features were refused for groups on a GPU, and some also for groups on the CPU.

## What the review of the code found

Every source file under `Prog/` and `Libraries/` was read at commit `26493240`.

- The single shell existed only for the plain sequential sweep. Continuous updates, tempering and global moves were
  written for one walker and looped over the group; for the first two, several walkers were refused at start-up.
- On a device, one walker and a group had separate implementations, each with its own bookkeeping of what is resident.
- The acceptance rule was written in `Final_decide` and again in the wrapping loops, the global moves, HMC and MALA,
  tempering and the C++ vertex-block kernel. Tempering used a different formula.
- The phase assembly had 14 copies, the stabilisation step 3, each Wick formula 2 to 4, and the sign and weight preamble
  of a measurement 17.
- A model name was tested in one place, the list `gpu_vxb_host`.
- No dense linear algebra routine had a vendor-free device version. The vertex-block update was off without a vendor
  kernel.
- The group route made three blocking host transfers per vertex and group. Every OpenMP device region blocked, and module-wide
  scratch allowed one group at a time.
- A model written from the template did not build if one followed the header of the template, and no test covered it.

## The central decision

> "The algorithm is just an empty shell, and we fill it with the pointers."

There is one Monte Carlo algorithm. It fixes the order of the steps, the proposals, the acceptance, the phase and the
measurement rules. The numerical work is done in slots, and hardware-specific code fills the slots.

```text
        one Monte Carlo algorithm
        order, proposals, acceptance, phase, measurement rules
                        |
              group of N >= 1 walkers
                        |
        slots: propagate, update, stabilise, measure, ...
              /                         \
        CPU default               generic GPU default
              \                         /
            optional vendor replacements
```

The test for this design is a question: "What would we have to change if we change the physics tomorrow?" The answer must
be: one place.

## The positions considered

### Why have separate GPU functions at all?

One view was that a single algorithm should need no separate GPU functions. The other was that matrix kernels need
different code on different hardware to be fast.

Both are right about different things. A GPU function may contain its own loops, memory layout and library calls. It may
not contain its own copy of the physics. The result was: "the GPU function has to be a slot".

A shared acceptance routine alone is not enough. Two implementations could call it and still visit the proposals in a
different order. The order of the visit is therefore part of the shared algorithm too.

### Is one walker a special case?

A separate algorithm for one walker could avoid the overhead of groups, above all for large matrices. The owner first
left this open as an exception, provided that a loss of speed was shown. The final decision is stricter: a single walker
is a group of one, with no algorithm of its own.

> "There should be no single worker algorithm maintained alongside the batched algorithm."

A slot may still handle width one in a special way inside. It can call ordinary BLAS and skip the packing, for example.
The sweep does not see this.

### Is the CPU the main version?

Earlier, the CPU code was the main code and the GPU code was an addition. This was rejected.

> "CPU and GPU are now on the same level."

The CPU still has a special role in testing. It is the numerical reference, and its default results stay bitwise
identical as ADR 0009 requires. That is a rule about verification. It does not make the CPU code the parent of the GPU
code.

### Is a GPU version for each vendor enough?

One sweep with only vendor-specific GPU versions would still be one algorithm. It would leave users of other cards
without a working program. The requirement is therefore stronger:

> "each slot should have a default, and the default should work on GPU and CPU."

The generic GPU default uses OpenMP offload and does not ask for a vendor. It may be slow. Vendor kernels replace it
where they help. OpenMP does not provide operations such as a QR decomposition, so these need a generic implementation.

### How large should a slot be?

If a slot is too small, the CPU and the GPU must synchronise too often. If it is too large, each implementation starts to
contain its own sweep.

The local update shows the solution. A slot can receive a whole block of proposals, and the GPU decides them without
returning to the CPU. Both CPU and GPU use the same shared rule for each decision. A matrix update may be postponed, but
the next proposal must already see its effect. Otherwise the acceptance probability is wrong.

### Must all groups move together?

No. Independent groups may progress at different speeds, so that the GPU stays busy. The order within a walker is physics
and is fixed. The order between independent walkers is a matter of scheduling. Groups wait for each other only where they
must, for example at an exchange between replicas or when results are combined.

Submitting two groups does not prove that the hardware runs them at the same time. This has to be measured.

### Which models and features?

A design that works only for the Hubbard model does not meet the goal. The sweep must not know which model it runs. Slots
may ask for a property, such as "single-site vertex" or "continuous field", but never for a model name.

All models shipped with ALF and all features it supports today are in scope. This includes projector runs, all update
schemes, all stabilisation schemes, MPI and HDF5. A model written from the template must run without changes to the sweep
or to a backend. If a feature does not suit the GPU, it still runs through the same sweep with a slow default, and the
reason is documented.

### Start again from the master branch?

This was considered seriously, because a clean start would avoid old compromises. It was rejected. The current branch
already has walker ownership, random streams, restart files and comparison tests, and all of these would have to be built
and checked again. The parts that do not fit the design are rewritten on the current branch.

### Optimise first, or fix the structure first?

The next milestone was first planned as a programme of GPU optimisation. The order was changed. M5 establishes the
structure for all of ALF. M6 makes it fast. The slots are still designed for speed from the start, so that M6 does not
have to move them again.

## What was learned from the standalone GPU prototype

A standalone prototype for the pinned Hubbard model showed which techniques pay off on real cards. The numbers and their
conditions are in [`OPTIMIZATION.md`](OPTIMIZATION.md).

- A block of up to 64 updates can be decided on the device, with exactly the sequential chain. This is why the update
  slot takes a block.
- The best block size depends on the matrix size and on the width. For one walker, and for small lattices with few
  walkers, 32 was faster than 64.
- The gain from a QR solve in place of LU does not carry over to ALF's equal-time Green function, which already uses a QR
  solve. There the gain must come from a blocked QR.
- The whole fast path broke even near $L=16$ and was slower at $L=8$. A fast path therefore needs a choice by size and a
  general route behind it.
- The decision kernel assumed one site per vertex, a field with four values, one stored spin and a separable hopping.
  Multi-site vertices, continuous fields and several flavours need a more general form.
- Errors inside a stabilisation block may be larger than the deviation at its end shows. No stored output supports this
  finding, so ALF treats it as a hypothesis and tests it.
- The prototype pins one site in the first time slice only. ALF's `ham_h0` is a static field in every slice. A comparison
  of speed must use the same case or state the difference.

## How the design is checked

- Test builds break the acceptance rule and the update order on purpose. The tests must notice both, on CPU and GPU, for
  one walker and for four.
- Results are compared with independent references. If CPU and GPU share a wrong rule, they agree with each other and are
  both wrong.
- Two models that differ strongly from Hubbard, Kondo and Z2_Matter, are tried before the slot interfaces are extended to
  the rest.
- Every model gets a complete, checked run on the CPU and on a real GPU. Not every combination is run. The coverage table
  on #407 lists what was not run.
- Error limits are set before the data are seen.

## The resulting principles

1. The physics and the order of the steps are written once.
2. Every slot takes a group of one or more walkers.
3. Every slot has a CPU default and a generic GPU default. Vendor kernels are optional.
4. A new backend supplies numerical operations and copies no physics.
5. The sweep and the slots do not know model names.
6. Independent groups can progress without waiting for each other.
7. A missing or untested feature is named openly and has an issue.
8. The agreed milestone is finished first. New ideas become issues, and the owner sets their priority.
