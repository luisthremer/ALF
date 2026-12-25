# One universal Monte Carlo sweep: groups by construction, two defaults per slot, physics in one place

Accepted 2026-12-25 (owner's directive of that day; milestone M5, plan and coverage table in
[#407](https://github.com/luisthremer/ALF/issues/407)). Tightens [0001](0001-algorithm-written-once-behind-slots.md),
[0002](0002-backends-by-technology.md), [0003](0003-linalg-below-accelerate.md) and
[0005](0005-walker-groups.md). Replaces the parts of [0011](0011-device-coverage-report-and-strict-setting.md) and
[0013](0013-resident-walker-batching.md) named in "What this changes". The reasoning is told in
[Part 4 of `docs/ai/DESIGN.md`](../ai/DESIGN.md#part-4-why-alf-has-one-sweep-for-cpu-and-gpu).

> "The algorithm is just an empty shell, and we fill it with the pointers."

## Context

A review of every source file at `26493240` found that the earlier decisions hold only for the plain sequential sweep.

- **Width.** One walker and a group take different routes: `Wrapgr_mod` calls `Upgrade2` for one walker and
  `Upgrade_group` otherwise; on a device the group route needs at least two walkers and the one-walker route
  refuses more. Continuous updates, tempering and global moves are written for one walker and loop over the group;
  for the first two, several walkers are refused at start-up.
- **Physics.** The acceptance rule is written in `Final_decide`, three more times in `Wrapgr_mod`, in `Global_mod`,
  `Langevin_HMC_mod`, `tempering_mod` (another formula) and in the C++ vertex-block kernel. The phase assembly has 14
  copies, the stabilisation step 3, each Wick formula 2 to 4, the sign and weight preamble of a measurement 17.
- **Models.** Device groups run Hubbard-like models only (one-site vertices of type 1 or 2). One setting compares a
  list with the model name. A model written from the template as its header says does not build.
- **Hardware.** No build runs on a GPU without a vendor library: dense products, triangular solves and QR have no
  vendor-free device code. The group route returns to the host three times per vertex.
- **Scheduling.** Every OpenMP device region blocks, and module-wide scratch allows one group at a time.

## Decision

1. **One shell.** `Prog/main.F90` keeps the visible bin, sweep and group loops and the order of the steps of a sweep
   (0008): exchange between replicas, global moves, continuous updates, the pass up and the pass down in imaginary
   time. Each is one call that takes the group, for every model, update scheme and width. One sweep module holds the
   order inside a pass: local updates, stabilisation, measurements and the time-displaced walk. That order is data (a
   visit list, a measurement schedule), built once by the shell and read by every slot variant. `main.F90` and the
   sweep module together are the shell. The shell contains no test on width, hardware, vendor or model.
2. **Groups.** Every slot takes a group of $N \ge 1$ walkers through a group context that owns all state and scratch
   of that group. One walker is a group of one. A variant may treat $N = 1$ specially inside the slot. There is no
   separate one-walker algorithm, and no procedure for proposing one. If width one on the CPU is more than 5 % slower
   than before after tuning inside the slot, the owner is told.
3. **Physics in one place.** The acceptance weight, the phase after an accepted move, the ratio assembly (flavours,
   $N_{SUN}$, field factor) and the proposal corrections are written once, in one rule file that is compiled by the
   Fortran of both defaults and by the C++ of vendor kernels (the first probe of M5 confirms that every compiler takes
   it; the fall-back is a small generator from the same single source). Global moves, HMC, MALA and the local update
   call it. Tempering accepts with another formula today; it stays a separate, named rule in the same file until the
   owner decides which one is meant. The visit order, the points where pending updates must be visible, the phase of a recomputed Green
   function, the measurement schedule, and the weight and sign of a measurement each have one home in the shell.
   A backend supplies numerical operations. It contains no rule, no order and no model knowledge.
4. **Model contract.** A model supplies its hopping, vertices, fields, bare action and observables. The sweep and the
   slots work from properties derived from `Op_T` and `Op_V` (sites, rank, diagonal, type, time dependence, real or
   complex, separable hopping) and from optional declarations (range and form of the bare action, observables that use
   the predefined helpers only, flavour symmetry, thread safety). Every declaration has a default that is correct and
   may be slow. No slot, kernel or fast path tests a model name. A model written from the template runs on CPU and
   GPU, in groups, without an edit to the sweep or a backend; a small test model proves it.
5. **Two defaults per slot.** Every slot has a CPU default and a generic default written with OpenMP offload that
   works on a device without naming a vendor. Vendor kernels (CUDA, HIP, SYCL) are optional replacements of numerical
   work. A new build target (`GPU=offload`, backend `openmp_offload` of 0002) selects the generic default with a
   vendor-free dense linear algebra. A step that runs
   on the host, or through a vendor library, is listed as such: it keeps a feature working (slow default), and it
   does not count as the generic GPU default.
6. **Blocks decided on the device.** The update slot takes a block of $M$ visits for $N$ walkers and proposes,
   decides and applies it without a host round trip per decision, for every vertex type where the inputs of a
   decision are known on the device: any rank and number of sites, discrete or continuous fields. A model whose
   bare action or flavour reconstruction is host code gets the same block with the decisions made on the host from
   the block's part of the Green function (two transfers per block). $M = 1$ is the per-vertex update. The block
   size is chosen from the matrix size and the width.
7. **Independent groups.** Groups that share no data advance without waiting for each other, so that a device stays
   busy. They meet only where the physics or the output needs it: replica exchange, the end of a bin, a checkpoint.
   A result is read by the host only after its producer has finished. No scheduler contains a rule of the algorithm.
   Overlap on the hardware is measured with a timeline; without overlap the cause is named in an issue.
8. **Coverage.** All seven shipped models and every feature of ALF are in scope. One table on #407 has models and
   features as rows and CPU, generic GPU, Intel, NVIDIA and AMD as columns; a cell says works (with evidence), slow
   default, refused (with issue) or untested. A feature that does not suit groups or a device still runs through the
   same sweep on its slow default; the reason and the cost are shown to the owner, who decides what happens to it.
   A refusal is a temporary state: the run stops with a clear message and an issue number. Nothing is dropped
   silently, and nothing untested is reported as working.

## The slots

Every slot works on a group context. "Generic" is the OpenMP-offload default.

| Slot | What it computes | CPU default | Generic default |
|---|---|---|---|
| `state` | where a group's fields, Green function, stacks and phases live; copies at named points | no-op | one residency for $N \ge 1$ |
| `draws` | uniform and Gaussian numbers for a block, from each walker's stream | today's draw order | Philox on the device; the Fortran generator is filled on the host |
| `propagate` | product of slices on a set of matrices (side, inverse, adjoint), hopping on both sides, half step | `Hop_mod`, `Op_mmult*` | kernels reading one operator table |
| `update` | a block of $M$ visits for $N$ walkers: ratios, decisions by the rule file, application; standard, delayed and submatrix are variants | `Upgrade2` family with $M = 1$; delayed and submatrix with their own block length | block kernel; host decisions on the block where the model needs host code |
| `bare_action` | ratio for a block, difference of two configurations, force | the model's `S0` | tables for declared forms, else the host callback |
| `stabilise` | reset, advance and decompose, store, Green function with phase and deviation | `WRAPUR/UL`, `CGR`, `CGRP` | grouped kernels on the generic linear algebra |
| `tau` | the four time-displaced functions at a stabilisation point | `CGR2_2` | grouped solve |
| `forces` | operator traces for continuous updates | host loops | one kernel |
| `measure` | flavour completion, accumulation of the predefined formulas, a model's own observer, Fourier transform | `Measure_*_host` | shared formulas; a model's own formula gets the Green function on the host |
| linear algebra (0003) | batched product, triangular solve, QR order, factor, apply, solve | LAPACK | vendor-free table |

Where the generic column names work on the host, that part is a slow default in the sense of clause 5.

## Correctness

- The default CPU results stay bitwise identical under [0009](0009-correctness-host-bitwise-devices-replay.md). Merging
  the copies of an arithmetic expression falls under its amendment: bitwise with strict flags, identical decisions
  with production flags, round-off at most $10^{-14}$. Devices follow the same Markov chain within the tolerance rule.
- Test builds break the rule file (acceptance), the visit list (order) and the visibility of a pending update, one at
  a time. Each must fail on CPU and GPU at widths 1 and 4. Both defaults share the broken source and still agree with
  each other, and a forced replay hides a wrong acceptance. The comparison is therefore made unforced against a
  stored decision record of the unbroken CPU code (slice, vertex, ratio, weight, draw, decision per walker).
- A trace shows one sweep for all models, on CPU and GPU, at every width tested: the same sequence of shell steps
  and slot calls, with the variant that ran in each slot.
- The deviation of the Green function is checked inside a stabilisation block too, by a test-only step of the shell.
- Every model has one complete, scientifically checked run on the CPU and on a real GPU, with limits fixed before the
  data are seen. Complete sampling runs against an independent reference exist for Hubbard only today; for all seven
  models some equal-time observables, and for LRC, Spin_Peierls and Z2_Matter the bare action, are checked at a fixed
  configuration. Every other model gets a reference
  for its run first, or the gap is listed with its issue. The runs cover each feature at least once; what was not
  run is listed.
- A fix that changes results of a shipped model is a separate change with the owner's decision.

## What this changes

- 0013 "Width one preserves the single-walker behaviour" and "for supported groups": replaced by clause 2 and 8.
- 0011, paragraph "Host code by construction" (the sweeps of sequential and global-tau MALA, the global moves, the
  determinants of HMC and global MALA): they become steps of the shell on the same slots. Where a part stays on the
  host it is registered as before and is a slow default. `coverage_strict` keeps its meaning: a strict run stops at
  start-up if a step would run as a host variant; a host-assisted entry never stops it.
- 0008 stays: the order of the steps of a sweep remains readable in `main.F90`.
- 0001, 0002: the slot contract gains the two mandatory defaults; `openmp_offload` becomes a selectable technology.
- 0005: no step may refuse a width or loop over walkers outside a slot.
- 0010: the property stays and becomes one of the bare-action declarations; the vertex-block kernel loses its copy of
  the decision.
- Old routes are deleted once their replacement is validated: the one-walker device route, the scalar and grouped
  wrappers of the local update, the `takes_group` and `on_device` flags, the model-name list, the audit that fixes
  three transfers per vertex.

## Considered options

- **Keep one CPU and one GPU version** if a common one is unfeasible: rejected, the physics would be written twice.
- **A separate one-walker algorithm after a measured loss**: rejected; tune inside the slot, then report.
- **Report a model that does not fit as unsupported**: rejected; it runs on the slow default.
- **A hand-written C twin of the rule with a test, or a generator**: rejected in favour of one file both compilers
  read; the generator is the fall-back if a preprocessor cannot take it.
- **Restart from master**: rejected; walker ownership, streams, restart and the comparison tests stay.
