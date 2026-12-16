# ALF

ALF is an auxiliary-field quantum Monte Carlo code for lattice fermion models. This glossary fixes the words used
for its algorithm, its hardware layers and its tuning, so that code, docs and discussions mean the same thing.

## Monte Carlo

**Walker**:
One Markov chain: a field configuration with its Green function and UDV stack.
_Avoid_: chain, replica (a replica is a tempering copy with other parameters)

**Walker group**:
The set of walkers that one process advances together; the unit every algorithm step works on. A single walker is a
group of size one.
_Avoid_: crowd, batch (as a noun for walkers)

**Algorithm step**:
One step of the Monte Carlo algorithm as written in `Prog/`: propagate a time slice, update a vertex block,
stabilise, take a time-displaced step, measure.
_Avoid_: kernel, phase

**Stabilisation scheme**:
The numerical method that re-orthogonalises the propagated matrices at stabilisation points (Householder QR,
CholeskyQR2, ...).
_Avoid_: stab variant, STAB flag (those are the compile-time switches of today)

**Predefined observable**:
A measurement routine of the library that any model can call (Green, Spin SU(N), Spin Mz, Density, entanglement,
dimer); its equal-time and time-displaced forms belong together.

**Device coverage**:
The plan of one run that says, per slot and per observable, whether it runs on the device, on the host (host variant) or on
the device with a share on the host (host-assisted), with the reason for each host entry. Built from what the code
registers (`accel_coverage_mod`), printed at start-up into the info file; the setting `coverage_strict` stops a device run
that has a host variant; host-assisted entries are reported and never stop it (ADR 0011, accepted 2026-12-07).
_Avoid_: fallback list, GPU report

**Slice-local bare action**:
A model property: the bare-action ratio `ham%S0(n,nt,new)` of a proposal for field n depends on no other field of time
slice nt (fields of other slices may enter). Declared by the model as `S0_slice_local`, default not slice-local
(ADR 0010).
_Avoid_: local S0, independent fields

**Vertex**:
One interaction term of one time slice with its auxiliary field: the unit a local update proposes to change. A vertex may
touch several sites.
_Avoid_: site, operator (for this)

**Vertex block**:
Consecutive vertices of one time slice whose sites fit into one small set of sites.

**Vertex-block update**:
The local update that visits the vertices one by one, as the sequential update does, but keeps only the part of the Green
function on a vertex block's sites exact and applies the rest at the end of the block. It is the same Markov chain as the
sequential update and needs a slice-local bare action.
_Avoid_: slice update, global update, parallel flips

**Per-vertex update**:
The device local update without vertex blocks, for models whose bare action is not slice-local.

**Lattice routine**:
A predefined observable that fills a correlation function on the lattice.

## Acceleration

**Slot**:
The interface of one algorithm step through which the algorithm reaches the hardware; it can have several variants.
_Avoid_: hook, seam, kernel

**Variant**:
One implementation of a slot (for example oneMKL QR, a custom device QR, a batched QR). Every variant passes the
same test against the host variant.

**Backend**:
The implementations written in one technology (host, OpenMP offload, SYCL/oneMKL, CUDA, HIP, ...). A backend is
named after its technology, never after a vendor or machine.
_Avoid_: vendor, platform, target

**Host variant**:
The CPU variant of a slot; it is the reference every other variant is checked against.
_Avoid_: fallback, CPU path

**Host-assisted**:
A device algorithm step or observable with a share computed on the host (a vendor routine, the accept decision, or a host
step switched on in the acceleration file). Reported in the device coverage; it never stops a strict run.
_Avoid_: hybrid, partly host

**Strict coverage**:
The setting under which a device run stops at start-up if any algorithm step or observable would run as a host variant.
_Avoid_: GPU-only mode

**Dispatcher**:
The piece that picks, at start-up, which variant fills a slot. It contains no algorithm.
_Avoid_: wrapper, selector

**Fused kernel**:
A variant that does several small operations of one slot in one device launch, so it cannot be composed from the
host building blocks. It exists once per slot.

**Kernel**:
A replaceable device routine inside a device variant (scale columns, a phase product, the correlation sum, ...). The
device variant has a generic OpenMP body for it; a backend may install its own form. A slot is an algorithm step, chosen
per run among variants; a kernel is a piece of one device variant, chosen by the backend of the build.
_Avoid_: slot, hook (for this)

**Kernel table**:
The table of kernels a backend installs (`accel_kernels_mod`, `Kernels_install`); an empty entry means the generic body
runs. The debug key `generic_kernels = .true.` keeps every backend from filling the replaceable entries.

**Experimental**:
The status of a variant or stabilisation scheme that is being tried: it lives at its final place but can only be
selected when the acceleration file allows experimental variants; each has a short README.
_Avoid_: experimental folder, prototype

**Device residency**:
The rule that walker data stays in device memory between algorithm steps.

**Synchronisation point**:
A named place in the algorithm where data is copied between host and device; on the host backend it does nothing.
_Avoid_: implicit copy, transfer

**Batching level**:
How far walkers in one walker group may differ. W1: same model, same parameters. W2: same model and size, different
couplings (the goal). W3: different models or sizes (dropped; those run as separate MPI groups).
_Avoid_: B1/B2/B3 (taken by progress-page cards)

## Tuning and debugging

**Acceleration file**:
The namelist file that says how a run is computed: every choice of method or implementation (update scheme,
stabilisation scheme, walker group size, the variant per slot and its parameters), as opposed to `parameters`, which
says what is simulated.
_Avoid_: profile, tuning parameters in `VAR_QMC`, environment variables

**Machine file**:
A ready-made acceleration file for one machine (SuperMUC-NG Phase 2, Helma, ...), kept next to that machine's job
script, to copy and adapt.
_Avoid_: profile, example

**Debug namelist**:
The settings for fault injection, self-tests, traces and profiling; read only by a debug build.
_Avoid_: debug environment variables

**Untuned**:
The state of a run whose acceleration settings come from built-in defaults rather than a measured acceleration file.

**Optimisation level**:
Where a speed-up is made, from lowest to highest: tuning (another variant or setting), new variant (new code
inside a slot), algorithm research (new algorithm steps or slot boundaries).

## Testing

**Bitwise identical**:
The same output files, bit for bit, from the same input and seeds; required of every change to the host path.

**Reference result**:
A result known independently of the code under test (exact diagonalisation, an analytic limit, a stored result of the
host variant), which a test checks a run against.
_Avoid_: golden file, expected output

**Replay test**:
A test in which a host run records its accept/reject decisions from a stored configuration and another backend
replays them, so both follow the same Markov chain and must agree within the tolerance rule.

**Machine gate**:
The release gate's command `machine` run on one machine for one compiler and mode: build, full ctest with the exact
tests, one result file per test, one verdict (`testsuite/Release.tests/README.md`).
_Avoid_: local CI, second gate

## Releases

**ALF Warp**:
The cleaned-up GPU release of ALF for users: a separate branch without the development-process files, with a short AI
guide to the code; the first is ALF Warp 1.0.
_Avoid_: ALF GPU V1, GPU port (for the release)
