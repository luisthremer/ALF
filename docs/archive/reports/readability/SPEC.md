> Spec written by Claude (AI) from a design interview with the repository owner on 2026-12-05. Vocabulary as in the repository glossary; decisions as in the decision records 0001–0009 and the design principles draft.

## Problem Statement

ALF is hard to read and hard to extend on the GPU line.

- Opening the main program, a reader wants to close it again: about 500 lines with 33 preprocessor blocks (MPI, tempering, parallel parameters, HDF5 and 14 GPU blocks) hide the Monte Carlo algorithm.
- File names are not descriptive, and the simulation directory and the library directory are flat lists of 60 and 40 files with no grouping.
- Long files hold independent units. The predefined observables module holds 20 routines (six of them pulled in through a textual include) whose shared prologue is copied eight times.
- The GPU line has no design strategy. GPU code reaches the CPU in three different ways (preprocessor branches inside CPU routines and inside two Hamiltonians, procedure pointers, and a parallel GPU-only world), plus a fourth seam in the main program.
- The CPU algorithm is written a second time on the GPU side: the wrap with local updates, CGR, the UDV decomposition, CGR2_2, TAU_M, the delayed/submatrix updates (a third time in SYCL C++), the hopping and operator wraps, and the Hubbard and Kondo observables. The fused vertex kernel exists four times.
- The GPU code serves special cases: it checks model names, knows only the Hubbard/Kondo observable layouts, and refuses many configurations.
- Vendor code leaks into the algorithm (about 140 vendor preprocessor blocks), and machine rules are hard-coded.
- Settings that decide how a run is computed are spread over the parameters file, about 30 environment variables (some read silently, some refused in production) and hard-coded constants. Afterwards nobody can tell exactly what ran.
- There is no structure in which a new kernel, a new stabilisation scheme or a tuning result can be added without touching the algorithm. The owner's goal is that, after the restructuring, AI agents can explore speed-ups (for example a new QR for SuperMUC-NG Phase 2) on their own, inside a clean structure.

## Solution

Restructure ALF so that the Monte Carlo algorithm is obvious, exists once, and reaches the hardware only through a small, explicit interface, without changing any result on the host.

- The main program becomes the init call, the full bin and sweep loop exactly as today with a comment per section, and the finalize call. All set-up moves into an init module.
- Files keep their names but are grouped into folders by role (init, Monte Carlo with sub-folders that follow the algorithm, model, observables; in the libraries: common, parallel, io, lattice, linalg, accelerate). Each folder has a README with one line per file. Analysis-only modules move to the analysis tree (jackknife, maxent).
- Preprocessor switches are confined by class: platform switches only in library adapters, program variants only in their own module, numerical variants untouched for now. None in the main program or in new code.
- The predefined observables are split into one file per physical observable, with a shared helper module and a thin module that re-exports everything, so no model changes.
- Three layers for acceleration: (L1) the algorithm, written once, calls a slot for each algorithm step; (L2) the slots' variants live in backends named after technologies (host, OpenMP offload, SYCL/oneMKL, CUDA, HIP, future ones), selected by a dispatcher; (L3) one acceleration file says how a run is computed, and the parameters file says what is simulated. Debug switches go to a debug namelist that only a debug build reads.
- Algorithm steps take a walker group (one walker = a group of size one), so that batching walkers per GPU becomes possible later.
- The host path stays bitwise identical through every step. Other backends are checked by a replay test against the host within the existing tolerance rule.

The optimisations themselves (new QR variants, the tuner, batching beyond the first level) are not part of this spec. The spec builds the structure that makes them possible; they are collected in the optimisation list.

## User Stories

### Reading the algorithm
1. As the owner, I want the main program to show the bin and sweep loop exactly as it runs, so that I can see the Monte Carlo algorithm without reading set-up code.
2. As the owner, I want one or two comments per section of the main loop that name the physics step, so that I know what each block does.
3. As the owner, I want all initialisation in one init module and all clean-up in one finalize routine, so that the main program contains no set-up logic.
4. As the owner, I want no preprocessor blocks in the main program, so that one reading shows the one algorithm that runs.
5. As a new group member, I want the simulation files grouped into folders by role, so that I can find the sweep, the propagation, the updates, the stabilisation, the time-displaced part, the model and the observables without knowing file names.
6. As a long-time ALF user, I want every file to keep its name, so that my knowledge of the code and my scripts stay valid.
7. As a reader, I want a README in every folder with one line per file, so that I know what an unreadable file name stands for.
8. As a reader, I want the Monte Carlo folder's sub-folders to follow the steps of the algorithm (sweep, propagation, local/global/continuous updates, stabilisation, time-displaced), so that the folder tree reads like the algorithm.
9. As a reader, I want the stabilisation README to explain step, scheme and variant in three lines, so that I do not confuse them.

### Observables
10. As a model author, I want each predefined observable (Green, Spin SU(N), Spin Mz, density, interaction, entanglement, dimer) in its own file with its equal-time and time-displaced forms together, so that I can read one observable at a time.
11. As a model author, I want my existing model to compile and give identical results without any change, so that the split costs me nothing.
12. As a maintainer, I want the shared prologue of the eight lattice routines (list check, file check, sign counting, the double loop over the list) in one helper module, so that it exists once.
13. As a maintainer, I want the dimer and cotunnelling observables to be a real module instead of a textual include, so that the build tracks the dependency.
14. As a maintainer, I want the entanglement replica code next to the entanglement observables, using the MPI wrapper module, so that observables live in one place and the simulation tree has no MPI preprocessor blocks.
15. As a model author, I want unused library observables and unused arguments to stay, so that external models keep compiling.

### Libraries and analysis
16. As a maintainer, I want the library modules grouped into common, parallel, io, lattice, linalg and accelerate, so that the library tree shows what kind of code each file is.
17. As a maintainer, I want vendor-free linear algebra (the la_* interface with its host implementation and the matrix helpers) below the accelerate layer, so that the analysis programs never depend on GPU code.
18. As an analysis user, I want the analysis programs to build without any GPU SDK, so that post-processing works on any machine.
19. As a maintainer, I want the analysis-only modules (error analysis, maxent, Fourier, histograms, log mesh) in the analysis tree, split into jackknife and maxent, so that the library tree holds only what the simulation needs.
20. As a user, I want the binaries to stay where they are, so that job scripts, tests, documentation and pyALF keep working.

### Algorithm once, hardware through slots
21. As a maintainer, I want every algorithm's control flow (the order of steps, propose/accept, the CGR sequence, the low-rank algebra) to exist exactly once, so that a fix in one place fixes every backend.
22. As a maintainer, I want the algorithm to reach the hardware only through slots, one per algorithm step (wrap one time slice, update a vertex block, stabilise, take a time-displaced step, measure), so that the boundary between algorithm and hardware is explicit.
23. As a GPU developer, I want a fused kernel to be allowed inside one slot, so that I can fuse the small operations of a step where it pays off.
24. As a GPU developer, I want a measured gain from fusing across two slots to lead to a coarser slot instead of a hidden shortcut, so that slot boundaries stay honest.
25. As a maintainer, I want the host to be a backend like the others and the reference for all of them, so that the CPU path and the GPU path look the same to the algorithm.
26. As a maintainer, I want the GPU code to know about a model only what the host engine knows (the operators, the fields and the model's measurement interface), so that every model can run on the GPU later without special cases.
27. As a maintainer, I want no model names and no observable layouts in the algorithm or in any backend, so that adding a model never touches GPU code.
28. As a GPU developer, I want walker data to stay on the device between algorithm steps, so that no time is lost in copies.
29. As a GPU developer, I want every host/device copy to happen at a named synchronisation point that does nothing on the host backend, so that every copy is visible in the algorithm.
30. As the owner, I want the bytes moved between host and device per sweep counted and printed in the info file, so that an unnecessary copy shows up at once.
31. As a maintainer, I want one module to own all device memory, so that allocation and residency are in one place.

### Backends and machines
32. As a maintainer, I want backends named after technologies, never after vendors or machines, so that a new library that replaces OpenMP offload completely is one new backend folder.
33. As a user on SuperMUC-NG Phase 2, I want a machine file next to that machine's job script that selects the right variant per slot, so that I get the optimised setup without remembering it.
34. As a maintainer, I want one build to compile one technology set and the dispatcher to choose only among variants that were built, so that compile-time and run-time choices cannot disagree.
35. As a maintainer, I want no vendor or machine name outside the backends and the machine files, so that vendor code cannot leak into the algorithm again.
36. As a maintainer, I want all existing backends kept (OpenMP offload, SYCL/oneMKL, CUDA, HIP), only moved in this spec, so that every cluster we use keeps working.

### Settings
37. As a user, I want the parameters file to say what is simulated (model, physics, statistics, Nwrap, the precision abort threshold) and the acceleration file to say how it is computed (update scheme, N_delay, stabilisation scheme, walker group size, the variant per slot and its parameters), so that each setting has one obvious home.
38. As a user, I want to name the acceleration file in the parameters file, and get built-in defaults marked "untuned" without one, so that a run without it still works.
39. As a user, I want the update scheme and N_delay moved out of the QMC namelist into the acceleration file without a compatibility layer, so that there is exactly one place for them.
40. As a variant author, I want to declare my variant's settings (name, type, default, allowed range) next to its code, so that adding a setting needs no central list.
41. As a user, I want the run to stop at start-up on an unknown setting, a value out of range, or a setting the chosen variant does not use, so that a typo or a forgotten switch never runs silently.
42. As a maintainer, I want CI to fail if a declared setting is read by no variant, so that dead settings disappear.
43. As the owner, I want a GPU INFO box in the info file with the device, its properties, and every acceleration setting with its source (file or untuned default), so that I know afterwards exactly what ran.
44. As a developer, I want fault injection, self-tests, traces and profiling in a debug namelist that only a debug build reads, so that a production run can never depend on a debug switch.
45. As a developer, I want a debug build to announce itself with a red banner in the terminal and the info file, so that no debug run is mistaken for production.
46. As a developer, I want a debug namelist found by a non-debug build to be an error, so that it is never silently ignored.
47. As a maintainer, I want every environment variable read today inventoried with its new home (parameters, acceleration file, debug namelist, delete), so that none is forgotten.
48. As a maintainer, I want CI to fail when an environment variable is read outside the config part of the accelerate layer, so that new ones do not appear.
49. As a user, I want the compile-time stabilisation switches that change the storage layout to stay compile-time, and the run to stop if the acceleration file asks for a scheme the build does not support, so that the two can never disagree.

### Experimental variants
50. As a researcher, I want a new variant or stabilisation scheme to live at its final place with status experimental and a short README, so that graduating it means flipping a status, not moving files.
51. As a user, I want experimental variants selectable only when the acceleration file explicitly allows them, so that a production run never uses an untested path by accident.
52. As the owner, I want alternatives that look useless today (the LU phase path, the dense hopping product, the extra pre-pivot variants) kept as experimental instead of deleted, so that the work is not redone if they turn out useful.
53. As the owner, I want today's GPU tuning switches (refused in production today) to enter the acceleration file as experimental and become normal only after their variant passed its test against the host, so that today's protection is kept.

### Walker groups
54. As a maintainer, I want every algorithm step to take a walker group, a single walker being a group of size one, so that batching several walkers per GPU can be added without rewriting the algorithm.
55. As the owner, I want model data that may differ per walker (operators, fields) reached through the walker, so that walkers with different couplings (batching level W2) are possible later.
56. As a user, I want runs of different sizes or models to run as separate MPI groups with parallel parameters, each with its own acceleration file and group size, so that the Hamiltonian interface stays untouched.
57. As the owner, I want the tempering exchange to be its own algorithm step, so that tempering inside a walker group stays possible later.

### Stabilisation
58. As a researcher, I want one sub-folder per stabilisation scheme (today Householder QR; CholeskyQR2 and others later) and a small dispatcher that picks the scheme from the acceleration file, so that I can add and compare schemes.
59. As a researcher, I want Nwrap to be allowed to change between sweeps (rebuilding the stack layout only then), so that an automatic Nwrap can be added later without slowing the sweep.
60. As a user, I want the precision guard (abort above the threshold, warning above 1e-3) to keep watching every scheme, so that a scheme that breaks accuracy stops the run.

### Correctness
61. As the owner, I want every step of the restructuring to leave the host results bitwise identical, so that the restructuring cannot change physics.
62. As the owner, I want every other backend checked by a replay test, per model and simulation type, that starts from a stored configuration and forces the host run's accept/reject decisions, so that host and device follow the same Markov chain and must agree within the tolerance rule sweep by sweep.
63. As the owner, I want each variant tested against the host variant through its slot, so that a broken kernel is caught before a run.
64. As the owner, I want no measurable speed loss on the existing benchmarks, so that the slot layer costs nothing.
65. As the owner, I want the input files, the output files and the Hamiltonian interfaces unchanged, except the documented move of speed settings into the acceleration file, so that users and models are not affected.

### Agents and documentation
66. As an AI agent, I want a design principles document with one checkable rule per line, each linked to its decision record, so that I can check my change against it.
67. As an AI agent, I want an experiment protocol (how to add a variant: declaration, test against the host, measurement, entry in a machine file, recording a failed attempt), so that I can explore speed-ups on my own.
68. As the owner, I want every optimisation idea in one list sorted by level (tuning, new variant, algorithm research), so that no idea from chat is lost.
69. As an AI agent, I want the agent rules and the code map updated to the new layout (no more "flat simulation folder" rule), so that my instructions match the code.

## Implementation Decisions

- **Order of work.** The landing order is decided after this spec, when it is split into tickets. A proposal from the interview: design principles, then folders, then the main program (after a side-by-side prototype of two versions), then preprocessor adapters, then the observables split, then the replay test (the safety net for what follows), then the acceleration and debug namelists, then the accelerate interface with today's kernels moved, then merging the GPU algorithm into the host algorithm one slot at a time, then walker groups (W1).
- **Main program.** Init module with an init and a finalize routine; the loop stays in the main program, with no extra loop routine. Two prototypes are compared before deciding the final form.
- **Folder layout, simulation.** init (set-up, run-time parameters, random seeds, parameter scripts); Monte Carlo with sweep, propagation (including the hopping wrap), update/local, update/global, update/continuous, stabilisation (dispatcher plus one folder per scheme; today's UDV decomposition, pivoted QR and CGR go to the Householder folder), time-displaced (including CGR2_2); model (Hamiltonian main, the Hamiltonians, operators, fields, wave functions, matrix types, the operator matrix routines moved in from the libraries, the predefined hopping/interaction/lattice/trial modules untouched); observables; debug (the update trace, which also writes the replay decision file). The GPU modules are dissolved: algorithm into the Monte Carlo slots, kernels into the backends. The final assignment of borderline files is checked against the call graph before the move.
- **Folder layout, libraries.** common (runtime errors, precision kinds, random wrapper, constants), parallel (MPI wrapper, shared memory, thread check), io (HDF5, files, date/time), lattice, linalg (la_* interface with host implementation, matrix type, small linear-algebra wrappers, reference QR), accelerate (one interface module, slots, config, dispatch, backends/host including the CPU MKL helper and the host vertex kernel, backends/shared for the one fused vertex kernel body, openmp_offload, sycl_onemkl, cuda, hip). Dependency direction: common ← linalg ← accelerate ← simulation; analysis ← linalg.
- **Analysis layout.** jackknife (the analysis programs and the error analysis module), maxent (the maxent programs and modules, Fourier, histograms, log mesh), scripts, old stuff unchanged.
- **Machine and debug files.** One acceleration file per machine and a default debug namelist next to the job scripts in the scripts and parameters folder.
- **Preprocessor classes.** Platform (MPI, HDF5, GPU technology) only in library adapters; program variants (tempering, parallel parameters) only in their module; numerical variants (STAB1/2/3, STABLOG, QR_PREPIVOT) unchanged for now.
- **Settings split.** Parameters file = what (model, physics, statistics, Nwrap, precision abort threshold). Acceleration file = how (every choice of method or implementation, even one that changes rounding). Debug namelist = fault injection, self-tests, traces, profiling, checks; debug build only. Classification of today's switches (from five independent reviews, checked against the code): the precision threshold → parameters; phase source tracked/LU, tile/block sizes, dense hopping, host Fourier transform, vertex kernel switches, SYCL block scheduling and correlation kernel, own HIP QR, shared-memory chunk size, GPU off (= host backend) → acceleration file; the phase cross-check, phase fault, self-tests, all fault injection, the host A/B switches for update and observables, vertex timing experiments, the update profiler, the HIP OpenMP kernels → debug namelist; the GPU debug gate → removed (replaced by the debug build); four further switches still to be classified in the inventory.
- **Declarations and checks.** Each variant declares its settings next to its code; start-up checks unknown names, ranges, and settings unused by the chosen variant; CI checks that every declared setting is read; CI checks that no environment variable is read outside the config part.
- **Experimental status.** A status flag in the variant's declaration; selectable only with an explicit allow switch in the acceleration file; marked in the GPU INFO box and the folder README; each experimental feature has a short README; graduating flips the status; failed attempts are recorded in the optimisation list.
- **Walker groups.** Algorithm steps take a group; model data that may differ per walker is reached through the walker; W1 implemented first; W2 is the goal; W3 dropped in favour of separate MPI groups.
- **Nwrap.** May change between sweeps; the stack layout is rebuilt only then; no cost inside a sweep.
- **Slot call cost.** A slot call is one indirect call; the implementation must avoid copy-in/copy-out of array arguments, must not need inlining in innermost loops, and on devices must not force a wait. The existing benchmarks confirm no speed loss.

## Testing Decisions

- A good test checks external behaviour: output files of a run, results of a slot on given inputs, or the start-up decision on a given settings file. It never checks internal call order or private state.
- **Seam S1, a whole run.** The simulation binary on fixed test inputs; output files compared bit for bit with the code before the change. Covers every restructuring step on the host path. Prior art: the bitwise-identical procedure in the build code map and the end-to-end tests in the test suite.
- **Seam S2, a whole run replayed.** From a stored field configuration, the host run writes its accept/reject decisions; a non-host backend replays them and must agree within the existing GPU tolerance rule, sweep by sweep. One case per model and simulation type (projector, global tau moves, Langevin/HMC, tempering, delayed/submatrix). Runs in CI on the GPU-on-host job; real devices in scheduled jobs. Prior art: the GPU end-to-end harness with its tolerance rule, and the GPU-on-host CI job.
- **Seam S3, one slot.** Each variant against the host variant through the slot interface on random inputs, within tolerance. Prior art: the GPU observable and GPU tau unit tests that compare device against host.
- **Seam S4, start-up.** The binary with a bad acceleration or debug file must stop with a clear message: unknown name, out of range, setting unused by the chosen variant, experimental variant without permission, debug namelist in a non-debug build, scheme not supported by the build. Prior art: the existing test that the GPU LU phase is refused without debug.
- Additional CI checks: dependency direction (nothing in linalg or analysis uses accelerate), no environment variable read outside config, every declared setting is read, the existing USE-ONLY and no-implicit-SAVE checks, and a debug build job for the fault-injection tests.
- The test seams are accepted for now. A better CI pipeline with better tests is a separate ticket, designed in its own grilling session when it starts.

## Out of Scope

- The optimisations themselves: new QR variants (for example a GPU-only QR for Intel), CholeskyQR2/3, the tuner, CUDA/SYCL graphs, asynchronous slots, accept/reject on the device, the out-of-core UDV stack, memory reduction, batching levels W2 and beyond, tempering inside a walker group, the automatic Nwrap controller. All are recorded in the optimisation list.
- Making the GPU path general for more models and observables (the next phase). This spec keeps the set of cases that run on the GPU unchanged.
- Renaming files, moving binaries, a top-level binary folder.
- Touching the predefined hopping and lattice modules.
- Turning the compile-time stabilisation switches into run-time choices.
- The improved CI pipeline (separate ticket).

## Further Notes

- The design decisions behind this spec are in the decision records 0001–0009, the design principles draft, the glossary, the grilling notes, the GPU design research and the optimisation list on the owner's working branch (Code-modularity-GPU-luis); they are not yet committed at the time of writing.
- Bug handling, branch workflow (dev branch and clean canvas branch per step), commit style and CI usage follow the agent rules of the repository.
- Facts the design rests on (measured or read from code on 2026-12-05): one walker on an H100 at L=24 is latency-bound (0.28 sweeps/s); eight independent walkers under MPS gave 1.18 sweeps/s per GPU; Intel's QR is host-assisted at L=28 (60 % of host cycles in host kernels); the device default QR is the pre-pivoted one, whose CPU analogue is the QR_PREPIVOT build.
