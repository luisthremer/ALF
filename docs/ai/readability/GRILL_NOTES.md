# Readability project: grilling notes

Interview log (owner and Claude, started 2026-12-05) for making ALF readable. This feeds
`grill-with-docs` and then `to-spec`. Nothing here is final unless it says **settled**.

## Facts gathered (2026-12-05, commit ede8f1fa)

- `Prog/main.F90`: 501 lines, 33 `#if` blocks (MPI, TEMPERING, PARALLEL_PARAMS, HDF5, 14× ALF_GPU).
- Most `#if` per file: gpu_stab 66, gpu_lowrank 39, main 33, gpu_wrap 33, observables 32, control 28.
- Most frequent macros in Prog: ALF_LA_HIP 95, STABLOG 90, MPI 64, ALF_GPU 61, ALF_LA_ONEMKL 46,
  TEMPERING 42, STAB3 36, HDF5 32.
- `Predefined_Obs_mod`: 781 lines, 14 routines, 6 physical observables (Spin SU(N), Spin Mz, Green,
  Density, Renyi entropy, mutual information), each with eq/tau (or variant) versions.
- GPU code reaches the CPU in three patterns: `#ifdef ALF_GPU` + `if (gpu_x_on)` in the CPU routine
  (qmc_sweep, Wrapgr, qmc_setup, Hubbard and Kondo Hamiltonians), procedure pointers (Langevin,
  Obs_FT_hook), and a parallel gpu-only world (gpu_wrap, gpu_lowrank, gpu_vxblock). main.F90 has a
  fourth seam (tempering pre/post, walker store/load, MALA host sweep).
- GPU special cases: gpu_obs knows only Hubbard/Kondo Obs_eq layouts; gpu_vxblock checks model name
  KONDO/TV and N_FL=1; gpu_tau needs Ltau=1 and no projector; gpu_state refuses STAB1/STAB2,
  Op_V N>8, time-dependent g_t.
- CPU algorithms written twice on the GPU side: WRAPGRUP/DO, CGR, decompose_UDV, CGR2_2, TAU_M,
  lowrank_update (a third time in SYCL C++), Hop/Op_* wraps, Hubbard/Kondo Obser. Vertex-block
  kernel: C body + CUDA/SYCL/host wrappers + OpenMP `k_vertices` copy.
- Backends: OpenMP offload, HIP, oneMKL, CUDA, SYCL; four parallel linalg_*_mod wrapper sets.
- The engine knows no model names. It sees the model only through Hamiltonian_main: protected
  state (Ndim, N_FL, N_SUN, Op_V, Op_T, WF, flavour map) and the `ham_base` bindings (Obser,
  ObserT, S0, global moves, reconstruction, ...). Only `Alloc_Ham(get_ham_name())` uses the name.

## Owner answers, round 1 (2026-12-05)

- Reader: the owner.
- Scope: all of `Prog/`.
- What hurts:
  - `main.F90` is unreadable ("I open it and want to close it again").
  - File names are not descriptive. Do **not** rename (others would be confused); **group** files
    with similar purpose instead (sub-folders, a "main" module per task type).
  - Long files with independent parts should be split (example: Predefined_Obs).
  - The GPU line has no design strategy (separate files vs. GPU code inside CPU files); the GPU
    modules are not general, they serve specific cases.
  - Comments: later for the whole code; now especially in main.
  - Duplicate code: there must be none (design principle).
  - `#ifdef` thickets: yes, get rid of them (as was done for MPI).

## Owner answers, round 2 (2026-12-05)

- Q1 folder layout: not settled. Grill it properly; do not rush.
- Q2 main: the Monte Carlo algorithm must become obvious. Idea: an init module does all
  initialisation, then main goes straight into the main loop. **No `Run_bin`**: the full main loop
  stays visible in main exactly as now, plus one or two inline comments per section. To brainstorm further.
- Q3 `#ifdef` rule: owner has no opinion yet, wants a recommendation.
- Q4 Predefined_Obs: **settled** (b) one file per physical observable, but investigate which files
  exactly. Do **not** touch Predefined_Hop or Predefined_Latt now. Only the observables, because
  that matters for generalising observables to the GPU.
- Q5 principles file: **settled** path `docs/ai/DESIGN_PRINCIPLES.md`; contents still open.
  Workflow later: grill-with-docs, then to-spec.
- Q6 constraints, **settled**: results bitwise identical (CPU), no change to input files, output or
  Hamiltonian interfaces, no measurable speed loss. Order and landing: to discuss.
- Q7 seam (owner proposal, to brainstorm, not final): an accelerate module/directory in
  `Libraries/` with an interface that handles the vendor backends. Compile flags plus parameters
  select a situation (cluster, model, lattice size); the accelerate module loads a configuration
  file for that situation (e.g. SuperMUC-NG), which points function hooks to the optimised versions
  (e.g. custom QR) and sets tuning parameters (N_delay, asynchronous mode, ...). Goal: `Prog/` stays
  independent of the vendor and of the tuning parameters. `Libraries/` must also be cleaned up and grouped.
- Q8 duplication: algorithm-level code exists **only once** (no second WRAP). Simply swapping in
  GPU kernels would be slow: device residency is needed, some parts are GPU-specific (batched
  kernels). GPU code must be injected in a readable way. Principle "control flow once, backends
  supply building blocks" accepted; the fused-kernel remark was unclear (explain).
  Owner's GPU principles: (1) data stays on the GPU as much as useful; (2) no unnecessary
  host<->device copies; (3) fuse kernels where useful; (4) learn and brainstorm basic GPU design principles.
- Q9: owner asked: what does the CPU code know about a model? (answered in Facts above.)
- Q10: **settled** (a) this project restructures without changing behaviour; GPU generality is the next phase.
- Q11 backends: no `gpu/` folder decided yet. Keep all backends in principle; Intel matters most
  now (optimised version for SuperMUC-NG Phase 2). Wants a proposal.
- Q12 GPU correctness: **settled** CPU bitwise identical, GPU within `GPU_TOLERANCE_RULE.md`.
  Owner proposal for a test strategy: CI tests per model and per simulation type (projector,
  global tau, ...) with hard-coded RNG / accept-reject decisions, so GPU and CPU follow the same
  Markov chain and must agree.

## Facts: Predefined_Obs (survey 2026-12-05)

- `Predefined_Obs_mod.F90` `#include`s `Cotunneling_dimer_obs.F90` (711 lines, 6 dimer/Cotunneling
  functions) at line 597: the module really has 20 routines. gen_deps.py does not track the include.
- Groups: Green (eq/tau), SpinSUN (eq/tau), SpinMz (eq/tau, fills 3 obs), Den (eq/tau),
  V_Int (no group), entanglement (Renyi ×3, Mutual_Inf ×3), dimer/Cotunneling (6).
- No shared helpers; the 8 lattice routines copy the same prologue (List check, File_Latt check,
  N/Ave_sign count) and double loop over List with latt%imj.
- V_Int, Renyi, Mutual_Inf: no callers in the repo. Unused arguments: Latt_unit in all 8 lattice
  routines; G0T, G00, GTT in tau_Green.
- Callers `Use Predefined_Obs` without ONLY; Hubbard, Kondo, LRC, tV, Z2_Matter, Spin_Peierls,
  testsuite Hubbard_Mixed. A thin re-exporting module keeps them unchanged.
- New files must be added by hand to SRCS in Prog/Makefile; GPU.tests picks them up from .deps.mk.
  No unit test calls these routines directly.
- gpu_obs_mod duplicates the formulas as o_kind 1-5 (k_corr, k_tcorr): Green, SpinSUN, Den, SpinMz,
  dimer (eq, N_FL=1, N_SUN=2). No GPU copy of Renyi, Mutual_Inf, V_Int, dimer_tau, Cotunneling.

## Owner answers, round 3 (2026-12-05)

- Q22 Predefined_Obs file list: **settled** (Green, Spin_SUN, Spin_Mz, Den, V_Int, Entanglement,
  Dimer as a real module instead of the #include; Predefined_Obs_mod as thin re-export).
- Q23 shared prologue helper: owner asked which routines (the 8 eq/tau lattice routines, all in
  Predefined_Obs_mod.F90); re-asked with scope "only these 8, Hamiltonians untouched".
- Q24: **settled** (a) keep unused V_Int/Renyi/Mutual_Inf and Latt_unit; record as KNOWN_ISSUES class C.
- Main: **note** — before deciding the main/init layout, build two versions with `/prototype`
  and compare them side by side ("seeing two versions settles it faster than talking").
- Q9: **settled** principle "the GPU code knows exactly what the CPU engine knows about a model,
  nothing more". Fused kernels: accepted that they cannot be built from CPU blocks. Owner asks how
  to handle optimised variants in general (e.g. custom QR on SuperMUC-NG vs Intel's QR, which does
  work on the host; batching may change the best choice; Intel throughput was half of NVIDIA's at
  the owner's system sizes). Treats it as an optimisation problem with several possible best answers.
- Q12/Q21 test strategy: owner asks for a proposal.
- Q13 grouping: (a) by role is the most natural, but the owner is not yet happy with it.
- Q14 init module (QMC_init, full loop visible in main, QMC_finalize): **settled** yes.
- Q15 #ifdef classes (platform -> Libraries adapters; program variants -> own module; numerical
  STAB variants left for later; no #if in main or new code): **settled** yes.
- Q16 accelerate: brainstorm more; owner asks what needs the idea serves, where the vendor-specific
  parts and the "accelerate" features sit today. Q17/Q18 (profile choice, precedence) wait for Q16.

## Facts: where vendor and tuning live today (2026-12-05)

- Vendor choice is compile time: `configure.sh ... GPU=none|host|intel|nvidia|amd` sets ALF_GPU and
  ALF_LA_ONEMKL / ALF_LA_HIP.
- Vendor code in `Libraries/Modules` (flat, mixed with maxent, lattices, ...): linalg_cuda_mod,
  linalg_hip_mod, linalg_onemkl_mod, linalg_sycl_blk.cpp, linalg_sycl_shim.cpp, alf_hip_kernels,
  alf_hip_qr, alf_la_hip_shim, alf_hipk_mod, alf_vxb_{body.h,cuda,sycl,host,none}.
- Vendor also leaks into Prog: `#if ALF_LA_HIP` 95×, `#if ALF_LA_ONEMKL` 46× in gpu_* modules;
  machine rules in gpu_supported (STAB3 refused on AMD, global tau refused on AMD).
- Tuning knobs live in three places: the parameters file (Sequential_scheme, N_delay; `auto`
  resolved by the GPU scheme rule in lowrank_update_mod), about 25 environment variables
  (20 ALF_GPU_* on an allow-list in gpu_state_mod, ALFSH_ASYNCBLK/BLKFUSE/BLKPF, ALF_HIP_QR,
  ALF_HIP_KERNELS, ALF_CGR_LU, ALF_UNSTABLE_THRESHOLD), and hard-coded constants (V_NMAX=8, RMAX).
- The device algorithm (residency, wraps, stabilisation, lowrank, observables) sits in Prog/gpu_*,
  mostly vendor-neutral OpenMP offload.

## Owner answers, round 4 (2026-12-05)

- Needs behind accelerate, added by owner: the set of tuning parameters **grows over time**
  (async today, anything tomorrow); before deciding, learn more about **GPU code design principles**.
- L1 (device algorithm in Prog, written once): ok, but what if different HPC systems fuse
  different things into kernels? (answer proposed: fusion boundaries = slot boundaries, see Q16/Q25)
- L2 (vendor building blocks in Libraries/accelerate behind one interface): ok.
- L3 (one place for all tuning parameters): yes. Needs validation: an error if a parameter is set
  (non-default) that the chosen kernel/variant does not use.

## Owner answers, round 5 (2026-12-05)

- Q27 research on GPU design principles: **settled** yes; running in background, output
  `docs/ai/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md`.
- Q16 three layers (L1 algorithm once in Prog, L2 slots/variants in Libraries/accelerate, L3 one
  tuning place; slot boundaries after research): **settled** yes.
- Q28 parameter declarations: each variant declares its own parameters in its own file (**settled**).
  Checks: unknown name -> error (yes); set but not used by the chosen variant -> error (yes); owner
  adds: a parameter that is not used at all -> error. Range check was unclear (explain).
- Q17 tuning values: not permanent; people tune for their model/use case, or an automated way
  generates them. The search space is large (many parameters, interactions). Owner wonders about a
  small ML model, or reinforcement-style live tuning that maximises node throughput (sweeps/s),
  and where training data would come from. Asked what "old input files keep working" means.
  Debug env vars (ALF_GPU_DEBUG, ALF_GPU_FAULT, ...) go into configure.sh or a debug/ directory.
- Q18: **settled** parameters > profile > default; the info file gets a "GPU INFO" box: device name
  and properties, then a section listing the tuning parameters with their sources.
- Q25: variants yes in principle, but tuning is open: the order of tuning can change the result
  (parameters interact). ML model only if worth it and feasible; risks: not worth it, wrong, needs
  retraining after code changes.
- Q26: levels 1 and 3 **settled**. Level 2: owner expected identical results per bin/sweep; the
  replay test must start from a stored initial configuration (future versions may build the
  configuration on the GPU).
- Q13: **settled** (a) second level inside monte_carlo/ along the algorithm; files to assign.
- Q23: unclear to owner what "the helper" means (explain again).

## Facts: GPU research (2026-12-05)

See `GPU_DESIGN_PRINCIPLES_RESEARCH.md`. Key points: device residency first; Intel oneMKL `?geqrf`
is hybrid (partly host, synchronous), `?getrf` on CPU for n<=256 (snippet-verified only); library for
O(N^3), fused kernels for O(N^2) glue, so slots at algorithmic steps; batching over walkers is what
QMCPACK/AFQMC/DCA++ do; offline search + table suffices for small spaces; no RL tuner found in
production HPC (unverified absence). Its item "port submatrix" is wrong: ALF already has it.

## Owner answers, round 6 (2026-12-05)

- Q28: **settled** (unknown name, unused by chosen variant, range -> error at start-up; CI test that
  every declared parameter is read by some variant).
- Q17: Accel_profile optional (**settled**). Every acceleration parameter, including N_delay and the
  update variant (standard/delayed/submatrix), lives in the acceleration profile, an F90 namelist.
  Do not trust today's defaults (e.g. which update scheme for Kondo, tV, ...): each variant must be
  tuned to its own optimum before variants are compared; some parameters must be fixed before
  others (e.g. try every delay scheme, then tune its parameters).
- Q26.2: owner asks whether the GPU summation order is better, whether the CPU order should be
  changed to match, and where exactly the order differs and why.
- Q23: **settled** yes; the shared prologue goes into `Predefined_Obs_helper_mod`.
- Tuning: exhaustive autotuning is feasible only for small systems; for large systems settings must
  be predicted. Memory is a constraint for large systems (fewer walkers fit). Also: check whether
  memory use can be reduced, and whether keeping matrices in host memory and streaming blocks to the
  GPU could allow larger systems.
- Q29: owner asks to rethink. Q30: none of the options liked; owner hint: a separate debug namelist
  next to the acceleration namelist.
- Q31: `sweep/` liked. `update/` should be split, but not as standard/special. Stabilisation should
  hold one sub-folder per scheme (householder_qr, cholesky_qr2, cholesky_qr3, ...), with a small
  module that picks the scheme from the acceleration parameters. **Note: the owner wants to revisit
  the stabilisation scheme later to find better ones.** time_displaced/ fine; wants a short info.md
  explaining each file, because the names are unreadable.
- Side idea (owner): automatic Nwrap like a thermostat: VAR_QMC gets a minimum Green precision,
  Nwrap is adjusted until it is met. Concern: Precision Green would then no longer be a good check.
  (GitHub experiments exist.)
- Research point 1 (residency): owner asked whether this is about private variables.
  Point 2 (Intel QR): known from one profile; what to do? Point 3: noted.
- Point 4 / Q34 batching: **must happen** (owner knows it pays for small sizes; a parallel level
  beyond MPI); N_walkers=1 switches it off; number of walkers possibly an acceleration parameter.
  Owner's goal: batch even **independent simulations with different parameters, models and system
  sizes**, kept independent but batched. Wants to be grilled on it; best practice unknown.
- Point 5: absence of RL tuners is no argument; are there established methods to infer settings for
  large systems from small ones?
- Point 6: make sure submatrix updates work as hoped; optimise them generally.
- Q32: slot = one algorithmic step **settled**; open: what if fusing across slots pays off, and how
  do we know what is best? Slots could run asynchronously, especially with batching ("launch once,
  re-evaluate the spawned kernel").
- Q33: **settled** yes; if counting bytes is cheap, count at run time and print in the info file
  (or measure once after equilibration).
- Q35: owner asks for the expected speed-up; does not mind decisions on the GPU since CPU/GPU are not
  bitwise anyway; implement both, switch with a flag in the debug namelist.
- Q36: everything is one connected plan; restructure first, but the structure must match the plan,
  so that afterwards AI agents can explore speed-ups (e.g. spawn a new QR variant) inside it.

## Owner answers, round 7 (2026-12-05)

- All nice ideas must be written down for later -> first `FUTURE_IDEAS.md`, now merged into `docs/ai/OPTIMIZATION.md` (Q41) (created;
  out-of-core, research point 4, Q32 points, Q35, Q39, tuner). Owner suggested CG-ALF as home.
- Q17: **settled** 1-3; no compatibility: Sequential_scheme and N_delay move to the acceleration
  namelist only (may move back later for convenience, not now).
- Q29: **settled for now**; the tuning strategy stays debatable later.
- Q30: debug namelist read **only if ALF is compiled with a debug switch**; show debug mode in colour.
- Q31: **settled** (update/local, global, continuous; stabilisation/ with dispatcher and one folder per
  scheme; one README.md per folder).
- Q34: open. At least B2 would be nice. Owner idea: different sizes run as separate MPI ranks
  (e.g. L=32 with 4 batched walkers + L=76 with 1) - probably needs PP. Asks: does batching give more
  throughput than several independent MPI walkers?
- Q38: asks whether (a) or (b) has a clear performance advantage.
- Q36: asks whether I recommend it, that optimisation and profiling are not forgotten, and at which
  level bottlenecks get fixed (does that go beyond optimisation?).
- Q39: these are optimisation; asks for my view.

## Facts (CG_ALF_PLAN.md §0)

- H100, one chain, L=24: 3.51 s/sweep (0.28 sweeps/s). 8 chains under MPS, L=24: 6.80 s/sweep per
  chain = 1.18 sweeps/s per GPU (about 4x). One chain is latency-bound (A30 L=32: 44 % of kernel time
  in ~32 000 small flush GEMMs; 65 % of host API time in stream sync). Under MPS a kernel runs 99.97 %
  of the time, but busy is not efficient.

## Owner answers, round 8 (2026-12-05)

- Q34: **settled** the goal is **B2** (model data that may differ per walker reached through the
  walker); first implementation B1; different sizes/models as separate PARALLEL_PARAMS MPI groups,
  each with its own acceleration profile and walker count; B3 dropped. Q38: (a) group routines.
- New file `docs/ai/OPTIMIZATION.md` with three levels: Tuning (L3), New variant (L2), Algorithm
  research (L1); filled with everything known so far.
- Q40: **settled** debug namelist only in DEBUG builds, red "DEBUG BUILD" banner, extra CI job for
  fault-injection tests. A default `debug.nml` goes into `Scripts_and_Parameters_files/` (parameters/
  debug) — created when the debug namelist is implemented (its switch names do not exist yet).
- Q41: **settled** all optimisation ideas from everywhere merged into one file (OPTIMIZATION.md), used
  from now on.
- Q42: Nwrap may change at run time — a requirement **only if it does not slow the code down**.

## Owner answers, round 9 (2026-12-05)

- OPTIMIZATION.md written (merged from all sources; FUTURE_IDEAS.md removed). Conflicts found: Intel
  zgeqrf already profiled (LEVERAGES 15: host-assisted, 60 % host cycles at L=28); device QR is already
  pre-pivoted (KI G7); an adaptive Nwrap controller was measured on an R&D branch (LEVERAGES 16,
  -15 %/-29 % at L=28); N_delay results disagree across machines; ALF_GPU_HOPD may not take effect
  (KI QCF4); B2/B3 names clash with progress-page cards (Q47: rename to W1/W2/W3, open).
- Q43 Libraries grouping: parallel/, io/, lattice/ **settled**. Open: linalg vs vendor linalg in
  accelerate feels inconsistent; fakeintel.c in accelerate would need the Helma jobscript comment
  changed; analysis/ - why in Libraries and not in Prog or an Analysis-side folder?; physics/ disliked -
  why is entanglement not with the observables?
- Q44: general form ok (can be restructured later). Open: profiles/ and params/ look like the same
  job - how is a profile chosen?; structure must allow replacing OpenMP offload entirely by something
  else (e.g. a new specialised Intel library) - name/structure accordingly; why would a slot call be
  slower than a direct call?
- Q45 landing order: **postponed** until after /to-spec.
- Next: owner runs grill-with-docs (to save the discussion in a better format), then to-spec.

## Facts (2026-12-05)

- fakeintel.c: fake `mkl_serv_intel_cpu_true` so CPU MKL uses Intel code paths on AMD CPUs; built by
  Libraries/Modules/Makefile; JobfileHelma.sh:59-60 names its path for LD_PRELOAD. CPU-only, not GPU.
- maxent_mod, maxent_stoch_mod, fourier_mod, histograms_v2_mod, log_mesh: used only by Analysis/
  (Max_SAC.F90), never by Prog/.
- entanglement_mod: Renyi/mutual-information replica measurements across MPI groups; uses `mpi`
  directly; used by Predefined_Obs and main.F90 (Init_Entanglement_replicas).

## Owner answers, round 10 (2026-12-05)

- Q43a: linalg proposal rejected ("come up with better ideas").
- Q43b: alternative: a descriptive Libraries folder for algorithm-independent helpers; maxent gets its
  own directory; possible top-level layout Analysis/{jackknife (ana, ana_hdf5, ...), maxent}; asks about
  a top-level bin/ for all compiled binaries (major change?).
- Q43c: entanglement_mod to Prog/observables via comm_mod **settled**; asks where "base" is.
- Q44a: **settled** one acceleration file (namelist), named in parameters (`Accel_file`), file >
  default with "untuned" warning; reading/checking code in config/.
- Q44b: sounds good; asks whether I recommend it and what examples/ does.
- Q47: **settled** W1/W2/W3.
- Q46: settle the remaining questions first, then the owner launches the skills.

## Facts (2026-12-05)

- errors_mod = error analysis (jackknife), used only by Analysis (ana_mod, cov_*). Not "base".
- matrix_mod (matrix type), mymats_mod (linear-algebra wrappers), Mat_subroutines_mod (matrix ops for
  the operator type) are used by Prog (Operator, wrapur/ul, cgr1, control, gpu_*).
- Binary paths `Prog/ALF.out`, `Analysis/ana.out` are referenced in README, .gitlab-ci.yml,
  Documentation (running.tex, maxent.tex, ...), and about 15 testsuite files (+ external pyALF).

## Owner answers, round 11 (2026-12-05)

- Q43c: **settled** `Libraries/common/` (runtime_error_mod, precdef_mod, random_wrap_mod,
  natural_constants_mod).
- Q44b: **settled** backends by technology; machine acceleration files (and debug.nml) live in
  Scripts_and_Parameters_files/ next to the machine jobscripts.
- Owner prefers the name `accelerate/` over `compute/` ("ALF exists for so many years now"); given under
  the label Q43b, read as the name for the Q43a tree - to confirm, together with the Analysis layout.

## Q43a: ten independent Haiku opinions (2026-12-05)

- 10/10: Analysis must never depend on accelerate/; the vendor-free helpers stay out of accelerate/.
  Nobody chose (b) or (c).
- 8/10: a vendor-free `Libraries/linalg/` below accelerate/ (la_* interface + host la_* reference +
  matrix_mod, mymats_mod, libqrref); vendor la_* in accelerate/backends/<tech>/ together with that
  technology's slots. 2/10: la_* interface inside accelerate/linalg/, helpers in matrix/ or common/.
- Dependency direction: common <- linalg <- accelerate <- Prog; Analysis <- linalg.
- Risks named: compile-time la_* choice vs run-time slot choice can disagree -> one technology set per
  build, run time chooses only among built variants; build check that each backend provides its full
  set; CI check that nothing in linalg/ or Analysis/ USEs accelerate/.
- fakeintel.c: backends/host/ (6) or build tools (4).
- Fact: mymats_mod and Mat_subroutines_mod both USE linalg_mod (la_*); Analysis uses mymats_mod and
  matrix_mod, so it needs the host la_*. Mat_subroutines_mod is used only by Prog (Operator, OpTTypes,
  OpT_time_dependent, gpu_state).
- Owner Q43b follow-up: what stays in Libraries -> everything the simulation needs, incl. what Analysis
  also uses; only errors_mod, maxent*, fourier, histograms*, log_mesh move (fourier/histograms/log_mesh
  have no user at all).

## grill-with-docs session (2026-12-05)

- Wrote GLOSSARY.md (repo root), docs/adr/0001-0009, docs/ai/DESIGN_PRINCIPLES.md (draft: rules, each
  linked to its ADR; owner: "whatever is best for to-spec").
- Q43: **settled** the planned tree; ADR 0003 accepted. Q48: **settled** walker = one Markov chain.
- Q49: owner read it as "where does the stabilisation scheme code live": schemes are not the stabilisation
  step itself; proposes they live in Libraries, possibly in an "experimental" directory for everything to
  try. To clarify (setting location vs code location).
- Q50: **settled** tempering replicas inside one walker group is a later option; restructuring keeps
  separate MPI groups; exchange must be its own algorithm step. Owner asked whether that is W1 (it is W2
  or beyond, see reply).
- Q50 follow-up (owner): if the temperature differs, walkers with fewer time slices must not wait for
  walkers with more -> recorded as OPTIMIZATION.md L1.13.
- Q52: **settled** no experimental/ folder; new schemes/variants live at their final place with status
  `experimental` in their declaration; selectable only with `allow_experimental = .true.`; marked in the
  GPU INFO box and the folder README; graduating = flipping the status; failed ones deleted and recorded
  in OPTIMIZATION.md.
- Q49a: owner finds it no longer clear; asked for 5 Haiku opinions on "before vs proposal".
- Q49a, five Haiku opinions on the stabilisation proposal (2026-12-05):
  - all 5: Nwrap stays in VAR_QMC; one key `stab_scheme` + `allow_experimental` in the acceleration file.
  - all 5: the rule "acceleration file = speed at given accuracy" does not hold: the scheme changes
    accuracy (CholeskyQR2 loses orthogonality on ill-conditioned matrices), so do QR_PREPIVOT and the CGR phase source.
  - fact: STAB3/STABLOG change the UDV storage layout (~50 #if in udv_state, gpu_stab, gpu_tau); a scheme
    with another storage cannot be picked at run time. STAB1/2 use UDV_WRAP; GPU refuses STAB1/2.
  - fact: Control_PrecisionG aborts above G_thresh=10 (or ALF_UNSTABLE_THRESHOLD), warns above 1e-3.
  - fact: ALF_CGR_LU / ALF_GPU_CGR_LU choose the determinant-phase source (tracked vs LU), not a scheme.
  - risks: two selectors (-D flags vs file) can disagree -> start-up check; scheme math in Prog and its
    kernels in Libraries feels split; mapping missed cgr2_2 (time_displaced) and UDV_WRAP.
- Q49b: **settled** parameters (VAR_QMC) = *what* is simulated (model, physics, statistics, Nwrap);
  acceleration file = *how* it is computed (every choice of method or implementation, even if it changes
  rounding); the precision guard checks that the how does not break the what. Owner: "the most logical split".
- Q49c: **settled** STAB3/STABLOG stay compile-time (storage layout); the file only offers schemes with the
  same storage; start-up check that stab_scheme matches the build.
- Q49d (env vars: ALF_CGR_LU, ALF_UNSTABLE_THRESHOLD, QR_PREPIVOT): owner asks to rethink; 5 Haiku opinions.
- Q49e: **settled** scheme maths in Prog/monte_carlo/stabilisation/<scheme>/, kernels in accelerate/backends/
  (same rule as every slot); cgr2_2 -> time_displaced/, UDV_WRAP -> stabilisation/householder_qr/; the
  stabilisation README explains step / scheme / variant in three lines.
- Q49d, five Haiku classifications of all run-time switches (P what / A how / D debug / X delete), checked:
  - P (5/5): ALF_UNSTABLE_THRESHOLD (decides which runs are accepted; T4 plans 1e-4 as production guard).
  - A: ALF_CGR_LU and ALF_GPU_CGR_LU values 0/1 (tracked vs LU phase, one shared key) (5/5); QR_PREPIVOT
    (fact: the device default IS the pre-pivoted QR, gpu_stab_mod:43; CPU analogue = -DQR_PREPIVOT; stays a
    build switch; variants 2/3 = X candidates); ALF_GPU_TL/TR/VB, HOPD, HOSTFT, VXB/_M/_NT/_NAT; ALFSH_ASYNCBLK/
    BLKFUSE/BLKPF/OBSCORR; ALF_HIP_QR; ALF_SHM_CHUNK_SIZE_GB; ALF_GPU_DISABLE (= choose the host backend).
  - D: ALF_CGR_LU=2 (compare both, abort), ALF_CGR_FAULT, ALF_GPU_SELFTEST, ALF_GPU_FAULT*, NOUPDATE, NOOBS,
    VXB_DBG, UPROF (fact: read in gpu_uprof_mod:50), ALF_HIP_KERNELS (wrong on AMD, KI R2).
  - X: ALF_GPU_DEBUG (replaced by the debug build). Later X candidates: LU phase path, HOPD (worse PG, G2).
  - Not classified yet: ALF_GPU_STAMP, ALF_GPU_STAMP_UPD, ALF_GPU_NS (run time), ALF_GPU_CC (build time).
  - Fact: gpu_state_mod.F90:475-485 refuses every ALF_GPU_* except DISABLE/DEBUG in production, so today the
    GPU tuning knobs are debug-only; the ALFSH_* and CPU switches are read silently.
- Q53: **settled** GPU tuning switches move to the acceleration file with status `experimental`; normal
  selection only after the variant passed its test against the host.
- Q54: **settled** the LU phase path, HOPD and QR_PREPIVOT v2/v3 are NOT deletion candidates: they stay as
  `experimental` (otherwise the work has to be redone if they turn out useful). Every experimental feature
  gets a small README.
- Q55: **settled** (owner: "okay"): full inventory of every get_environment_variable with target P/A/D/X as the
  first step of the settings part; CI fails if an environment variable is read outside accelerate/config/;
  ALF_GPU_CC stays a configure.sh build variable.
- Grilling finished 2026-12-05; next: /to-spec.

- Published 2026-12-05: spec = luisthremer/ALF#2 (ready-for-agent), CI ticket = #3 (needs-triage). Issues enabled on the fork; interaction limit collaborators_only until 2027-06-05.
- Tickets published 2026-12-05: #4-#33 as sub-issues of #2, native blocked-by edges. Frontier at start: #4 (build sub-folders), #8 (main prototype, ready-for-human), #16 (replay test).
