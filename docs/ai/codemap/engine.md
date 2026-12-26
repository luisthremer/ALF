# ALF code map: QMC engine (Prog/, written at Code-modularity af22b976)

Scope: `main.F90`, `qmc_*_mod.F90`, `Wrapgr_mod`, `upgrade_mod`, `lowrank_update_mod`, `wrapul/wrapur`, `cgr1/cgr2_2`,
`UDV_WRAP`, `udv_state`, `QDRP_decompose`, `tau_m/tau_p`, `Global_mod`, `Langevin_HMC_mod`,
`control_mod`, `Set_random_mod`. All paths relative to `Prog/`. Line numbers are for this HEAD.
Conventions: `nf` = flavour index 1..N_FL; `nf_eff` = index over computed flavours,
`nf = Calc_Fl_map(nf_eff)`; every flavour loop in the engine runs over `nf_eff = 1..N_FL_eff`.
After every Green-function/weight evaluation the engine calls `ham%weight_reconstruction` /
`ham%GR_reconstruction` when `reconstruction_needed` (fills non-computed flavours).

---------------------------------------------------------------------------------------------
## 1. Modules

### main.F90 — `Program Main` (since ALF#9)
`QMC_init`, walker groups and initial walker set-up (`Groups_build`, `Walker_alloc`, `Engine_begin`, `Walker_init_GR`),
bin/sweep/group loops with every algorithm call (`Schedule_groups`, `Advance_group`), `QMC_finalize`. No `#if`: the calls
that depend on the build go through `qmc_hooks_mod`. Owns `walkers(:)` and `groups(:)`.

### init/qmc_init_mod.F90 — start and end of a run (ALF#9)
- `QMC_init(walkers, NBin_eff)` starts MPI, checks the lock and selects the restart input.
  With a published set it defers `Claim_run_directory` and `Tempering_probe` until after
  `Set_up_groups`, parameter and acceleration input, and `Set_preflight`. Plain runs claim the
  folder before group setup. Both paths initialise shared memory before model setup.
  Module state includes `file_info` (protected), `file_git_info`, `chunk_size_gb`, `igroup`.
- `QMC_finalize(walkers, NBin_eff, bin_lost)`: Walker_dealloc, Lowrank_finalize, Clear_Ham_state,
  shared memory, Control_Print, Write_info_end, RUNNING removed, MPI_FINALIZE.

### montecarlo/qmc_hooks_mod.F90
`Engine_begin` / `Engine_end` (state of the walker groups on the device, nothing in a CPU build, via `device_path_mod`)
and `Flush_diagnostics` (end of a bin: device observables, replay, trace).

### qmc_walker_mod.F90 — walker state
- Each `qmc_walker_t` owns its fields, stream, `GR(Ndim,Ndim,N_FL)`, precision copy `Test(Ndim,Ndim)`,
  `Phase`, `Phase_array(N_FL)`, `udvl(N_FL_eff)`, `udvr(N_FL_eff)`, `NSTM`, `Stab_nt(0:NSTM)` and
  `udvst(NSTM,N_FL_eff)`. The scratch contexts `cgr`, `tau` and `measure` have separate lifetimes. With walker groups
  `GR` is the walker's plane of `group%ctx%G`.
- `Walker_layout(walker, Ltrot, Nwrap)` (100): NSTM = ceil(Ltrot/Nwrap); Stab_nt(n)=n*Nwrap, Stab_nt(NSTM)=Ltrot.
- `Walker_alloc` prepares `walker%cgr` and `walker%measure`. For `Ltau=1` it prepares `walker%tau` for the
  selected finite-temperature or projector algorithm. It initialises the left and right UDV states and the
  final left storage entry.
- Reserve work before the first write, complete it after the last reader, and release it with `Walker_dealloc`.
  Overlapping use, reuse after invalidation and release during a call are errors. The device state of the groups is
  released (`Engine_end`) before walker teardown. See [device memory](accelerate.md#4-device-memory-and-synchronisation).
- `Walker_init_GR(walker)`: the stack from the fields (slot langevin_forces: `Stack_rebuild`): left propagation Ltrot→0
  storing udvst, G at slice 0 and Phase_array, then `Assemble_phase`.
- `Walker_set_nwrap(walker, Ltrot, Nwrap)` (#24): between sweeps, rebuilds Stab_nt, udvst and the left storage for a
  new Nwrap (nothing if the layout is unchanged); afterwards bit for bit a walker started with that Nwrap.
- The stabilisation point is `Stabilise_group(group, nst, dir)` of `sweep/slice_stabilise_mod.F90`: the slot of
  `stabilisation_mod` carries out the operations of the step for the group, then `Finish_phase` (`weight_phase_mod`)
  applies the precision guard and the phase to each walker.
- `Reset_udv(udv(:), side)` (`sweep/stack_rebuild_mod.F90`): reset to identity or trial WF (projector).
- `Walker_view(walker)` binds the fields, generator, report and update work to the parameter group
  and logical ID. Supply a live `TARGET` or pointer. `Walker_assert_ready` checks both owners and refuses
  unfinished draws, proposals, snapshots or low-rank updates. It runs before binding views, between steps
  and before checkpoint output. It does not synchronise device work. See §5.
- `Walker_declare_settings` declares `walker_group_size` (acceleration file, default: all walkers of the process).
  For multiple walkers it also offers the experimental `walker_parallel` switch (off by default).
  `Walker_group_check` requires it to divide `N_walkers`. `Walker_group_count/_first/_last`
  give the number and bounds of the consecutive groups.
- A walker group (`qmc_group_mod`, `walker_group_t`: `Groups_build`, `Group_begin`, `Group_end`) holds the context
  `group_ctx_t` whose array `G(n,n,nfl,nw)` is the Green function of its walkers.

### qmc_sweep_mod.F90 — sequential sweeps (32–211)
- `measure_schedule_mod` (same folder): the measurement schedule as data, one entry per walk of a sweep that can measure
  (kind, runs per sweep, slices measured at equal time). `Measure_schedule_build` fills it once per run, called by
  `Sweep_parallel_setup`; `Measure_walk(which)` returns an entry, `Measure_per_sweep` the counts that
  `restart_set_mod` compares with the progress counters. Change the schedule there and in the literals of
  `88-measure-schedule`, and in the places that still decide themselves (listed in the module header): the Langevin
  update (`LANGEVIN_FORCES` is read only by the counter check), the driver's test of `get_sequential()` in the HMC and
  MALA steps, the tau walks' own test of the scheme name, and `Restore_continuous_cache`.
- `Sweep_up(group)`: τ = 0→Ltrot; see §2. Equal-time measurement on the slices of the entry `LOCAL_UP` (down: `LOCAL_DOWN`).
- `Sweep_down(group)`: τ = Ltrot→1; stabilisation, Tau_p mid-sweep (projector), final G on slice 0,
  Tau_m (finite T, Ltau=1) at the end, Tau_p fallback.
- One slice loop for the whole group; each step of a slice takes the group and makes one slot call for it. The steps sit
  in `slice_update_mod` (`Wrap_slice`, `Update_slice`), `slice_stabilise_mod` (`Stab_begin_group`, `Stabilise_group`),
  `slice_measure_mod` (`Measure_slice`) and `tau_walk_mod` (`Tau_p_group`, `Tau_m_group`).
  The walkers of a group share `Stab_nt`.
- To enable host concurrency (#349), use an OpenMP noMPI host build, set `N_walkers` to a multiple of
  `walker_group_size > 1`, and set both `allow_experimental = .true.` and `walker_parallel = .true.` in
  the acceleration file. `Sweep_parallel_setup` requires the standard grouped host variants, finite
  temperature, sequential updates only, diagonal discrete rank-one operators and a model that declares
  `host_parallel_safe` (currently discrete Hubbard). The model's hooks must use read-only shared state,
  write only to their arguments and avoid random draws, output and collectives.
  The team size is capped by the group width and the OpenMP worker limit. Use a thread-safe BLAS and
  LAPACK with one thread per call to avoid nested teams. The runtime can reduce the actual team size.
  `Stab_each_walker` runs the stabilisation of each owner with its fields and scratch. `Stabilise_finish`
  then performs the precision and phase checks serially in sweep order. The equal-time slot gives each
  worker a separate `Symm` matrix and selects each destination by logical ID. Wrap and local updates,
  legacy draws, replay, time-displaced measurements, pooling and output remain serial. The test
  `walkers-overlap` records actual host steps on distinct workers and checks a deliberately serial run.
- `group_schedule_mod` (same folder): the order in which the walker groups advance. In a GPU build one host thread per
  group unless `independent_groups = .false.` or a property of the run forbids it (info file says why).

### qmc_driver_mod.F90 — tempering, global moves, continuous-field global updates, per walker group
- `Tempering_step(group)`, `Global_step(group)`: per walker `Tempering_exchange` / `Global_Updates`; both invalidate the
  force caches.
- `Langevin_update(group, NSW)`, `HMC_update(group, NSW)`, `MALA_update(group, NSW)`: loop over the group around the
  private one-walker bodies `*_update_walker`:
  - Langevin: `Langevin_HMC%update(...)`, then Tau_p (NST=0) or Tau_m if Ltau=1; bind the forces to the retained field with remember.
  - HMC: N_HMC_sweeps × `Langevin_HMC%update`; between trajectories calc_Forces + `Langevin_HMC_Reset_storage`;
    measurements only if `.not. sequential`.
  - MALA: same with `Metropolis_Langevin` and N_Global_MALA_sweeps; invalidates cached forces if any other update ran.
USEs: Langevin_HMC_mod, Tau_m_mod, slot_forces_mod, QMC_runtime_var, tempering_mod, Global_mod.

### qmc_setup_mod.F90 — one-time setup + info file (35–465)
- `Setup_model(N_op)` (103): `Fields_init(Amplitude)`, `Alloc_Ham(ham_name)`, `ham%Ham_set`,
  `Validate_Ham_Variables`, g_t size checks for Op_V/Op_T (116–136), `Setup_flavor_map`,
  projector WF check, `set_default_values_measuring_interval`, `Hop_mod_init`. Returns N_op=size(Op_V,1).
- `Setup_walker_fields` resolves restart inputs before calling `Setup_fields(nsigma,N_op,...)`
  per walker. It allocates fields with the model's shared vertex layout, sets the generator, calls
  `ham%Hamiltonian_set_nsigma` and uses `Fields_in` to install the starting configuration.
- `Setup_update_schemes(nsigma,N_op,file_info)` global-τ sampling params (default or `ham%Overide_global_tau_sampling_parameters`),
  Langevin overrides, `check_MALA_variables` and `check_update_schemes_compatibility` (locks runtime settings).
- `Setup_continuous(walker)` calls `Langevin_HMC%make` and `Metropolis_Langevin%make` for the selected schemes.
- `Write_info_parameters` (268), `Write_info_start` (401), `Write_info_end` (423), `Init_hdf5_file` (444, HDF5).

### Wrapgr_mod.F90 — moves inside one time slice
The walker allocates `updates%gr_st` on first use for MALA and frees it in `Walker_dealloc`.
Multi-flip moves use the local update slot's save, commit and restore operations (§5).
- `Wrapgr_PlaceGR(lanes,GR,m,m1,ntau)`: moves G inside a slice from "after vertex m" to "after vertex m1"
  (Op_Wrapup N_type 1+2 forward, Op_Wrapdo 2+1 backward).
- `Wrapgr_Random_update(lanes,GR,m,ntau,PHASE,N_Global_tau)`: N_Global_tau moves from
  `ham%Global_move_tau(T0_Proposal_ratio,S0_ratio,Flip_list,Flip_length,Flip_value,ntau)`;
  for Flip_length>1 commit or restore the snapshot after the final decision.
- `Wrapgr_Langevin_update(lanes,GR,m,ntau,PHASE,N_Global_tau_MALA,Delta_t,Max_Force)`: MALA on a
  `ham%Global_MALA_move_tau` flip list (type-3 fields only); forces via `calculate_Force`; own Metropolis accept.
- `Wrapgr_MALA_visit(lanes,GR,n,nt,dir,Phase,Delta_t_MALA,Max_Force)`: sequential MALA of one vertex.
- `wrapgr_sort` generic. `Wrapgr_Test`: debug only.
### upgrade_mod.F90 — single-vertex Metropolis update
- `Upgrade2(lanes,G,nw,n_op,nt,Phase,prop,final,explicit_g)`: one visit of nw walkers. See §4. `Commit_slice` takes the
  decisions of a whole block; `Final_decide` is the decision of one walker.

### lowrank_update_mod.F90 — delayed and submatrix sequential update (added after af22b976)
Selected by `Sequential_scheme` = "standard" (default, nothing allocated) | "delayed" | "submatrix" and
`N_delay` in the acceleration file (`accel_config_mod`, declared by `Lowrank_declare_settings`). Read the module header ("HOW IT WORKS") first.
- Pending form: delayed `G = G0 - X Y^T`; submatrix `G = G0 - G0(:,S) M (E_S^T - G0(S,:))`; flushed by one
  ZGEMM (`Lowrank_flush`) at the pending rank limit, before any non-eligible vertex and at the end of every slice.
- `Lowrank_init(scheme, N_delay, Nt_start, Nt_end, file_info)` from `Setup_update_schemes`;
  `Lowrank_finalize` from `QMC_finalize`.
- Variants delayed, submatrix, auto of the slot local_update (ticket #22; `Lowrank_*_slot`, offered by
  `Lowrank_declare_settings`); the shell calls the slot, not this module: `Local_wrap` (flush unless
  `Lowrank_eligible(n)` and not explicit_g, then the wrap and `Lowrank_wrap_hook`), Upgrade2's `Local_ratio` /
  `Local_accept` (`Lowrank_propose` / `Lowrank_accept`), `Local_flush` (slice bracket:
  `Lowrank_tune_slice_begin/_end` for the timed N_delay = -1).
- The walker allocates `updates%pending` arrays on first use for the selected scheme. Eligibility,
  layout, N_delay, timing and aggregate counters belong to the run.
- Rank r >= 2 accepts in Upgrade2's grouping (`Accept_xtri`; submatrix: non-diagonal ones flush and go to G
  directly, `Accept_direct`), KNOWN_ISSUES G11.
- Tests: `testsuite/Lowrank.tests` (36-lowrank-unit; lowrank-compare-schemes: same configurations as
  standard; 62-rank-r-precision: Precision Green of delayed / submatrix within 2x of standard). Derivations: `Documentation/lowrank.tex`, `Documentation/lowrank/*.md`.

### wrapul_mod.F90 / wrapur_mod.F90 — propagation + UDV (no state)
- `WRAPUL(NTAU1, NTAU, UDVL)` (wrapul:37): left prop. $(B(\beta,\tau_1))^\dagger \to (B(\beta,\tau))^\dagger$, NTAU1>NTAU.
  Default build (112–137): `Op_mmultR(...,'c')` + `Hop_mod_mmthlc` on udvl%U, then `%decompose`, `%testscale`.
  STAB1/STAB2 (58–110): explicit TMP product + `UDV_WRAP_Pivot`.
- `WRAPUR(NTAU, NTAU1, UDVR)` (wrapur:37): right prop. $B(\tau,1)\to B(\tau_1,1)$, NTAU1>NTAU.
  Default (103–128): `Hop_mod_mmthR` + `Op_mmultR('n')` on udvr%U, `%decompose`, `%testscale`. STAB1/2: 56–102.
  Note argument order differs: WRAPUL(high, low), WRAPUR(low, high).

### cgr1_mod.F90 — equal-time G from UDV pair
Phase source (default, STAB3, STABLOG branch; acceleration key `cgr_phase` (`tracked` = 0, experimental `lu` = 1) and debug switch `cgr_phase_check` (= 2); formerly env `ALF_CGR_LU`, ticket #18): 0 = default since
cpu-s1 (CG-ALF S1): phase of det(U_R^dagger U_L) = det_U(R) conj(det_U(L)) from the tracked `det_U` of the UDV
states, no LU; 1 = LU (`DET_C_PHASE` of U_R^dagger U_L, underflow-safe, KNOWN_ISSUES "Determinant phase
underflow"); 2 = both, compared at every CGR (`CGR_phase_compare`, stop above 1e-8; summary on stdout from
`CGR_dealloc`). The debug switch `cgr_fault = det` (debug build; formerly `ALF_CGR_FAULT`) flips the tracked phase (test). An untracked U stops the
run when this phase is required. STAB1/STAB2 keep their own LU.
`CGR_workspace` holds the size-dependent matrices, permutations, pivoting and QR scratch for one
walker. `CGR` and `CGRP` reserve the supplied context for one solve. The debug phase comparison
counts and maximum belong to that same context and are printed on release.
- `CGR(PHASE,NVAR,GRUP,udvr,udvl,ctx)` computes $G=(1+U_R D_R V_R V_L D_L U_L)^{-1}$ (in ALF's storage convention),
  PHASE = phase of det. NVAR=1: large scales in DL; NVAR=2: in DR. Dispatches to CGRP if `.not.allocated(udvl%V)` (projector).
  STAB1/2 keep their LU. The default, STAB3 and STABLOG branches call `QDRP_factor` with preallocated work.
- `CGRP(phase,GRUP,udvr,udvl,ctx)` computes the projector result $G = 1 - U_R (U_L^\dagger U_R)^{-1} U_L^\dagger$.

### cgr2_2_mod.F90 — time-displaced G at a stabilisation slice
- `CGR2_2(GRT0,GR00,GRTT,GR0T,udv2,udv1,LQ)` (199): from right UDV `udv2` (0→τ) and left `udv1` (β→τ)
  builds the $2LQ\times2LQ$ block inverse; returns G00, G0T, GT0, GTT. Branch on larger D(1).
- `solve_extended_System` (97 STAB1/2 | 157 default), `get_blocks(A,B,C,D,INP,LQ)` (56). No state.

### UDV_WRAP_mod.F90 (43–240) — `UDV_Wrap_Pivot(A,U,D,V,NCON,N1,N2)` (54 STAB1 | 125 else; column-norm pivoting
+ phase fix via `Pivot_Phase`), `UDV_Wrap(A,U,D,V,NCON)` (212; QR then SVD). Used by STAB1/2 paths,
CGR2_2 STAB1/2, `Stack_det_host` (Global_mod).

### QDRP_decompose_mod.F90 — `Module QDRP_mod` (40)
- `QDRP_decompose(Ndim,N_part,Mat,D,IPVT,TAU,WORK,LWORK)` (225): `la_zgeqp3` pivoted QR; D = |R_ii|, R rows scaled;
  allocates WORK (caller deallocates).
- `QDRP_factor(Ndim,N_part,Mat,D,IPVT,TAU,WORK,LWORK,RWORK)` performs the same factorisation
  with caller-supplied buffers. `CGR_alloc` queries their size once. The general `QDRP_decompose`
  interface remains available to callers with call-local work, including CGR2_2.
- `Pivot_phase(Phase,IPVT,N_size)` (268): sign of permutation.
- `QDRP_prepivot(...,variant,nb)` (77): test-only pre-pivoted QR (variants 1 static norm sort, 2 two-pass, 3 blocked
  re-ranking), same contract as `QDRP_decompose`; used by the CGR / CGR2_2 QRs only with `-DQR_PREPIVOT[=v]`
  (`QR_PP_VARIANT`, `QR_PP_NB` from `-DQR_PPNB`). See docs/archive/reports/phase2/CPU_QR_PREPIVOT.md.

### udv_state_mod.F90 — `Type UDV_State` (86–111)
Fields: `U(ndim,n_part)`, `V(n_part,n_part)` (finite T only; absent in projector), `D(n_part)` or, with STABLOG,
`L(n_part)` (log scales), `ndim`, `n_part`, `side` ('l'/'r'), `det_U` = det(U)/|det U| and `det_ok` (tracked by
every writer of U: reset 1, decompose from the reflectors via `Householder_det_phase(TAU,N)` times the column-1
phase, assignment and MPI_Sendrecv copy; used by CGR, `cgr_phase`).
Methods: `alloc(t[,t_part])` (132), `init(t,side[,P])` (169), `dealloc` (295), `reset(side[,P])` (321),
`assign` / `=` (398; deep copy), `decompose` (449; QR with pivoting of U·D, V updated, STABLOG variant),
`print`, `setscale`, `getscale`, `testscale` (254; NaN abort / overflow warnings), `MPI_Sendrecv` (602, MPI).
"Projector" ⇔ `.not. allocated(%V)`.

### time_displaced_mod.F90 — slot time_displaced (ticket #26)
The operations `Tau_step_begin`, `_open`, `_slice`, `_stab`, `_end` take a `tau_pass_t` (lanes, phase, G and the
walker's work, stack and measurement contexts). Host variant in `tau_m_mod`; device variant in `device/dev_tau_mod`.
Tests without `Setup_accel` call `Tau_m_declare_settings()` and `Tau_step_pick('host')`.

### tau_m_mod.F90 — time-displaced measurements
`Tau_bind(pass, walker)` binds a pass to a walker; `Tau_run(passes, stab_nt, start, lo, hi, cache_only)` walks the passes
of a group through the slot (start, per slice, stabilise at Stab_nt, end) for finite temperature and projector, measures
through `Measure_tau` and, with Langevin/HMC, computes the forces of every slice. `PROPR(nsigma,AIN,NT)` applies
$A\leftarrow B(NT)A$ and `PROPRM1(nsigma,AIN,NT)` applies $A\leftarrow A B^{-1}(NT)$. Public (used by tau_p).

### tau_p_mod.F90 — time-displaced measurements, projector (42–361)
The projector variant uses the four matrices and right propagation of `walker%tau` together with
its `GRUP`, `GRUPB` and `temp` buffers. It passes the walker's separate solver to CGRP.
- `Tau_p(work,solver,measure,lanes,udvl,udvr,udvst,GR,PHASE,NSTM,STAB_NT,NST_IN,LOBS_ST,LOBS_EN)` — input G on Stab_nt(NST_IN) ≤ Thtrot+1,
  storage full of left props for Stab_nt > that. Propagates to Thtrot+1, then measures (`Measure_tau`) for
  τ ∈ [0, Ltrot-2·Thtrot] with CGRP checks at Stab_nt (217–289); NCHECK fallback (300–317); Langevin/HMC tail (319–352).

### Global_mod.F90 — global (space-time) updates
- `Global_Updates(lane,stack,Phase,GR,N_Global)` starts and ends with storage full of left props, G on slice 0. Weights
  through `Stack_det` (slot langevin_forces); N_Global proposals `ham%Global_move_log_T0`; `Compute_Ratio_Global`;
  `Decide_move`; accept or restore the fields; at end `Stack_rebuild` gives G and Phase. Counters:
  `Control_upgrade_Glob`, `Control_PrecisionP_Glob`.
- `Compute_Ratio_Global(...)` (function): $T_0\,W(\sigma')/W(\sigma)$, incl. Gama, $e^{N_{SUN}\, g\,\alpha\,\Delta\phi}$,
  `ham%Get_Delta_S0_global`.
- `Det_phase(sigma, phase_det, phase)` and `Stack_det_host(lane, stack, rebuild, Phase_det, Det_Vec)` (log|det| per
  flavour and phase; the host variant of the stack determinant).

### tempering/tempering_mod.F90 — parallel tempering (program variant)
`Tempering_due(NSW)`, `Tempering_exchange(walker)` → `Exchange_Step` (swaps fields between parameter sets; on acceptance
recomputes storage and G or exchanges them via MPI), `Tempering_init_obs`, `Tempering_print`.

### Langevin_HMC_mod.F90 — Langevin / HMC / global MALA (36–1052)
- `Type Langevin_HMC_type` (69–93, private components): `scheme` (enum none/Langevin/HMC/MALA, 63–68),
  `Update_scheme` (string), `L_Forces` (cached forces valid), `Delta_t_running`, `Delta_t_Langevin_HMC`, `Max_Force`,
  `Leapfrog_Steps`, `Det_vec_old`, `Phase_Det_old`, `Forces(N_op,Ltrot)` (complex), `Forces_0(N_op,Ltrot)` (real).
- Each walker owns two instances: `Langevin_HMC` (Langevin or HMC), `Metropolis_Langevin` (global MALA).
  Each instance binds its force and determinant data to the exact retained field. A model and its
  integrator settings are fixed at setup. Global and sequential updates, tempering exchanges and
  changes of stabilisation layout invalidate both caches. Proposal snapshots live only within the call.
  A rejected HMC trajectory refreshes the force before reuse. Rejection never rewinds the generator.
  The legacy L4 block does not identify a Hamiltonian. After stack setup, `Restore_continuous_cache`
  reconstructs the original final force pass and HMC determinant once, without measurements or
  draws. For Ltau=1, only exact agreement with the full block permits reuse of that pass.
  For Ltau=0, HMC computes the ordinary initial force and determinant directly and uses them
  once even if a different backend wrote the file. On a mismatch, HMC keeps the phase
  before that pass for acceptance and the phase after it for the first half step, just as
  it does with no cache. No saved number enters a proposal.
  Mixed updates never restore a cache.
  On device, a resumed continuous run resets the stack through the same forces variant as the
  previous trajectory. This also applies when the optional cache is absent or invalid.
- Methods: `make`=`Langevin_HMC_setup` (742), `clean` (862), `Wrap_Forces`=`Wrapgrup_Forces(this,nsigma,Gr,NT1)` (201;
  propagates G NT→NT1 as a sweep does, without updates, and stores the forces of slice NT1), `Update`=`Langevin_HMC_update`
  selects the scheme. `calc_Forces` is `Langevin_HMC_Forces(this,lanes,Phase,GR,stack,measure,
  LOBS_ST,LOBS_EN,Calc_Obser_eq)` ( full up-sweep computing forces, stabilising, optionally measuring),
  `remember`, `matches`, `invalidate`, `get_Update_scheme`, `get_Delta_t_running` (1001).
- `Langevin_HMC_Reset_storage(lane,stack,Phase,GR)` rebuilds left
  propagations and G at slice 0. `calculate_Force` evaluates one type-3 vertex for MALA.
The stack operations are those of the slot langevin_forces (`slot_forces_mod`); `Global_mod` supplies the weight ratio.

### control_mod.F90 and walker_report_mod.F90

- Each walker owns a `walker_report_t`. Its `stats` contains raw sums, maxima and counts for Green
  functions, phases, acceptance, forces and grouped calls. `Control_init(Group_Comm,walkers%report)`
  clears statistics before initialisation of the Green functions and again before production. It
  leaves the replay cursor and trace accounting intact. The rank owns the clock, group information
  and immutable precision threshold.
- `Control_upgrade`, `Control_PrecisionG` and the other accumulating routines take `stats` first.
  `Control_summary` pools raw data in ascending logical ID order before `Control_Print` computes
  ratios and reduces them over ranks. The lowest ID in each group counts each grouped call once.
  A collective empty-bin error flushes each rank's diagnostic before the group terminates.
- Each walker's local update state counts low-rank proposals, accepts and flushes across slices; the rank pools the
  counters at finalisation. The device engine counts its stack rebuilds and kernel launches and writes them with its
  seconds per stage to the info file.
- `Replay_init` reads the run mode once. A decision is identified by parameter group, logical ID,
  event kind, consecutive decision ordinal and strictly increasing scalar draw position. A skipped
  proposal may consume random numbers without producing a decision. A queued acceptance uses its
  ticket's position even if more draws have been prepared. Record the original uniform and natural
  comparison before forcing. A comparison made on the device keeps the unavailable-value markers.
  Retire the ticket once on either outcome. The stream and report each have one caller at a time.
- The rank owns file units. The walker produces each event and tracks its last decision and counts
  of submitted and written rows. The synchronous writers drain before the next submission. At the bin
  boundary `Flush_diagnostics` completes writes before output. Finalisation checks counts, EOF and
  close status before the completion marker. A successful process exit is also required. See
  [build.md](build.md) for filenames. No cursor is added to the checkpoint.

### Set_random_mod.F90 — `module set_random` (33)
- `Set_Random_number_Generator(File_seeds,Seed_in,rng,igroup,id,...)` reads the existing seed line and
  starts the walker's generator with `rng%fresh`. The rank and walker mapping is in §5.

---------------------------------------------------------------------------------------------
## 2. Call graph of one run

```
main (main.F90; the set-up lines below up to Setup_continuous are in QMC_init, line numbers are old)
├─ read_and_broadcast_QMC_var_and_ham_name            main:281  (QMC_runtime_var:917; reads VAR_QMC, VAR_HAM_NAME)
├─ Setup_accel → [published set] Set_preflight → Claim_run_directory → Tempering_probe
├─ qmc_setup_mod:Setup_model(N_op)                    main:284  → ham%Ham_set, Setup_flavor_map, Hop_mod_init
├─ apply_CPU_MAX_policy                               main:287
├─ qmc_setup_mod:Setup_walker_fields                    → Setup_fields, Fields_in
├─ Init_hdf5_file (HDF5)                              main:297
├─ Control:control_init; ham%Alloc_obs(Ltau)          main:301–302
├─ qmc_walker_mod:Walker_layout                       main:304
├─ qmc_setup_mod:Setup_update_schemes(nsigma,N_op,file_info) → lock settings
├─ qmc_setup_mod:Setup_continuous(walker) → allocate each selected sampler
├─ Groups_build → Walker_alloc → Engine_begin → Walker_init_GR (stack Ltrot→0, G at slice 0)
├─ Control:control_init (again)                       main:324
└─ DO NBC=1,NBin                                       main:326
   ├─ ham%Init_obs                                    main:332
   ├─ DO NSW=1,NSweep                                 main:337
   │  ├─ [TEMPERING] Tempering_step → Exchange_Step     (every N_Tempering_frequency sweeps)
   │  ├─ [Global_moves] Global_mod:Global_Updates      main:346
   │  ├─ [scheme=LANGEVIN] qmc_driver:Langevin_update  main:350 → Langevin_HMC%update (Langevin_HMC_update case Langevin)
   │  │        → calc_Forces (Langevin_HMC_Forces: Wrap_Forces, WRAPUR, CGR, ham%Obser) → field step → Reset_storage
   │  │        → Tau_m / Tau_p if Ltau=1
   │  ├─ [scheme=HMC]  qmc_driver:HMC_update           → leapfrog with ham%Apply_B_HMC, Stack_det
   │  ├─ [MALA]        qmc_driver:MALA_update          main:358 → Metropolis_Langevin%update (case MALA, ham%Global_MALA_move)
   │  └─ [sequential]  qmc_sweep:Sweep_up; Sweep_down
   ├─ ham%Pr_obs; [TEMPERING] Tempering_print
   ├─ [Set_writes_v2()] Set_publish_walkers(walkers, NBC) or [plain] Fields_out per walker
   └─ make_truncation (CPU_MAX)                        main:378
teardown: Engine_end, then QMC_finalize (Walker_dealloc, Clear_Ham_state, Control_Print, Write_info_end), Groups_free
```

Sequential sweep detail (every step one call for the walker group):
```
Sweep_up (qmc_sweep_mod)
  Stab_begin_group(group,+1)
  DO NTAU=0,Ltrot-1
    Wrap_slice(group,plan,NTAU,+1) → Update_slice
      Propagate_slice(G,..,ntau1,+1): slot (kinetic B_T(ntau1) wrap)
      per visit n: Local_wrap → propose (visit_mod) → Upgrade2 → Local_wrap, or Local_block for a whole run
      [N_Global_tau>0]      Wrapgr_Random_update  → ham%Global_move_tau, Wrapgr_PlaceGR
      [N_Global_tau_MALA>0] Wrapgr_Langevin_update → ham%Global_MALA_move_tau, calculate_Force
    IF NTAU1==Stab_nt(NST):  Stabilise_group(group,NST,+1): advance udvr, swap with udvst(NST), Green function; then
                             precision guard and phase
    IF NTAU1∈[LOBS_ST,LOBS_EN]: Measure_slice → slot measure
Sweep_down (qmc_sweep_mod)
  Stab_begin_group(group,-1)
  DO NTAU=Ltrot,1,-1
    Wrap_slice(group,plan,NTAU,-1): [global-τ moves first] → visits in reverse order → Propagate_slice(..,-1)
    IF NTAU1∈[LOBS_ST,LOBS_EN]: Measure_slice          (measurement BEFORE stabilisation on the way down)
    IF Stab_nt(NST)==NTAU1≠0: Stabilise_group(group,NST,-1)
  Stabilisation at slice 0 (NVAR=1); guard
  [Ltau=1] Tau_m_group / Tau_p_group (tau_walk_mod → Tau_run)
```
Invariant between sweeps: G on slice 0, udvst holds LEFT propagations (β→Stab_nt(n)), udvl on slice 0.
After Sweep_up the storage holds RIGHT propagations (0→Stab_nt(n)); Sweep_down swaps back.
Global_Updates, Langevin/HMC/MALA, Exchange_Step all assume and restore the "G on slice 0, storage left" invariant.

---------------------------------------------------------------------------------------------
## 3. Where data lives

| Data | Owner / declaration | Written by | Read by |
|---|---|---|---|
| `GR(Ndim,Ndim,N_FL)` | walker; a plane of `group%ctx%G` | Walker_init_GR, the stabilisation, Update_slice (propagation, local update), Wrapgr_PlaceGR, Global_Updates, Exchange_Step, Langevin_HMC_Forces/Reset_storage/Wrap_Forces, Measure_eq (reconstruction in place without Symm) | Measure_eq, Tau_run (as G00 input), calculate_Force |
| `Test` | walker | stabilisation, Langevin_HMC_Forces | Control_PrecisionG |
| `updates%gr_st` | walker | Wrapgr_MALA_visit and Wrapgr_Langevin_update | rejection restore |
| `Phase`, `Phase_array` | walker (79–80) | Walker_init_GR, the stabilisation, Upgrade2 (Final+accept), MALA paths in Wrapgr, Global_Updates, Langevin_HMC_* | ham%Obser/OBSERT, Upgrade2 weight, Control_PrecisionP |
| `udvl`, `udvr` (N_FL_eff) | walker | Reset_udv, WRAPUL/WRAPUR, sweeps (copy from udvst), Stack_det, Reset_storage | CGR, Tau_p |
| `udvst(NSTM,N_FL_eff)`, `Stab_nt(0:NSTM)`, `NSTM` | walker (84–86) | Walker_layout (Stab_nt), Walker_init_GR, Sweep_up (right props), Sweep_down (left props), Global_Updates (Stack_det), Langevin_HMC_Reset_storage, Exchange_Step | sweeps, Tau_run (left), Tau_p (left), Stack_det |
| `walker%sigma` (Type Fields, passed as `nsigma` or via a field view) | `qmc_walker_t` | Setup_fields (make/in), Upgrade2 on accept, MALA rejection restore in Wrapgr, Wrapgr_Random_update restore, ham%Global_move_tau / Global_MALA_move_tau / Global_move_log_T0 / Global_MALA_move (model code), Global_Updates restore, Langevin/HMC field steps, Exchange_Step (MPI swap); written to disk by `Fields_out` | everything that builds B matrices: WRAPUL/WRAPUR, Op_Wrapup/do callers, PROPR/PROPRM1, Op_phase, ham%S0, Compute_Ratio_Global |
| `Op_V(N_op,N_FL)` (Type Operator: P, O, U, E, E_Exp, g, g_t, alpha, type, N_non_zero, diag) | Hamiltonian_main:206 (protected except under nvfortran, :141–145) | ham%Ham_set (model) | everywhere: Upgrade2, Wrap_slice, wraps, forces, Op_phase |
| `Op_T(N_ops,N_FL)` | Hamiltonian_main:207 | ham%Ham_set | Hop_mod_init (kinetic exponentials); engine only checks g_t size (qmc_setup:127) |
| `WF_L/WF_R(N_FL)` (%P: Ndim×N_part) | Hamiltonian_main:208–209 | ham%Ham_set | Walker_alloc, Reset_udv, Global_mod, Langevin_HMC (projector only) |
| `Ndim, N_FL, N_FL_eff, N_SUN, Ltrot, Thtrot, Projector, Symm, reconstruction_needed, Calc_Fl_map, Group_Comm` | Hamiltonian_main:210–221 (protected) | Ham_set / Setup_flavor_map / Set_Group_Comm | all |
| Runtime parameters | `Module QMC_runtime_var` (QMC_runtime_var_mod.F90:32; private vars, `get_*`/`set_*`; namelists VAR_QMC 80, VAR_TEMP 77, VAR_HAM_NAME 89) | read: `read_and_broadcast_QMC_var_and_ham_name` (917); modified by `apply_CPU_MAX_policy` (322, NBin), `set_default_values_measuring_interval`, `set_default_global_tau_sampling` (353), setters in Setup_update_schemes (213–216), `apply_Langevin_overrides` (333), `check_MALA_variables`; frozen by `lock_QMC_runtime_settings` at end of `check_update_schemes_compatibility` (312); later `set_*` abort via `ensure_settings_unlocked` | main, qmc_sweep_mod (set-up), slice_update_mod (update plan), qmc_driver, qmc_setup, qmc_walker (get_Ltau) |
| Solver and tau scratch | `walker%cgr`, `walker%tau` | CGR, CGRP, TAU_M, Tau_p | current solve or pass |
| Measurement scratch | `walker%measure` | Symm and reconstruction | model call before completion |
| Group G, phases and lane views | `group%ctx` (`group_ctx_t`, built by `Groups_build`) | `Group_begin` / `Group_end` and the slot | the slots |
| Device state of a group | `dev_group_t` (`device/dev_group_mod`) | the device engine | the device engine |
| Acceptance / precision stats | Control module SAVE vars | Control_* | Control_Print |
| Langevin/HMC forces | `walker%Langevin_HMC%Forces/Forces_0`, `Metropolis_Langevin%…` | Wrapgrup_Forces, ham%Ham_Langevin_HMC_S0 | update step, tau_m/tau_p via Wrap_Forces |

Note: the sequential parameters reach the shell through the update plan (`Plan_updates`, slice_update_mod); Wrapgr_mod
itself does not USE QMC_runtime_var.

---------------------------------------------------------------------------------------------
## 4. The local update and its hook points

A new local-update scheme is a variant of the slot local_update (`Libraries/accelerate/slots/slot_local_update_mod.F90`,
acceleration key `Sequential_scheme`); it supplies operations on G, the decision stays in `upgrade_mod`.

`Update_slice` (slice_update_mod) is the one shell of a slice, for every model, move and width:
- dir = +1: `Propagate_slice` takes G to slice ntau+1, then the visits of its vertices (`visit_mod`: order and proposal),
  then the global-tau moves. dir = -1: global-tau moves first, the visits in reverse order, then `Propagate_slice` to
  ntau-1.
- A visit is `Local_wrap`, the proposal (both random numbers per walker from its own stream), `Upgrade2`, `Local_wrap`.
  A variant with a block operation (`Local_block`) takes a whole run of visits in one call (`Commit_slice` books them).
- MALA vertices and global-tau moves take one walker after the other (#521) and need G explicit (`explicit_g`).

### What Upgrade2 does, per call
1. For every run of walkers that made a proposal: `Local_ratio` gives ratio(w) = W(C')/W(C) times the running product.
2. Final decision: weight = S0_ratio·T0_proposal_ratio·|Re(Phase·Ratio)/Re(Phase)| against `rng%uniform()`
   (`Final_decide`, rules of `vertex_rules_mod`). Intermediate (multi-vertex move): always taken, product kept.
3. `Local_accept` updates G and the field of the accepted walkers; then `Control_upgrade` / `_eff`.

### Facts relevant to a variant
- Basis: `Op_Wrapup/Op_Wrapdo` (Operator_mod) with N_type=1 multiply by $e^{\pm g\phi E}$ and $U^{(\dagger)}$ on rows/cols
  `Op%P`; N_type=2 is the bare $U$ rotation and is a NO-OP when `Op%diag`. The ratio reads `GR(P(n),P(m),nf)` in the
  eigenbasis of vertex n. For non-diagonal vertices G must be rotated between vertices (O(Ndim·Op%N) each); for
  `Op%diag` vertices (e.g. Hubbard density coupling) only diagonal rescalings of rows/cols P occur.
- Inner loop range: `Nt_sequential_start..Nt_sequential_end` (default 1..N_op, set by
  `set_default_global_tau_sampling`). Global-τ moves operate on the same G in the same slice and need G "after vertex m"
  (Wrapgr_PlaceGR semantics), so pending updates are flushed before them and before the hopping.
- Sequential MALA (type-3 fields) needs exact G immediately (calculate_force on G) and a full G backup.
- On rejection of a multi-vertex move the caller restores fields before `LOCAL_G_RESTORE`.
- Draw the proposal with `nsigma%flip(n,nt,rng)` or `rng%gaussian()`, then `rng%uniform()` for the
  proposal gate. Only a proposed vertex draws for acceptance. Rejection retains the draw. See §5.
- At the end of a slice G is exact and in the site basis: the stabilisation compares with it and `ham%Obser` reads it.
- Flavours: loops over `nf_eff`; `ham%weight_reconstruction` fills the non-computed flavours of the ratio.

---------
## 5. Several walkers per process (`N_walkers`, CG-ALF T12)

`N_walkers` in `&VAR_QMC` sets the number of independent walkers per process (default 1).
- The logical ID is `r*N_walkers + w - 1` for one-based walker `w` on rank `r` of `Group_Comm`.
  It remains fixed if the walker changes lane in a slot call. The parameter group is a separate namespace
  (`Temp_<g>/` where applicable). `confin_<id>` and `confout_<id>` use the group-local logical ID.
- With several walkers the seed line is `comm_size(Group_Comm)*N_walkers - logical_id`.
  With one walker per process, `Setup_fields` omits both optional seed indices. The legacy distribution
  uses world size and world rank even when the file suffix is group-local. World-wide agreement on a
  fresh start or restart is checked before distribution.
- `Setup_walker_fields` checks the inventory and stages the input for every local walker before
  `Setup_fields` installs anything. Plain files go through `Validate_field_input` and `Stage_field_input`.
  With `confout.manifest`, `QMC_init` calls `Set_preflight` before claiming the directory, probing
  parameter folders or setting up the model. `Set_read_record` then checks the layout and reads fields,
  cache and stream directly from the published generation. For an explicit import, `Stage_field_import`
  takes only fields and `Set_accept` retires the source to `confout.manifest.import` before
  measurements. Plain checkpoints must be absent for this import (ADR 0015).
  At bin end `Fields_out` writes plain checkpoints or `Set_publish_walkers` publishes the complete
  [restart set](../DESIGN.md#version-2-restart-record). Philox runs always write sets.
- For Fortran, `legacy_rng_t` owns the complete intrinsic state. After model initialisation, fresh fields
  use the same seed line again. A fresh zero expands from 8752143. Both legacy readers stage the
  saved vector and install it with `restore` after field validation, even if its first word is zero.
  Installation captures the runtime's own PUT/GET representation without a draw so even an immediate
  export matches legacy GET. Use the same Fortran runtime for continuation. Plain checkpoints
  persist only the state words. On a fresh start or restore from a plain checkpoint, the scalar
  draw position starts at zero. One caller owns a stream at a time. A named
  critical section encloses the intrinsic PUT, draw and GET. Box–Muller draws both uniforms in that section.
- A scalar acceptance consumes one uniform at the decision. Group and vertex-block code can prepare it
  earlier, after the proposal gate. Each `legacy_draw_t` identifies the parameter group, logical ID,
  stream generation, ordinal and scalar position. `prepare` advances the state. `consume` retires the
  record in order, even after rejection or a forced replay decision. Replay may replace the comparison
  value only. A skipped proposal has no acceptance event. Finish every pending decision before export,
  reseeding or leaving the step. The device receives only the comparison values.
- Walker groups (ADR 0005, batching level W1): `walker_group_size` (acceleration file, default: all walkers of the
  process) must divide `N_walkers`. A group of one is made by the same code as a group of N. The walkers of a group
  interleave slice by slice; each step makes one slot call for the group.
  Field, stream and measurement ownership follow the logical ID at every width.
  All field reads and writes refer directly to the walker. The order of raw bin additions follows logical ID even if the
  group order changes. `Upgrade2` decides with the same `Final_decide` at every width. The tests `walker-group-*` and
  `walkers-gate` check per-walker state and final configurations. The trace records vertices in execution order, so
  comparisons across group sizes must align each walker's records.
- `Measure_slice` makes one `Measure_eq` call for the group with the lane views. The host variant pairs each lane with
  its fields and passes the fields and destination arrays explicitly to `Obser` and `ObserT`; measurement does not switch
  streams. The time-displaced step keeps one pass per walker on the host; the device engine takes all lanes at once.
- Each walker owns all mutable field values and its optional restart cache. Read-only vertex types
  and flip protocols come from a single layout set from `Op_V(:,1)`. The scratch contexts above can be
  interleaved at completed boundaries. This does not make the entire algorithm concurrent.
- `walker%updates` travels with the fields in each local slot view. The ratio saves the proposal
  until the decision consumes it, including on rejection. Host delayed columns and submatrix sites
  belong to that walker until capacity, an explicit operation or slice end flushes them.
  `Lowrank_assert_flushed` only checks.
- For a multi-flip move, place G and call `LOCAL_G_SAVE` before the first change. On acceptance
  `LOCAL_G_COMMIT` discards the snapshot. On rejection restore the host
  fields first, then call `LOCAL_G_RESTORE` to restore G. A new
  save cannot overwrite a live snapshot. The caller owns phase restoration and keeps all draws
  consumed. Sequential and global tau MALA use the walker's separate `updates%gr_st`.
  Each walker's `Langevin_HMC` and `Metropolis_Langevin` instances own their force and determinant caches.
  `Control` combines the per-walker counters for reporting on the rank.
- **Model measurements** ([ADR 0012](../../adr/0012-walker-state-ownership.md)). With one walker on a rank,
  measurements go directly to the original model arrays. With several, `Setup_observable_owners` gives
  each `walker%obs` independent enabled scalar, local, equal-time and time-displaced arrays, backgrounds,
  signs and counts. `Observable_destination` looks up the lane's logical ID within the parameter group.
  The directory and targets live from setup through device teardown. Only geometry is borrowed by the
  cloned channels. `Observable_host_bytes` estimates channel storage including the separate output set.
- `Init_obs` resets each owner's set at bin start. At bin end, after the [device sums](accelerate.md#4-device-memory-and-synchronisation) have reached the host,
  `Pool_observables` adds raw weighted contributions, signs and counts in ascending logical ID order.
  This changes the grouping of additions for multiple walkers, even when the group width is one.
  A walker can contribute zero. Before any model output, all ranks in `Group_Comm` check for any enabled
  model channel with a nonpositive local total. Such a bin is refused. A positive count with cancelling
  signs is valid. The existing printers divide once by the local count, apply the lattice background
  factors and average ranks as before. Exchange acceptance is a separate diagnostic (T344-1).
- Refused for N_walkers > 1 (`check_update_schemes_compatibility`): Langevin, HMC, MALA and tempering
  builds. Separate sampler state does not enable these combinations.
- Gate: `testsuite/walkers/walker_gate.py` (N walkers = N separate runs and = N MPI ranks, confout byte-identical; restart;
  groups of 2 and 4 = independent walkers, confout byte-identical, observables within 1e-10);
  unit tests `40-walker` (field, cache and stream isolation) and `85-walker-fields` (reversed measurements).
- `345-walker-work` compares a two-site analytic reference and byte traces under two schedules.
  Its negative controls include overlapping strided groups, live teardown and nonfinite components.
  `345-cgr-workspace` checks independent solves and reuse.
