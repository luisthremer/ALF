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
`QMC_init`, initial walker set-up (Walker_alloc/init_stack/init_GR), bin/sweep/walker loops with every algorithm
call, `QMC_finalize`. No `#if`: the calls that were guarded go through `qmc_hooks_mod`. Owns `walkers(:)`.
USEs: QMC_runtime_var (getters), Hamiltonian_main (ham, Group_Comm), Fields_mod (Fields_out), Control, Global_mod,
Langevin_HMC_mod, qmc_driver_mod, qmc_sweep_mod, qmc_walker_mod, qmc_init_mod, qmc_hooks_mod.

### init/qmc_init_mod.F90 — start and end of a run (ALF#9)
- `QMC_init(walkers, NBin_eff)` starts MPI, checks the lock and selects the restart input.
  With a published set it defers `Claim_run_directory` and `Tempering_probe` until after
  `Set_up_groups`, parameter and acceleration input, and `Set_preflight`. Plain runs claim the
  folder before group setup. Both paths initialise shared memory before model setup.
  Module state includes `file_info` (protected), `file_git_info`, `chunk_size_gb`, `igroup`.
- `QMC_finalize(walkers, NBin_eff)`: Device_finalize (device_path_mod), Walker_dealloc, Lowrank_finalize, Clear_Ham_state,
  shared memory, Control_Print, Write_info_end, RUNNING removed, MPI_FINALIZE.

### montecarlo/qmc_hooks_mod.F90 — no-op wrappers (ALF#9, temporary)
`Tempering_init_obs/exchange/print` (TEMPERING; exchange and print not with PARALLEL_PARAMS) and `Device_setup/upload/
load/store/host_sweep/obs_flush` (ALF_GPU); empty otherwise. They call `device_path_mod.F90` and the slot `walker_sync`
(ADR 0007; `accelerate.md` §2-3). Temporary: the tempering ones dissolve into `tempering_mod`/`Global_mod`.

### qmc_walker_mod.F90 — walker state
- Each `qmc_walker_t` owns its fields, stream, `GR(Ndim,Ndim,N_FL)`, precision copy `Test(Ndim,Ndim)`,
  `Phase`, `Phase_array(N_FL)`, `udvl(N_FL_eff)`, `udvr(N_FL_eff)`, `NSTM`, `Stab_nt(0:NSTM)` and
  `udvst(NSTM,N_FL_eff)`. The scratch contexts `cgr`, `tau`, `measure`, `batch` and `device` have separate lifetimes.
- `Walker_layout(walker, Ltrot, Nwrap)` (100): NSTM = ceil(Ltrot/Nwrap); Stab_nt(n)=n*Nwrap, Stab_nt(NSTM)=Ltrot.
- `Walker_alloc` prepares `walker%cgr` and `walker%measure`. For `Ltau=1` it prepares `walker%tau` for the
  selected finite-temperature or projector algorithm. It initialises the left and right UDV states and the
  final left storage entry. The sweep prepares the group leader's `batch` before the slice loop.
- Reserve work before the first write, complete it after the last reader, and release it with `Walker_dealloc`.
  Overlapping use, reuse after invalidation and release during a call are errors. Device retirement precedes
  walker teardown. See [the device lifetime](accelerate.md#4-device-memory-and-synchronisation).
- `Walker_init_stack(walker)` (181): left propagation Ltrot→0 via WRAPUL, storing udvst(NST,:) for NST=NSTM-1..1.
- `Walker_init_GR(walker)` (203): CGR (NVAR=1) per flavour + `Op_phase` → Phase_array, Phase = prod^N_SUN.
- `Walker_set_nwrap(walker, Ltrot, Nwrap)` (#24): between sweeps, rebuilds Stab_nt, udvst and the left storage for a
  new Nwrap (nothing if the layout is unchanged); afterwards bit for bit a walker started with that Nwrap.
- The stabilisation point moved to `Stabilise(walker, nst, dir)` of `stabilisation/stabilisation_mod.F90` (#24): slot
  `Stab_step` (householder_qr host variant `Householder_qr_step_host`: wrap, storage swap, Test=GR, CGR, the four
  numbers of `Control_G_deviation`), then `Control_PrecisionG_vals`, Op_phase, `Control_PrecisionP(Z,Phase)`, Phase=Z.
- `Reset_udv(udv(:), side)` (258): reset to identity or trial WF (projector).
- `Walker_view(walker)` binds the fields, generator, report and update work to the parameter group
  and logical ID. Supply a live `TARGET` or pointer. `Walker_assert_ready` checks both owners and refuses
  unfinished draws, proposals, snapshots or low-rank updates. It runs before binding views, between steps
  and before checkpoint output. It does not synchronise device work. See §5.
- `Walker_declare_settings` declares `walker_group_size` (acceleration file, default 1).
  For multiple walkers it also offers the experimental `walker_parallel` switch (off by default).
  `Walker_group_check` requires it to divide `N_walkers`. `Walker_group_count/_first/_last`
  give the number and bounds of the consecutive groups.
- `Walker_gather` reserves **all** members. Only the leader needs the arrays. Keep the enclosing `TARGET`
  alive through `Walker_scatter`, which verifies lane order, nullifies all four pointers per view, copies
  results back and releases the members. Disjoint groups may be gathered together. Sharing a nonleader
  between live groups or deallocating a member while a view is bound is invalid.

### qmc_sweep_mod.F90 — sequential sweeps (32–211)
- `measure_schedule_mod` (same folder): the measurement schedule as data, one entry per walk of a sweep that can measure
  (kind, runs per sweep, slices measured at equal time). `Measure_schedule_build` fills it once per run, called by
  `Sweep_parallel_setup`; `Measure_walk(which)` returns an entry, `Measure_per_sweep` the counts that
  `restart_set_mod` compares with the progress counters. Change the schedule there and in the literals of
  `88-measure-schedule`, and in the places that still decide themselves (listed in the module header): the Langevin
  update (`LANGEVIN_FORCES` is read only by the counter check), the driver's test of `get_sequential()` in the HMC and
  MALA steps, the tau walks' own test of the scheme name, `Restore_continuous_cache`, and the audit of `gpu_execution_mod`.
- `Sweep_up(group)`: τ = 0→Ltrot; see §2. Equal-time measurement on the slices of the entry `LOCAL_UP` (down: `LOCAL_DOWN`).
- `Sweep_down(group)`: τ = Ltrot→1; stabilisation, Tau_p mid-sweep (projector), final G on slice 0,
  Tau_m (finite T, Ltau=1) at the end, Tau_p fallback.
- One slice loop for the whole group; each step of a slice takes the group and holds its walker loop. The steps sit in
  `slice_update_mod` (`Wrap_slice`, WRAPGRUP/WRAPGRDO), `slice_stabilise_mod` (`Stab_begin_group`,
  `Stabilise_group`), `slice_measure_mod` (`Measure_slice`: sync_g + slot measure) and `tau_walk_mod`
  (`Tau_p_group`, `Tau_m_group`).
  W1: the walkers of a group share `Stab_nt` (read from `group(1)`).
- To enable host concurrency (#349), use an OpenMP noMPI host build, set `N_walkers` to a multiple of
  `walker_group_size > 1`, and set both `allow_experimental = .true.` and `walker_parallel = .true.` in
  the acceleration file. `Sweep_parallel_setup` requires the standard grouped host variants, finite
  temperature, sequential updates only, diagonal discrete rank-one operators and a model that declares
  `host_parallel_safe` (currently discrete Hubbard). The model's hooks must use read-only shared state,
  write only to their arguments and avoid random draws, output and collectives.
  The team size is capped by the group width and the OpenMP worker limit. Use a thread-safe BLAS and
  LAPACK with one thread per call to avoid nested teams. The runtime can reduce the actual team size.
  `Stabilise_parallel` runs each owner's `Stab_step` with its fields and scratch. `Stabilise_finish`
  then performs the precision and phase checks serially in sweep order. The equal-time slot gives each
  worker a separate `Symm` matrix and selects each destination by logical ID. Wrap and local updates,
  legacy draws, replay, time-displaced measurements, pooling and output remain serial. The test
  `walkers-overlap` records actual host steps on distinct workers and checks a deliberately serial run.
USEs: slice_update_mod, slice_stabilise_mod, slice_measure_mod, tau_walk_mod, qmc_walker_mod, measure_schedule_mod,
Hamiltonian_main, Wrapgr_mod(Wrapgr_group_supported), accelerate_mod, accel_config_mod, slot_walker_sync_mod,
device_memory_mod, device_path_mod, QMC_runtime_var; `Sweep_parallel_setup` also comm_mod, runtime_error_mod, omp_lib.

### qmc_driver_mod.F90 — tempering, global moves, continuous-field global updates, per walker group
- `Tempering_step(group)`, `Global_step(group)`: per walker `Walker_to_host` → `Tempering_exchange` / `Global_Updates` →
  `Walker_to_device` (slot walker_sync).
- `Langevin_update(group, NSW)`, `HMC_update(group, NSW)`, `MALA_update(group, NSW)`: loop over the group around the
  private one-walker bodies `*_update_walker`:
  - Langevin: `Langevin_HMC%update(...)`, then Tau_p (NST=0) or Tau_m if Ltau=1; bind the forces to the retained field with remember.
  - HMC: N_HMC_sweeps × `Langevin_HMC%update`; between trajectories calc_Forces + `Langevin_HMC_Reset_storage`;
    measurements only if `.not. sequential`.
  - MALA: same with `Metropolis_Langevin` and N_Global_MALA_sweeps; invalidates cached forces if any other update ran.
USEs: Langevin_HMC_mod, Tau_m/Tau_p, QMC_runtime_var, tempering_mod, Global_mod, slot_walker_sync_mod.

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

### Wrapgr_mod.F90 — slice propagation of G + local and global-τ updates (43–909)
The walker allocates `updates%gr_st` on first use for MALA and frees it in `Walker_dealloc`.
Multi-flip moves use the local update slot's save, commit and restore operations (§5).
- `WRAPGRUP(...)` (85): G at slice NTAU (m=0) → NTAU+1, updates fields of slice NTAU+1. See §4.
- `WRAPGRDO(...)` (237): G at slice NTAU (m=N_op), updates fields of NTAU, → NTAU-1. See §4.
- `Wrapgr_PlaceGR(lanes,GR,m,m1,ntau)` (407): moves G inside a slice from "after vertex m" to "after vertex m1"
  (Op_Wrapup N_type 1+2 forward, Op_Wrapdo 2+1 backward).
- `Wrapgr_Random_update(lanes,GR,m,ntau,PHASE,N_Global_tau)` (477): N_Global_tau moves from
  `ham%Global_move_tau(T0_Proposal_ratio,S0_ratio,Flip_list,Flip_length,Flip_value,ntau)`;
  Upgrade2 "Intermediate" for all but last flip, "Final" for last; for Flip_length>1 commit or restore the snapshot after the final decision.
- `Wrapgr_Langevin_update(lanes,GR,m,ntau,PHASE,N_Global_tau_MALA,Delta_t,Max_Force)` (598): MALA on a
  `ham%Global_MALA_move_tau` flip list (type-3 fields only); forces via `calculate_Force`; all flips "Intermediate";
  own Metropolis accept (755), Control_upgrade/_eff.
- `wrapgr_sort` generic (59): `Wrapgr_sort_value` (778), `Wrapgr_sort_langevin` (823, also drops non-type-3).
- `Wrapgr_Test` (874): debug only.
USEs: Hamiltonian_main, Operator_mod(Op_Wrapup/Op_Wrapdo), Control, Random_Wrap, Hop_mod, upgrade_mod(Upgrade2),
Langevin_HMC_mod(Calculate_Force).

### upgrade_mod.F90 — single-vertex Metropolis update (33–307)
- `Upgrade2(lanes,GR,N_op,NT,PHASE,Hs_new,Prev_Ratiotot,S0_ratio,T0_proposal_ratio,toggle,mode,explicit_g)`. See §4.
Each walker reuses its own proposal and work arrays. USEs include
Hamiltonian_main, Random_wrap, Control, Fields_mod, MyMats(Det), linalg_mod.

### lowrank_update_mod.F90 — delayed and submatrix sequential update (added after af22b976)
Selected by `Sequential_scheme` = "standard" (default, nothing allocated) | "delayed" | "submatrix" and
`N_delay` in the acceleration file (`accel_config_mod`, declared by `Lowrank_declare_settings`). Read the module header ("HOW IT WORKS") first.
- Pending form: delayed `G = G0 - X Y^T`; submatrix `G = G0 - G0(:,S) M (E_S^T - G0(S,:))`; flushed by one
  ZGEMM (`Lowrank_flush`) at the pending rank limit, before any non-eligible vertex and at the end of every slice.
- `Lowrank_init(scheme, N_delay, Nt_start, Nt_end, file_info)` from `Setup_update_schemes`;
  `Lowrank_finalize` from `QMC_finalize`.
- Variants delayed, submatrix, auto of the slot local_update (ticket #22; `Lowrank_*_slot`, offered by
  `Lowrank_declare_settings`); WRAPGRUP/WRAPGRDO call the slot, not this module: `Local_wrap` (flush unless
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
run when this phase is required. STAB1/STAB2 keep their own LU. The GPU path uses the acceleration key `cgr_phase` (`gpu_stab_mod`; the environment variable `ALF_GPU_CGR_LU` was removed, ticket #18).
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
CGR2_2 STAB1/2, `Compute_Fermion_Det` (Global_mod:929).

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
The four operations share the supplied `Tau_workspace` and `Device_workspace`. The chosen variant
controls the arrays returned by `Tau_step_begin(work,device,GR,GT0,G0T,G00,GTT)`. The pointers
are valid for this pass only. `Tau_step_slice(work,device,nsigma,nt1,gtt)` advances the matrices.
`Tau_step_stab(work,device,nsigma,GR,udvst,nst,ntst,nt1,chk)` applies WRAPUR and CGR2_2 per
computed flavour and returns the four maximum and mean residuals. `Tau_step_end(work,device)`
completes the final reader and releases the reservation. The host variant is in `tau_m_mod`.
The device variant in `gpu_tau_mod` delegates to it when the device pass is off or this walker
is in a host sweep. Tests without `Setup_accel` call `Tau_m_declare_settings()` and `Tau_step_pick('host')`.

### tau_m_mod.F90 — time-displaced measurements, finite T
The host variant uses `work%GT0`, `work%G0T`, `work%G00`, `work%GTT`, `work%right` and residual scratch.
The device variant uses the single mapped set. `TAU_M` invalidates the symmetrised G00 in the measurement
workspace at begin, at each stabilisation and at end.
- `TAU_M(work,device,measure,lanes,udvst,GR,PHASE,NSTM,NWRAP,STAB_NT,LOBS_ST,LOBS_EN)` needs G on slice 0 and udvst
  full of LEFT propagations. `Tau_step_begin`; per slice `Tau_step_slice` (GT0 PROPR, G0T PROPRM1, GTT both, or
  `Langevin_HMC%Wrap_Forces` for Langevin/HMC), measures through the slot `Measure_tau` (host: Symm, reconstruction,
  `ham%OBSERT(NT,GT0,G0T,G00,GTT,PHASE,Mc_step_weight)`) for NT=0..Ltrot; at Stab_nt `Tau_step_stab` and
  `Control_Precision_tau_vals` for the four pairs; `Tau_step_end`.
  For Langevin/HMC also the equal-time measurement on GTT (`Measure_tau(..., with_eq=.true.)`). Mc_step_weight =
  Delta_t_running for Langevin.
- Host variant `Tau_m_begin_host`, `Tau_m_slice_host`, `Tau_m_stab_host`, `Tau_m_end_host`, offered by `Tau_m_declare_settings`.
- `PROPR(nsigma,AIN,NT)` applies $A\leftarrow B(NT)A$ and `PROPRM1(nsigma,AIN,NT)` applies $A\leftarrow A B^{-1}(NT)$. Public (used by tau_p).

### tau_p_mod.F90 — time-displaced measurements, projector (42–361)
The projector variant uses the four matrices and right propagation of `walker%tau` together with
its `GRUP`, `GRUPB` and `temp` buffers. It passes the walker's separate solver to CGRP.
- `Tau_p(work,solver,measure,lanes,udvl,udvr,udvst,GR,PHASE,NSTM,STAB_NT,NST_IN,LOBS_ST,LOBS_EN)` — input G on Stab_nt(NST_IN) ≤ Thtrot+1,
  storage full of left props for Stab_nt > that. Propagates to Thtrot+1, then measures (`Measure_tau`) for
  τ ∈ [0, Ltrot-2·Thtrot] with CGRP checks at Stab_nt (217–289); NCHECK fallback (300–317); Langevin/HMC tail (319–352).

### Global_mod.F90 — global (space-time) updates, parallel tempering (45–1044; everything public)
State: private `Tempering_acceptance` (Obser_Vec, 62).
- `Global_Updates(solver,nsigma,Phase,GR,udvr,udvl,Stab_nt,udvst,N_Global)` starts and ends with storage full of
  left props, G on slice 0. Old weight via `Compute_Fermion_Det(...,"Full")`; N_Global proposals
  `ham%Global_move_log_T0(nsigma,log_T0,nsigma_old,size_clust)`; new weight `Compute_Fermion_Det(...,"Empty")` (refills udvst);
  `Compute_Ratio_Global`; accept/restore nsigma; at end rebuilds storage if last move rejected (600–621) and recomputes
  G/Phase with CGR (622–633). Counters: `Control_upgrade_Glob`, `Control_PrecisionP_Glob`.
- `Compute_Ratio_Global(...)` (675, function): $T_0\,W(\sigma')/W(\sigma)$ = Ratio(1)·exp(Ratio(2)), incl.
  Gama, $e^{N_{SUN}\, g\,\alpha\,\Delta\phi}$, `ham%Get_Delta_S0_global`.
- `Compute_Fermion_Det(nsigma,Phase_det,Det_Vec,udvl,udvst,Stab_nt,storage)` returns log|det| per flavour as Det_Vec(:,nf_eff)
  (+phase); storage="Empty" recomputes udvl/udvst from scratch via WRAPUL.
- `Exchange_Step(solver,nsigma,Phase,GR,udvr,udvl,Stab_nt,udvst,N_exchange_steps,Tempering_calc_det)`
  swaps fields during tempering. On acceptance it recomputes storage and G or exchanges them via MPI.
- `Global_Tempering_setup` (994), `_init_obs` (1010), `_obser` (1022), `_Pr` (1038); `npbc_tempering` (function ending :984).
USEs: Hamiltonian_main, MyMats(DET_C, DET_C_LU), Operator_mod(Op_phase), Control, Observables, Fields_mod, wrapul, cgr1.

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
  propagates G NT→NT1 like WRAPGRUP without updates and stores forces of slice NT1), `Update`=`Langevin_HMC_update`
  selects the scheme. `calc_Forces` calls `Langevin_HMC_Forces(this,lanes,Phase,GR,solver,device,measure,Test,udvr,udvl,Stab_nt,udvst,
  LOBS_ST,LOBS_EN,Calc_Obser_eq)` (114; full up-sweep computing forces, stabilising, optionally measuring),
  `remember`, `matches`, `invalidate`, `get_Update_scheme`, `get_Delta_t_running` (1001).
- `Langevin_HMC_Reset_storage(solver,device,nsigma,Phase,GR,udvr,udvl,Stab_nt,udvst)` rebuilds left
  propagations and G at slice 0. `calculate_Force` evaluates one type-3 vertex for MALA.
USEs: Hamiltonian_main, UDV_State_mod, Control, Hop_mod, Operator_mod, wrapur/wrapul, cgr1; Global_mod (inside update).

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
- Each walker's local update state counts low-rank proposals, accepts and flushes across slices.
  Device work counts site proposals, changes, low-rank operations, block launches and fused steps
  separately. A device ratio may read one element per computed flavour. The rank pools the counters
  at finalisation. Transfer and launch totals belong to the device queue. Automatic delay tuning
  uses the open timed slice only. Its layout and resize guard still cover the whole rank.
- `Replay_init` reads the run mode once. A decision is identified by parameter group, logical ID,
  event kind, consecutive decision ordinal and strictly increasing scalar draw position. A skipped
  proposal may consume random numbers without producing a decision. A queued acceptance uses its
  ticket's position even if more draws have been prepared. Record the original uniform and natural
  comparison before forcing. A device-only comparison keeps the existing unavailable-value markers.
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
main (main.F90; the set-up lines below up to Write_info_parameters are in QMC_init since ALF#9, line numbers are from before)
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
├─ Walker_alloc → Walker_init_stack (WRAPUL Ltrot→0) → Walker_init_GR (CGR)   main:311–315
├─ Control:control_init (again)                       main:324
└─ DO NBC=1,NBin                                       main:326
   ├─ ham%Init_obs                                    main:332
   ├─ DO NSW=1,NSweep                                 main:337
   │  ├─ [TEMPERING] Global_mod:Exchange_Step          main:342  (every N_Tempering_frequency sweeps)
   │  ├─ [Global_moves] Global_mod:Global_Updates      main:346
   │  ├─ [scheme=LANGEVIN] qmc_driver:Langevin_update  main:350 → Langevin_HMC%update (Langevin_HMC_update case Langevin)
   │  │        → calc_Forces (Langevin_HMC_Forces: Wrap_Forces, WRAPUR, CGR, ham%Obser) → field step → Reset_storage
   │  │        → Tau_m / Tau_p if Ltau=1
   │  ├─ [scheme=HMC]  qmc_driver:HMC_update           main:354 → leapfrog with ham%Apply_B_HMC, Compute_Fermion_Det
   │  ├─ [MALA]        qmc_driver:MALA_update          main:358 → Metropolis_Langevin%update (case MALA, ham%Global_MALA_move)
   │  └─ [sequential]  qmc_sweep:Sweep_up; Sweep_down  main:361–365
   ├─ ham%Pr_obs; [TEMPERING] Global_Tempering_Pr     main:368–371
   ├─ [Set_writes_v2()] Set_publish_walkers(walkers, NBC) or [plain] Fields_out per walker
   └─ make_truncation (CPU_MAX)                        main:378
teardown: Device_retire for additional walkers, Device_finalize for the first, Walker_dealloc, Clear_Ham_state, Control_Print, Write_info_end   main:387–406
```

Sequential sweep detail:
```
Sweep_up (qmc_sweep_mod)
  Stab_begin(walker,+1)  (host variant: Reset_udv(udvr,'r'))
  DO NTAU=0,Ltrot-1
    Walker_sync_g(walker,SYNC_G_WRAP,on_dev)  (GR below is G_d when on_dev)
    WRAPGRUP(lanes,GR,NTAU,PHASE,...)
      Propagate_slice(GR,..,ntau1,+1): slot, host variant Hop_mod_mmthr + Hop_mod_mmthl_m1 (kinetic B_T(ntau1) wrap)
      DO n=Nt_sequential_start..end:  Op_Wrapup(N_type=1) → [MALA prop.] → Upgrade2 → Op_Wrapup(N_type=2) [→ MALA accept]
      [N_Global_tau>0]      Wrapgr_Random_update  → ham%Global_move_tau, Wrapgr_PlaceGR, Upgrade2
      [N_Global_tau_MALA>0] Wrapgr_Langevin_update → ham%Global_MALA_move_tau, calculate_Force, Upgrade2
      Wrapgr_PlaceGR(lanes,GR,m,N_op,ntau1)  (bring G to m=N_op)
    IF NTAU1==Stab_nt(NST):  Stabilise(walker,NST,+1): slot step WRAPUR(Stab_nt(NST-1),NTAU1,udvr); udvl←udvst(NST);
                             udvst(NST)←udvr; CGR (NVAR=2 if NTAU1>Ltrot/2); then Control_PrecisionG_vals/P
    IF NTAU1∈[LOBS_ST,LOBS_EN]: Walker_sync_g(walker,SYNC_G_MEASURE,on_dev) (slot walker_sync; host: on_dev=.false.)
                                 Measure_eq(measure,lanes,GR,..,[PHASE],NTAU1,1.0) (host variant, measure_mod)
                                 on_dev → Measure_eq(measure,lanes,G_d,..) (device variant, gpu_measure_mod)
                                 [Symm: Hop_mod_Symm→work array]; [ham%GR_reconstruction]; ham%Obser
Sweep_down (qmc_sweep_mod)
  Stab_begin(walker,-1)  (host variant: Reset_udv(udvl,'l'))
  DO NTAU=Ltrot,1,-1
    Walker_sync_g(walker,SYNC_G_WRAP,on_dev)
    WRAPGRDO(lanes,GR,NTAU,PHASE,...)
      [global-τ moves first at m=N_op] → Wrapgr_PlaceGR(lanes,GR,N_op,m1)
      DO n=Nt_sequential_end..start,-1: Op_Wrapdo(N_type=2) → Upgrade2 → Op_Wrapdo(N_type=1, new field)
      Propagate_slice(GR,..,ntau,-1): slot, host variant Hop_mod_mmthl + Hop_mod_mmthr_m1
    IF NTAU1∈[LOBS_ST,LOBS_EN]: Measure_eq(...)     (measurement BEFORE stabilisation on the way down)
    IF Stab_nt(NST)==NTAU1≠0: Stabilise(walker,NST,-1): WRAPUL(Stab_nt(NST+1),NTAU1,udvl); udvr←udvst(NST);
                              udvst(NST)←udvl; CGR; guard. [projector, Ltau=1, Stab_nt(NST)≤Thtrot+1<Stab_nt(NST+1)] Tau_p
  Stabilise(walker,0,-1): WRAPUL(Stab_nt(1),0,udvl); Reset_udv(udvr,'r'); Reset_udv(udvst(NSTM,:),'l'); CGR (NVAR=1); guard
  [Ltau=1, finite T] TAU_M(work,device,measure,lanes,udvst,GR,PHASE,NSTM,Nwrap,Stab_nt,LOBS_ST,LOBS_EN) → PROPR/PROPRM1, WRAPUR, CGR2_2, Measure_tau
  [Ltau=1, projector, Stab_nt(1)>Thtrot+1] Tau_p(...,NST_IN=0)
```
Invariant between sweeps: G on slice 0, udvst holds LEFT propagations (β→Stab_nt(n)), udvl on slice 0.
After Sweep_up the storage holds RIGHT propagations (0→Stab_nt(n)); Sweep_down swaps back.
Global_Updates, Langevin/HMC/MALA, Exchange_Step all assume and restore the "G on slice 0, storage left" invariant.

---------------------------------------------------------------------------------------------
## 3. Where data lives

| Data | Owner / declaration | Written by | Read by |
|---|---|---|---|
| `GR(Ndim,Ndim,N_FL)` | walker (qmc_walker:76) | Walker_init_GR, Recompute_GR_phase (CGR), WRAPGRUP/WRAPGRDO (Hop_mod, Op_Wrapup/do, Upgrade2), Wrapgr_PlaceGR, Global_Updates (622–630), Exchange_Step, Langevin_HMC_Forces/Reset_storage/Wrap_Forces, Measure_eq (reconstruction in place without Symm) | Measure_eq (via slice_measure_mod, Langevin_HMC_mod, tau_p_mod), Tau_m/Tau_p (as G00 input), calculate_Force |
| `Test` | walker | Recompute_GR_phase, Langevin_HMC_Forces | Control_PrecisionG |
| `updates%gr_st` | walker | WRAPGRUP/DO MALA and Wrapgr_Langevin_update | rejection restore |
| `Phase`, `Phase_array` | walker (79–80) | Walker_init_GR, Recompute_GR_phase, Upgrade2 (Final+accept, upgrade:227), MALA paths in Wrapgr (188, 339, 720), Global_Updates, Langevin_HMC_* | ham%Obser/OBSERT, Upgrade2 weight, Control_PrecisionP |
| `udvl`, `udvr` (N_FL_eff) | walker (82) | Reset_udv, WRAPUL/WRAPUR, sweeps (copy from udvst), Compute_Fermion_Det, Reset_storage | CGR, Tau_p |
| `udvst(NSTM,N_FL_eff)`, `Stab_nt(0:NSTM)`, `NSTM` | walker (84–86) | Walker_layout (Stab_nt), Walker_init_stack, Sweep_up (right props), Sweep_down (left props), Global_Updates/Compute_Fermion_Det("Empty"), Langevin_HMC_Reset_storage, Exchange_Step | sweeps, TAU_M (left), Tau_p (left), Compute_Fermion_Det("Full") |
| `walker%sigma` (Type Fields, passed as `nsigma` or via a field view) | `qmc_walker_t` | Setup_fields (make/in), Upgrade2 on accept (upgrade:290), MALA rejection restore in Wrapgr (207, 370, 763), Wrapgr_Random_update restore (584), ham%Global_move_tau / Global_MALA_move_tau / Global_move_log_T0 / Global_MALA_move (model code), Global_Updates restore, Langevin/HMC field steps (Langevin_HMC:408), Exchange_Step (MPI swap); written to disk by `Fields_out` | everything that builds B matrices: WRAPUL/WRAPUR, Op_Wrapup/do callers, PROPR/PROPRM1, Op_phase, ham%S0, Compute_Ratio_Global |
| `Op_V(N_op,N_FL)` (Type Operator: P, O, U, E, E_Exp, g, g_t, alpha, type, N_non_zero, diag) | Hamiltonian_main:206 (protected except under nvfortran, :141–145) | ham%Ham_set (model) | everywhere: Upgrade2, WRAPGR*, wraps, forces, Op_phase |
| `Op_T(N_ops,N_FL)` | Hamiltonian_main:207 | ham%Ham_set | Hop_mod_init (kinetic exponentials); engine only checks g_t size (qmc_setup:127) |
| `WF_L/WF_R(N_FL)` (%P: Ndim×N_part) | Hamiltonian_main:208–209 | ham%Ham_set | Walker_alloc, Reset_udv, Global_mod, Langevin_HMC (projector only) |
| `Ndim, N_FL, N_FL_eff, N_SUN, Ltrot, Thtrot, Projector, Symm, reconstruction_needed, Calc_Fl_map, Group_Comm` | Hamiltonian_main:210–221 (protected) | Ham_set / Setup_flavor_map / Set_Group_Comm | all |
| Runtime parameters | `Module QMC_runtime_var` (QMC_runtime_var_mod.F90:32; private vars, `get_*`/`set_*`; namelists VAR_QMC 80, VAR_TEMP 77, VAR_HAM_NAME 89) | read: `read_and_broadcast_QMC_var_and_ham_name` (917); modified by `apply_CPU_MAX_policy` (322, NBin), `set_default_values_measuring_interval`, `set_default_global_tau_sampling` (353), setters in Setup_update_schemes (213–216), `apply_Langevin_overrides` (333), `check_MALA_variables`; frozen by `lock_QMC_runtime_settings` at end of `check_update_schemes_compatibility` (312); later `set_*` abort via `ensure_settings_unlocked` | main, qmc_sweep_mod (group plan, set-up), slice_update_mod (all WRAPGR* args), tau_walk_mod (get_Nwrap), qmc_driver, qmc_setup, qmc_walker (get_Ltau) |
| Solver and tau scratch | `walker%cgr`, `walker%tau` | CGR, CGRP, TAU_M, Tau_p | current solve or pass |
| Measurement scratch | `walker%measure` | Symm and reconstruction | model call before completion |
| Group G, phases and borrowed views | leader's `batch` | Walker_gather and the selected slot | Walker_scatter |
| Device validity and host QR work | `walker%device` | walker_sync, stabilisation and tau operations | owner of the width-one mapping |
| Acceptance / precision stats | Control module SAVE vars | Control_* | Control_Print |
| Langevin/HMC forces | `walker%Langevin_HMC%Forces/Forces_0`, `Metropolis_Langevin%…` | Wrapgrup_Forces, ham%Ham_Langevin_HMC_S0 | update step, tau_m/tau_p via Wrap_Forces |

Note: sequential parameters reach WRAPGRUP/WRAPGRDO only as arguments (`Wrap_slice`, slice_update_mod); Wrapgr_mod
itself does not USE QMC_runtime_var.

---------------------------------------------------------------------------------------------
## 4. Hook points for a new local-update scheme (delayed / submatrix updates)

### Wrap and update arguments
```fortran
! Wrapgr_mod.F90
SUBROUTINE WRAPGRUP(lanes,GR,NTAU,PHASE,Propose_S0,Nt_sequential_start, Nt_sequential_end, N_Global_tau, &
           &        Sequential_MALA, Delta_t_MALA_sequential, Max_Force_MALA_sequential, &
           &        N_Global_tau_MALA, Delta_t_MALA_global_tau, Max_Force_MALA_global_tau)
  Type(field_view_t), intent(in) :: lanes(:)
  COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT), allocatable ::  GR(:,:,:)
  COMPLEX (Kind=Kind(0.d0)), INTENT(INOUT) ::  PHASE
  INTEGER, INTENT(IN) :: NTAU                       ! 0..Ltrot-1; updates slice NTAU1=NTAU+1
  LOGICAL, INTENT(IN) :: Propose_S0, Sequential_MALA
  INTEGER, INTENT(IN) :: Nt_sequential_start, Nt_sequential_end, N_Global_tau, N_Global_tau_MALA
  Real    (kind=Kind(0.d0)), intent(in) :: Delta_t_MALA_sequential, Delta_t_MALA_global_tau
  real    (kind=kind(0.d0)), intent(in) :: Max_Force_MALA_sequential, Max_Force_MALA_global_tau

! Wrapgr_mod.F90, identical arguments, NTAU in Ltrot..1, updates slice NTAU
SUBROUTINE WRAPGRDO(lanes,GR,NTAU,PHASE,Propose_S0,Nt_sequential_start, Nt_sequential_end, N_Global_tau, &
           &        Sequential_MALA, Delta_t_MALA_sequential, Max_Force_MALA_sequential, &
           &        N_Global_tau_MALA, Delta_t_MALA_global_tau, Max_Force_MALA_global_tau)

! upgrade_mod.F90
Subroutine Upgrade2(lanes,GR,N_op,NT,PHASE,Hs_new, Prev_Ratiotot, S0_ratio, T0_proposal_ratio, toggle, mode, explicit_g)
  Type(field_view_t), intent(in) :: lanes(:)
  Logical, optional, intent(in) :: explicit_g
  Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: GR(Ndim,Ndim, N_FL)   ! explicit shape
  Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Prev_Ratiotot
  Integer                  , INTENT(IN)    :: N_op, Nt
  Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
  Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Hs_new
  Real    (Kind=Kind(0.d0)), INTENT(IN)    :: S0_ratio, T0_proposal_ratio
  Character (Len=64)       , INTENT(IN)    :: Mode                   ! "Final" | "Intermediate" (case-insensitive)
  Logical                  , INTENT(INOUT) :: toggle                 ! .true. if accepted
```
`Wrap_slice` in `slice_update_mod` supplies the lane views, the selected G, phase and update parameters.
`Wrapgr_mod` calls `Upgrade2` for single-walker proposals.

### What Upgrade2 does (upgrade:106–305), per call
1. op_dim = max_nf Op_V(N_op,nf)%N_non_zero; allocates Mat(op_dim,op_dim), Delta(op_dim,N_FL_eff), u,v,x_v,y_v,xp_v(Ndim,op_dim).
2. Per flavour: $Z_1 = g(nt)\,[\phi(\sigma')-\phi(\sigma)]$, $\Delta_m = e^{Z_1 E_m}-1$,
   $M_{nm} = \delta_{nm}e^{Z_1E_m} - \Delta_m\, G_{P_n P_m}$ (indices via Op_V%P), ratio = det M (closed forms for dim 1,2) ·
   $e^{Z_1\alpha}$. Ratiotot = $(\prod_{nf} \text{Ratio})^{N_{SUN}}\cdot\gamma(\sigma')/\gamma(\sigma)$.
3. "Final": Ratiotot *= Prev_Ratiotot, Weight = S0_ratio·T0_proposal_ratio·|Re(Phase·Ratiotot)/Re(Phase)|.
   "Intermediate": Prev_Ratiotot *= Ratiotot, Weight = 1.5 (always accepted).
4. If Weight > rng%uniform(): Phase updated (Final only), rank-op_dim Sherman–Morrison/Woodbury update of
   GR(:,:,nf) via la_zgemv/la_zgeru/la_zgemm (230–287), `nsigma%f(N_op,NT) = Hs_new` (290).
5. Final only: Control_upgrade(toggle), Control_upgrade_eff(toggle) (298–301).
Immediate full Ndim×Ndim update per accepted flip ⇒ this is what a delayed/submatrix scheme replaces.

### Structure of the per-slice loop (where a new scheme plugs in)
WRAPGRUP, slice NTAU1 = NTAU+1 (Wrapgr:124–231):
```
GR ← B_T(ntau1) GR B_T(ntau1)^{-1}                     (slot Propagate_slice, dir +1; host: Hop_mod_mmthr, Hop_mod_mmthl_m1)
DO n = Nt_sequential_start, Nt_sequential_end           (130)
   L_MALA = Sequential_MALA .and. Op_V(n,1)%type == 3
   Op_Wrapup(Gr(:,:,nf),Op_V(n,nf),HS_Field,Ndim,1,ntau1)   ! N_type=1: apply vertex n (old field), go to its eigenbasis (136)
   [L_MALA] save nsigma_st,phase_st,Gr_st=Gr; Gr_st rotated back (N_type=2); force_old=calculate_force; Langevin proposal (141–159)
   [else]   Hs_New = nsigma%flip(n,ntau1)                                                         (161)
   S0_ratio = ham%S0(n,ntau1,Hs_New); Propose_S0 (type 1) sets T0_proposal/T0_Proposal_ratio (163–167)
   IF T0_proposal > ranf: Upgrade2(GR,n,ntau1,PHASE,HS_new,Prev_Ratiotot,S0_ratio,T0_Proposal_ratio,Acc,mode)
         mode = "Intermediate" if L_MALA else "Final"                                            (168–176)
   ELSE Control_upgrade_eff(.false.)                                                             (178–179)
   Op_Wrapup(...,N_type=2)                                 ! back to site basis (181–185)
   [L_MALA] phase update, force_new, proposal ratio, own Metropolis; reject ⇒ nsigma,Gr,phase restored (187–215)
ENDDO
m = Nt_sequential_end (or 0)                                (218–222)
[N_Global_tau>0]      Wrapgr_Random_update(lanes,GR,m,ntau1,PHASE,N_Global_tau)                          (223–226)
[N_Global_tau_MALA>0] Wrapgr_Langevin_update(lanes,GR,m,ntau1,PHASE,N_Global_tau_MALA,Delta_t,Max_Force) (227–230)
[either>0]            Wrapgr_PlaceGR(lanes,GR,m,Size(OP_V,1),ntau1)                                      (231)
```
WRAPGRDO, slice NTAU (Wrapgr:277–401): ORDER REVERSED — global-τ moves first:
```
m = Size(OP_V,1)
[N_Global_tau>0] Wrapgr_Random_update(lanes,GR,m,ntau,...); [N_Global_tau_MALA>0] Wrapgr_Langevin_update(lanes,GR,m,ntau,...)  (278–286)
m1 = Nt_sequential_end (or 0); [either>0] Wrapgr_PlaceGR(lanes,GR,m,m1,ntau)                         (289–294)
DO n = Nt_sequential_end, Nt_sequential_start, -1                                               (297)
   [L_MALA] nsigma_st, phase_st, force_old = calculate_force(n,ntau,Gr)  (G here is in site basis, after vertex n)
   Op_Wrapdo(Gr(:,:,nf),Op_V(n,nf),HS_Field,Ndim,2,ntau)    ! N_type=2: to eigenbasis of vertex n (309)
   proposal (MALA 315–325 | flip 327), S0_ratio, Propose_S0
   IF accepted-proposal:
      [L_MALA] Upgrade2(...,"Intermediate") (338); Op_Wrapup N_type=2 to site basis; force_new; MALA Metropolis;
               accept ⇒ Op_Wrapdo N_type=2 again; reject ⇒ restore Gr_st, nsigma, phase (336–376)
      [else]   Upgrade2(...,"Final") (380)
   ELSE Control_upgrade_eff(.false.)
   HS_Field = nsigma%f(n,ntau)  (new field); Op_Wrapdo(...,N_type=1,ntau)   ! remove vertex n (389–395)
ENDDO
GR ← B_T(ntau)^{-1} GR B_T(ntau)                         (slot Propagate_slice, dir -1; host: Hop_mod_mmthl, Hop_mod_mmthr_m1)
```

### Facts relevant to a delayed / submatrix replacement
- Basis: `Op_Wrapup/Op_Wrapdo` (Operator_mod:746/865) with N_type=1 multiply by $e^{\pm g\phi E}$ and $U^{(\dagger)}$ on rows/cols
  `Op%P`; N_type=2 is the bare $U$ rotation and is a NO-OP when `Op%diag` (Operator_mod:808, 833, 924, 949). Upgrade2 reads
  `GR(P(n),P(m),nf)` in the eigenbasis of vertex n. For non-diagonal vertices G must be rotated between vertices
  (O(Ndim·Op%N) each) — a delayed scheme that leaves G stale must account for these rotations; for `Op%diag`
  vertices (e.g. Hubbard density coupling) only diagonal rescalings of rows/cols P occur.
- Inner loop range: `n = Nt_sequential_start..Nt_sequential_end` (default 1..N_op, set by
  `set_default_global_tau_sampling`, QMC_runtime_var:353). Global-τ moves operate on the same G in the same slice
  and need G "after vertex m" (Wrapgr_PlaceGR semantics) ⇒ any pending delayed updates must be flushed before
  Wrapgr_Random_update / Wrapgr_Langevin_update / Wrapgr_PlaceGR and before Hop_mod wraps at slice end.
- Sequential MALA (type-3 fields) needs exact G immediately (calculate_force on GR, 190/348) and a full G backup
  `Gr_st = Gr` (144/316) ⇒ must flush before force evaluation; or restrict the new scheme to `.not. L_MALA` vertices.
- Upgrade2 "Intermediate" mode (multi-vertex moves) updates G and nsigma unconditionally and accumulates
  Prev_Ratiotot. On rejection the caller restores fields before LOCAL_G_RESTORE.
- Phase: updated inside Upgrade2 only for "Final"+accept (upgrade:227): $\text{Phase} \mathrel{*}= R/|R|$.
- Bookkeeping to keep: Control_upgrade + Control_upgrade_eff on every Final decision; Control_upgrade_eff(.false.)
  when proposal is skipped (Wrapgr:178–179, 383–384).
- Draw the proposal with `nsigma%flip(n,nt,rng)` or `rng%gaussian()`, then `rng%uniform()` for the
  proposal gate. Only a proposed vertex draws for acceptance. Rejection retains the draw. See §5.
- G on entry/exit of WRAPGRUP: exact equal-time G at slice NTAU / NTAU1 in site basis; callers immediately use it for
  stabilisation compare (`Recompute_GR_phase` → `Control_PrecisionG`, abort if >10) and `ham%Obser` ⇒ G must be fully
  up to date when WRAPGRUP/WRAPGRDO return.
- Flavours: loops over `nf_eff`; Upgrade2 calls `ham%weight_reconstruction(Ratio)` (upgrade:200) for non-computed flavours.
- Upgrade2 allocates/deallocates 7 small arrays per call (155–158, 256/267 inside loop, 274/280) — not per-run work arrays.
- Natural insertion point: replace the `DO n` loop bodies (Wrapgr:130–216 and 297–396) or the `Call Upgrade2(...)`
  sites at 176 / 380 with a new routine taking `GR, n, ntau, PHASE, HS_new, S0_ratio, T0_Proposal_ratio, Acc`, plus a
  flush call before line 218 (UP) / after 396 (DO) and before global-τ calls; selector would be a new VAR_QMC flag in
  QMC_runtime_var passed through `Wrap_slice` (slice_update_mod) (Wrapgr_mod has no QMC_runtime_var USE).

---------------------------------------------------------------------------------------------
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
- Walker groups (#31, ADR 0005, batching level W1): `walker_group_size` (acceleration file, default 1) must divide
  `N_walkers`. A group of one passes its owner directly. Larger groups interleave the walkers
  slice by slice. Each step takes the group, loops over owners or passes the group to one slot.
  Field, stream and measurement ownership follow the logical ID at every width.
  All field reads and writes refer directly to the walker. Active device groups require the
  [experimental resident schedule](accelerate.md#resident-walker-groups).
- One slot call per group (#327): `Wrap_slice` hands a group of several walkers to the slots `propagate_slice` and
  `local_update` in one call each when `Sweep_group_plan` allows (variants that take a group, `Wrapgr_group_supported`:
  no `Propose_S0`, no MALA, no global tau moves, full sequential range, vertices diagonal with a field of type 1 or 2).
  `Wrap_slice_group` uses the mapped range or gathers host matrices, gathers the phases, forms a call-scoped
  `field_view_t` for each corresponding walker and calls `Wrapgr_group` (hopping, then
  per vertex: `Local_wrap` for the group, the proposal and both random numbers per walker from its own stream,
  `Upgrade_group` = one `Local_ratio`, the decisions of `Upgrade2`, one `Local_accept`). The host variant `standard`
  runs `Std_ratio` / `Std_accept` per walker with each walker's fields and its own Delta. Every other case keeps
  the loop over the walkers (`WRAPGRUP` / `WRAPGRDO` per walker); a group of one always does. The tests `walker-group-*` and
  `walkers-gate` check per-walker state and final configurations. The order of raw bin additions
  follows logical ID even if the group order changes. `Wrapgr_pass` runs the plain vertex loop for both directions and all group sizes.
  `Upgrade2` and `Upgrade_group` call the same `Final_decide` for the weight, replay, decision and phase.
  The trace records vertices in execution order, so comparisons across group sizes must align each walker's records.
- `Measure_slice` gathers G and phases for the host variant of `measure` when `walker_sync` keeps G on the host.
  The variant pairs each lane with its fields. Measurement does not switch streams.
  It passes the fields and destination arrays explicitly to `Obser` and `ObserT`. The sweep copies
  reconstructed flavours back. The host time-displaced step runs per walker. On a resident group, the
  numerical pass and helpers act across the locked lanes and accumulate into separate destinations.
- Each walker owns all mutable field values and its optional restart cache. Read-only vertex types
  and flip protocols come from a single layout set from `Op_V(:,1)`. The scratch contexts above can be
  interleaved at completed boundaries. This does not make the entire algorithm concurrent.
- `walker%updates` travels with the fields in each local slot view. The ratio saves the proposal
  until the decision consumes it, including on rejection. Host delayed columns and submatrix sites
  belong to that walker until capacity, an explicit operation or slice end flushes them.
  The device variants use the exclusive width-one mapping of G. The slot checks its owner and
  revision on every device call. Flush deferred writes and pending corrections at slice end,
  then check before reuse. `Lowrank_assert_flushed` only checks.
- For a multi-flip move, place G and call `LOCAL_G_SAVE` before the first change. On acceptance
  `LOCAL_G_COMMIT` discards the snapshot and device field log. On rejection restore the host
  fields first, then call `LOCAL_G_RESTORE` to restore G and resend changed fields. A new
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
- `Init_obs` resets each owner's set at bin start. After the [device flush](accelerate.md#4-device-memory-and-synchronisation),
  `Pool_observables` adds raw weighted contributions, signs and counts in ascending logical ID order.
  This changes the grouping of additions for multiple walkers, even when the group width is one.
  A walker can contribute zero. Before any model output, all ranks in `Group_Comm` check for any enabled
  model channel with a nonpositive local total. Such a bin is refused. A positive count with cancelling
  signs is valid. The existing printers divide once by the local count, apply the lattice background
  factors and average ranks as before. Exchange acceptance is a separate diagnostic (T344-1).
- Refused for N_walkers > 1 (`check_update_schemes_compatibility`): Langevin, HMC, MALA and tempering
  builds. Separate sampler state does not enable these combinations. Device paths retain their existing restrictions on grouping and supported variants.
- Gate: `testsuite/walkers/walker_gate.py` (N walkers = N separate runs and = N MPI ranks, confout byte-identical; restart;
  groups of 2 and 4 = independent walkers, confout byte-identical, observables within 1e-10);
  unit tests `40-walker` (field, cache and stream isolation) and `85-walker-fields` (reversed measurements).
- `345-walker-work` compares a two-site analytic reference and byte traces under two schedules.
  Its negative controls include overlapping strided groups, live teardown and nonfinite components.
  `345-cgr-workspace` checks independent solves and reuse. For serial text DEBUG builds with
  `GPU=host`, `walkers-mixed-restore` compares four mixed-update checkpoints with four independent
  runs and checks that deliberately skipping the device restore breaks the comparison.
