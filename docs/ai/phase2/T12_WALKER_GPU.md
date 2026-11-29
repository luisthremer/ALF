# T12 — finish the walker: N Markov chains in one process (design note, step 0)

Session t12-walker, 2026-11-27. Read-only so far: nothing was built or run. Code read at
`Code-modularity-GPU` 5c0af0a4 (this worktree). The CPU line has the same engine files except for the
`#ifdef ALF_GPU` blocks (main, qmc_setup, qmc_sweep, control, Hamiltonian_main; `git diff --stat
Code-modularity-CPU Code-modularity-GPU`). Line numbers below are for 5c0af0a4.

## 0. Key idea in three lines

Most per-chain state already sits in `qmc_walker_t` (G, phase, UDV stack). What is left outside and really
moves the Markov chain is small: **the field configuration `nsigma`**, **the random number generator state**,
and (only for Langevin/HMC/MALA) **the cached forces**. Everything else outside the walker is either model/run
data, scratch that is dead between two calls, or statistics that are sums (and can be shared like MPI ranks
share them today). PART A therefore swaps the per-chain state in and out of the module slots at a walker
switch (`Walker_activate` / `Walker_deactivate`, O(1) `move_alloc` plus one RNG get/put). No Hamiltonian, no
kernel and no hot routine changes its interface.

## (a) Inventory: per-chain state outside the walker

Legend for "kind": **CHAIN** = changes how the chain evolves, must be per walker; **SCRATCH** = written and read
inside one call (or one slice) and dead between sweeps, can be shared by walkers that run one after another;
**SUM** = statistics that are summed or maxed, may be shared (as today across MPI ranks); **RUN** = model or
run data, same for all walkers.

### CPU path (Code-modularity-CPU and the GPU=none build of the GPU line)

| Module | Variable | Written by | Kind | PART A |
|---|---|---|---|---|
| `Hamiltonian_main` | `nsigma` (`Type(Fields)`: `f(N_op,Ltrot)`, `t(N_op)`, `flip_protocol`) | `Setup_fields` (`make`, `ham%Hamiltonian_set_nsigma`, `%in`), `Upgrade2` on accept, `Upgrade_lowrank`, MALA/global-tau restores in `Wrapgr_mod`, `Global_Updates`, model `Global_move*`, Langevin/HMC steps, `Exchange_Step` | **CHAIN** | swap in/out per walker (`move_alloc` of `f`, `t`, `flip_protocol`) |
| `Random_Wrap` (intrinsic `random_number`) | compiler RNG state | `Ranset` (Set_random_mod, `Fields_in`, `read_conf`), every `ranf_wrap`/`rang_wrap`/`nranf` | **CHAIN** | swap per walker: `Ranget` into the walker, `Ranset` back (the same pair that confout/confin restart uses) |
| `Langevin_HMC_mod` | `Langevin_HMC`, `Metropolis_Langevin` instances: `L_Forces`, `Forces`, `Forces_0`, `Det_vec_old`, `Phase_Det_old`, `Delta_t_running` | `calc_Forces`, `Wrap_Forces`, update steps, `set_L_Forces`, `set_det_OLD` | **CHAIN** | not moved: N_walkers > 1 refused with Langevin, HMC, global MALA (follow-up A-L) |
| `Global_mod` | `Tempering_acceptance` (Obser_Vec) | `Exchange_Step` | SUM (tempering) | tempering refused for N_walkers > 1 |
| `lowrank_update_mod` | pending `X, Y` / `S, Msub, slot`, `n_cols`, `n_pend`, `prop_*` cache, `blk_nondiag` | `Upgrade_lowrank`, `Lowrank_flush`, hooks | SCRATCH: flushed at the end of every slice (module header, engine.md §1), so empty between sweeps | shared; `Walker_deactivate` asserts nothing is pending (one small public accessor, see (e)) |
| `lowrank_update_mod` | `lr_N_delay`, tuning (`tune_*`, timed `N_delay = -1`), `n_upgrade_lowrank` | `Lowrank_init`, `Lowrank_tune_slice_end`, `Tune_decide` | RUN (timing decides once, not reproducible anyway) / SUM | shared; the gate runs with a fixed `N_delay` |
| `Wrapgr_mod` | `GR_ST(Ndim,Ndim,N_FL)` | MALA / global-tau backup inside `WRAPGRUP/DO` | SCRATCH | shared |
| `cgr1_mod` | `TPUP, RHS, DUP, TAU, IPVT, VISITED`; `ph_ncmp`, `ph_maxdiff` | `CGR` | SCRATCH; SUM | shared (work allocated once, see (e)) |
| `tau_m_mod`, `tau_p_mod` | `GT0, G00, GTT, G0T, HLP*` / `GRUP, G00UP, …` | `TAU_M`, `Tau_p` | SCRATCH (one pass) | shared |
| `upgrade_mod` | none (locals) | — | — | — |
| `control_mod` | `XMEANG, XMAXG, NCG`, tau/phase precision, `NC_up, ACC_up, NC_eff_up, …`, Glob/HMC/Temp/MALA counters, force stats, CPU clock | `Control_*` | SUM (they only feed `Control_Print`, abort checks and `make_truncation`; they never steer the chain) | shared: acceptance etc. become sums over walkers, exactly like the MPI reduction in `Control_Print` |
| `Hamiltonian_main` | `Obs_scal`, `Obs_eq`, `Obs_tau`, `Obs_local` accumulators | `ham%Obser`, `ham%ObserT`, `Init_obs`, `Pr_obs` | SUM | shared: each bin averages over the walkers of the process (see (c)) |
| `Hamiltonian_main` | `Op_V`, `Op_T`, `WF_L/R`, `Ndim`, `N_FL`, `Ltrot`, flavour map, `Group_Comm` | `Ham_set` | RUN | global |
| model submodules | lattices, lookup tables, couplings (checked: Z2_Matter, others by the same pattern) | `Ham_set` | RUN | global; the gate includes models with global moves to catch hidden state |
| `Hop_mod` | `ExpOpT_vec`, `Ncheck` | `Hop_mod_init` | RUN | global |
| `Fields_mod` | `Amplitude`, `Phi_st`, `Gama_st`, `FLIP_st` | `Fields_init` | RUN | global |
| `QMC_runtime_var` | all `&VAR_QMC` | read, then locked | RUN | global (+ new `N_walkers`) |
| `Timers_mod`, `Trace_updates_mod` | timers, trace file | everywhere | SUM / debug | global |
| `entanglement_mod` | replica communicators | `Init_Entanglement_replicas` | RUN | global; replica pairing is rank r walker w with rank r' walker w (same walker order on every rank); in the gate only if a scenario uses it |
| `qmc_walker_t` | `GR`, `GR_Tilde`, `Test`, `Phase`, `Phase_array`, `udvl`, `udvr`, `udvst`, `NSTM`, `Stab_nt` | (already per walker) | CHAIN (`GR_Tilde`, `Test` are scratch but cheap to keep) | per walker, unchanged |

### GPU path (Code-modularity-GPU only; PART B)

| Module | Variable | Kind | PART B |
|---|---|---|---|
| `gpu_state_mod` | `G_d(Ndim,Ndim,N_FL)`, `g_dev_ok`, `g_host_ok` (which copy of G is current) | **CHAIN** | walker dimension |
| `gpu_state_mod` | `udv_U, udv_V, udv_D / udv_L` (the stack, `Ndim² · NSTM · N_FL_eff` complex each), `udw_U, udw_V, udw_D / udw_L` (udvl, udvr) | **CHAIN** (the big one) | walker dimension |
| `gpu_state_mod` | `nsigma_d(N_op,Ltrot)`, `nsigma_t` | **CHAIN** / RUN | walker dimension (`nsigma_t` global) |
| `gpu_state_mod` | `hop_*`, `V_meta`, `V_type`, `V_P`, `V_exp`, `td_*`, `g_*` sizes, env table, `gpu_supported` | RUN | global |
| `gpu_state_mod` | `GT0_d, G0T_d, GTT_d`, `scr_*` | SCRATCH | shared, or ×N_w when batched |
| `gpu_state_mod` | `upd_cnt(10)` | SUM | global |
| `gpu_stab_mod` | `udw_det(2,nfe)`, `udv_det(nstm,nfe)` (tracked det(U), S1), `w_det_ok`, `st_det_ok` | **CHAIN** | walker dimension |
| `gpu_stab_mod` | `sA, sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c, st_r, st_work, st_ipvt, st_perm, st_ipiv, st_rw, st_nrm, st_Lt, st_pw` | SCRATCH | shared, ×N_w when batched |
| `gpu_stab_mod` | `ph_ncmp`, `ph_maxdiff`, `warn_once`, `fault`, `cgr_mode` | SUM / RUN | global |
| `gpu_lowrank_mod` | `X_d, Y_d, jc, S_h, slot_h, slot_d, M_h, M_d, M_pk, gbuf`, deferred step `dfr_*`, `acc_*`, block `blk_*`, `Gb, zab_h, gbd, bidx, …`, proposal cache `W_h, grow_h, prop_p, prop_k` | SCRATCH within a slice (flushed at slice end: `n_flush(2)` "forced … slice end") | shared while walkers run one after another (B1); ×N_w when the walker loop moves inside the slice (B2+) |
| `gpu_lowrank_mod` | `mode, nd, n_flush, n_acc, n_prop, n_fused, n_blocks` | RUN / SUM | global |
| `gpu_obs_mod` | `acc, acc0, acc_loc, tacc, tacc0` (device accumulators) | SUM | shared (sum over walkers, flushed per bin by `gpu_obs_flush`) |
| `gpu_obs_mod` | `Asy, Bsy, Tmp, Gw, Ts`, model tables `o_*`, `hk_*` | SCRATCH / RUN | shared |
| `gpu_tau_mod` | `G00_d, t_H1, t_H2, t_V1i, t_U2h, t_old, t_GR, t_*` | SCRATCH (one tau pass) | shared, ×N_w when batched |
| `gpu_tau_mod` | `n_pass, n_cgr, last_prec, prec_k` | SUM | global |
| `gpu_update_mod` | `nsigma_new` (1×1 proposal buffer) | SCRATCH | shared |
| `gpu_wrap_mod` | no module state (checked) | — | — |

## (b) Target layout

```
Type qmc_walker_t                     ! Prog/qmc_walker_mod.F90
   ! today: GR, GR_Tilde, Test, Phase, Phase_array, udvl, udvr, NSTM, Stab_nt, udvst
   ! PART A adds:
   Integer                             :: chain = 0      ! global chain index c (file names, seed line)
   Logical                             :: active = .false.
   Complex(dp), allocatable            :: f(:,:)         ! nsigma%f while the walker is not active
   Integer,     allocatable            :: t(:), flip_protocol(:)
   Integer,     allocatable            :: rng(:)         ! RNG state (Get_seed_Len), while not active
   ! PART B adds:
   Integer                             :: slot = 1       ! index of the walker in the device arrays
end Type
```

- **Into the walker:** fields (`nsigma` contents), RNG state, chain index; on the GPU (PART B) a slot index into
  device arrays that carry a walker dimension.
- **Stays global:** model data (`Op_V`, `Op_T`, WF, hopping exponentials, lattices), run parameters, all scratch
  (CGR, tau, Wrapgr `GR_ST`, lowrank pending state, GPU work arrays), statistics (`Control`, observables, timers).
- **Why a swap and not a pointer `nsigma => walker%fields`:** `nsigma` is a plain public module variable read by
  every B-matrix routine and written by the Hamiltonians (`Hamiltonian_set_nsigma`, `Global_move*`). Turning it
  into a pointer or an argument changes the Hamiltonian interfaces (code rule 5) and every model. `move_alloc`
  of three components costs nothing and leaves all readers untouched.
- `Walker_activate(w)`: `move_alloc(w%f, nsigma%f)` (same for `t`, `flip_protocol`), `Ranset(w%rng)`.
  `Walker_deactivate(w)`: the reverse with `Ranget`, plus the "no pending low-rank update" assert.
  Both return at once when `N_walkers = 1` (N = 1 runs exactly today's code).
- Not thread-safe by design: walkers run one after another in a process. OpenMP over walkers on the CPU would
  need thread-private scratch and RNG; not in T12.

## (c) How N walkers run in one process

**Parameter.** `N_walkers` in `&VAR_QMC` (default 1; `QMC_runtime_var` + `default_parameters_generic.py`),
checked in `check_update_schemes_compatibility`: N_walkers > 1 refused (clear message) with Langevin, HMC, global
MALA, tempering/PARALLEL_PARAMS, and in GPU builds until PART B. Sequential MALA and global-tau moves have no
cross-sweep state (their backups are scratch) and stay allowed if a gate scenario covers them, else refused too.

**Setup.** `walkers(1:N_w)`; work arrays (`CGR_work_alloc`, `Tau_m/p_work_alloc`) allocated once, not per walker.
For each walker in order: activate, run today's `Setup_fields` body for chain `c` (seed, `Hamiltonian_set_nsigma`,
`Fields_in`), `Walker_alloc`, `Walker_init_stack`, `Walker_init_GR`, deactivate. Per walker this is exactly the
call sequence of a single run, so each chain starts bitwise as a separate run would.

**Loop.**
```
DO NBC = 1, NBin
   ham%Init_obs
   DO NSW = 1, NSweep
      DO iw = 1, N_w
         Walker_activate(walkers(iw))
         [Global_Updates]; [Sweep_up; Sweep_down]          ! unchanged routines
         Walker_deactivate(walkers(iw))
      END DO
   END DO
   ham%Pr_obs                                              ! one bin per process, all walkers summed
   DO iw: activate; nsigma%out(Group_Comm, chain = walkers(iw)%chain); deactivate
   make_truncation
END DO
```
The walker loop inside the sweep loop (not outside the bin) is the order PART B needs (lockstep); for the
chains the order does not matter because each walker's state is complete.

**RNG streams.** Chain index $c = r\,N_w + (w-1)$ with r the rank in `Group_Comm` and $C = N_\text{ranks} N_w$
chains in all. Today rank r takes line $N_\text{ranks} - r$ of `seeds` (rank 0 reads and sends in reverse order).
Chain c takes line $C - c$. So a run with N_w walkers per rank uses exactly the seeds that a run with
$N_\text{ranks} N_w$ MPI ranks and one walker would use. N_w = 1 gives today's mapping.

**Observables.** Shared accumulators: every walker measures into the same `Obs_*` (and on the GPU the same device
accumulators). A bin then holds N_w × NSweep measurements and is the average over the walkers of the process —
the same thing the MPI reduction in `Pr_obs` does across ranks. File format, number of bins and the analysis are
unchanged. (Per-walker bins would multiply the files and change the format; not needed for error bars because
bins of independent walkers are independent.)

**Output and restart.** Per chain: `confin_<c>` / `confout_<c>` (and `.h5`) hold the fields and the RNG state, as
today per rank. With N_w = 1, c = rank, so names and contents are today's. `Fields_in`, `Fields_out`,
`Set_Random_number_Generator` get an optional `chain` / `n_chains` argument; omitted means today's behaviour.
`info` gets one line `N_walkers` (only when N_w > 1, so the N = 1 info file stays byte-identical).

## (d) The gate

1. **N = 1 bitwise identical to today**: the 16 serial scenarios of `testsuite/test_branch_parameters.json`,
   every output file byte-compared against a reference built from `git archive Code-modularity-CPU`
   (`bitwise_vs_ref.py`), plus full ctest in GNU noMPI and MPI (and Tempering, since `main` changes).
2. **N walkers = N separate runs, bitwise per chain**: for at least Hubbard (standard and submatrix, fixed
   `N_delay`), Kondo, tV, Z2_Matter (global moves), LRC; N_w = 4 in one noMPI process vs
   - 4 separate noMPI runs, run k with a one-line `seeds` file holding line $4-k$: `confout_k` of the walker run
     byte-identical to `confout_0` of run k (fields and RNG state), after 2 bins and after a restart (2 + 2 bins
     against 4 bins);
   - one MPI run with 4 ranks, N_w = 1: `confout_c` byte-identical for all c; acceptance lines in `info`
     identical (integer sums); observable bins equal within roundoff (summation order differs; report the largest
     relative difference).
   - MPI 2 ranks × N_w = 2 against MPI 4 ranks × N_w = 1: same confouts.
3. **Negative control**: swap off (a debug env switch that skips the RNG swap) must make test 2 fail, so the test
   really sees the state.
4. Script: `testsuite/walkers/walker_gate.sh` (new), run on melmac `-j16`; CI runs the unit test (swap round trip)
   and one small gate case as a ctest.

## (e) Commit split

### PART A — CPU path, state into the walker (feature `t12-walker`, from `Code-modularity-CPU`)

| # | Commit | Files |
|---|---|---|
| A1 | `walker: N_walkers run parameter (default 1)` — namelist, get/set, check against Langevin/HMC/MALA/tempering | `QMC_runtime_var_mod.F90`, `default_parameters_generic.py`, `Documentation/` (parameter table) |
| A2 | `walker: fields and RNG state per walker` — new components, `Walker_activate/deactivate`, `Lowrank_pending()` accessor for the assert; unit test: draw k numbers, swap out/in around another stream, continue = same as without swap; fields round trip | `qmc_walker_mod.F90`, `lowrank_update_mod.F90` (accessor only, 5 lines), `testsuite/Prog.tests/NN-walker-swap.F90`, `testsuite/CMakeLists.txt` |
| A3 | `fields: seed line and confin/confout index per chain` — optional `chain`, `n_chains` | `Set_random_mod.F90`, `Fields_mod.F90` |
| A4 | `main: loop over N walkers per sweep` — `walkers(:)`, per-walker setup, work arrays allocated once | `main.F90`, `qmc_setup_mod.F90` (`Setup_fields` per chain), `qmc_walker_mod.F90` (work alloc guard) |
| A5 | `walker: gate script and docs` | `testsuite/walkers/walker_gate.sh`, `docs/ai/codemap/engine.md` (§1, §3 "where data lives"), `AGENTS.md` table row |

After the merge into CPU, the CPU → GPU merge needs `Setup_gpu(walkers(1), …)` / `Setup_gpu_stack(walkers(1))`
and the refusal `N_walkers > 1` under `ALF_GPU` (3 lines in `main.F90`/`qmc_setup_mod.F90`). I deliver that as a
tiny GPU-line canvas `cm/feat/t12-walker-gpu-guard` if the manager prefers that to resolving it in the merge.

Follow-ups (not in A): A-L Langevin/HMC/MALA state per walker (swap the private components through a new
`Langevin_HMC_mod` method); A-T tempering with walkers.

### PART B — GPU (later feature, GPU line, after p26-models is merged)

| # | Commit | What | Gate |
|---|---|---|---|
| B0 | (measurement, rd/) | H100: is cuBLAS `ZgemmBatched`/`ZgemmStridedBatched` bitwise equal to N single `Zgemm`s at N = 576/1024 (and grouped batched for flushes)? cost of the RNG swap per walker; MPS baseline on the current GPU line (8 processes, L = 24) | numbers in this note |
| B1 | `gpu: device state per walker` | walker dimension on `G_d`, `udv_*`, `udw_*`, `nsigma_d`, `udv_det`, `udw_det`, det flags, `g_dev_ok/g_host_ok`; activate selects the slot; walkers still run one after another | bitwise per chain vs separate GPU runs (same kernels) |
| B2 | `gpu: one stream per walker, walker loop inside the slice` | walker loop moves from `main` into `Sweep_up/Sweep_down` per slice, then per vertex in `gpu_wrapgrup/do`: each walker's kernels on its own stream, one host sync per vertex for all walkers instead of one per walker; lowrank pending state ×N_w | bitwise per chain (same kernels, other streams) |
| B3 | `gpu: batched wraps and B products over walkers` | hopping and vertex wraps, stack propagation (WRAPUR/WRAPUL) as batched GEMM | bitwise if B0 says batched = single, else measured agreement (Precision Green, observables within roundoff) |
| B4 | `gpu: batched stabilisation` | QR / CGR over walkers (batched geqrf where the library has it at this size, else streams) | as B3 |
| B5 | `gpu: batched flushes and observables` | rank-k flush as grouped batched GEMM over the walkers that need one; equal-time observables batched | as B3 |

Note: CG_ALF_PLAN I1 says "bitwise per chain (same operations)". That holds for B1–B2. For B3–B5 a batched
library kernel may tile and split k differently from the single call, so bitwise is not guaranteed; B0 checks it
before we promise it.

## (f) Files touched and conflict risks

| File | PART | Who else touches it now | Risk |
|---|---|---|---|
| `Prog/qmc_walker_mod.F90` | A | nobody (p26 note: "not touched") | none |
| `Prog/main.F90` | A | nobody on CPU; GPU line has ALF_GPU blocks around `walker` | CPU→GPU merge: 3 lines (see (e)) |
| `Prog/qmc_setup_mod.F90` | A | GPU line has `Setup_gpu*` (69 lines); p26 not | small at CPU→GPU merge |
| `Prog/Fields_mod.F90`, `Prog/Set_random_mod.F90` | A | nobody | none |
| `Prog/QMC_runtime_var_mod.F90`, `default_parameters_generic.py` | A | cpu-queue items touched it earlier (merged); none running now as far as the linked list shows | low; rebase if needed |
| `Prog/lowrank_update_mod.F90` | A (accessor) | nobody (p26 changes `gpu_lowrank_mod`, not this) | none |
| `testsuite/CMakeLists.txt` | A | p26-models (GPU tests), cpu-line-qr-prepivot (new qdrp test) | one-line add conflicts, trivial |
| `Prog/cgr1_mod.F90`, `cgr2_2_mod.F90`, `udv_state_mod.F90`, `QDRP_decompose_mod.F90` | not touched (work alloc guard goes in `qmc_walker_mod`) | cpu-line-qr-prepivot-var | avoided |
| `Prog/gpu_lowrank_mod.F90`, `gpu_state_mod.F90` (`gpu_supported`), `gpu_update_mod.F90`, `gpu_wrap_mod.F90`, `gpu_tau_mod.F90`, `gpu_obs_mod.F90` | **B only** | **p26-models (now)** | PART B waits until p26 is merged |
| `Prog/gpu_stab_mod.F90` | B | gpu-intel / gpu-amd speed work may touch it | coordinate at B start |
| `Prog/qmc_sweep_mod.F90` | B2 | GPU hooks of several sessions | coordinate at B start |

So PART A touches no GPU file and no file p26-models or the QR_PREPIVOT session changes, apart from one line in
`testsuite/CMakeLists.txt`. It can start now.

## (g) Throughput estimate for PART B

Facts: H100, L = 24 (N = 576): 8 MPS processes give 1.18 sweeps/s per GPU, i.e. 0.85 s of GPU time per chain
sweep, and under MPS a kernel runs 99.97 % of the time (CG_ALF_PLAN §0) — the GPU is already full, so gains can
only come from **more efficient kernels**, not from filling gaps. Kernel-time shares (E2, one chain): QR /
stabilisation 39 %, GEMM 26 %, LU + phase 17 %, update kernels 7 %, wraps 5 %, rest 6 %. Ideal: 0.09 s per sweep
(5.5 TFLOP at 61 TFLOP/s).

| Kernel class | share | batched factor (assumed) | why |
|---|---|---|---|
| GEMM (B products, flushes) | 26 % | 0.5–0.77 | E1: N = 576 single 44.5 → batched 58 TFLOP/s (0.77); flush k = 32 runs at 10 TFLOP/s single, batching small-k GEMMs gains more |
| QR / stabilisation | 39 % | 0.8–1.0 | no batched pivoted QR at N = 576 in cuSOLVER; streams overlap like MPS does; real gain needs QR_PREPIVOT / CholeskyQR2 (separate work) |
| LU + phase | 17 % | 0.8–1.0 | S1 already removed the phase LU; getrf not batched at this size |
| update + wraps | 12 % | 0.2–0.5 | O(N) per-vertex kernels, latency-bound; one launch for all walkers |
| rest | 6 % | 1 | |

Sum: 0.66–0.88 of today's per-chain GPU time ⇒ **about 1.1–1.5× the MPS layout at L = 24, i.e. 1.35–1.8 sweeps/s
per H100** (against 1.18). Larger at L = 16 (N = 256: single ZGEMM 20.8 TFLOP/s, far below the batched ceiling;
guess 1.5–2.5×), small at L = 32 (N = 1024: single 57 vs batched 62 TFLOP/s; ~1.05–1.2×). B1 alone gives
nothing (one walker at a time on one stream: slower than MPS); B2 should reach the MPS layout without MPS
(one CUDA context, less memory, fewer host syncs); B3–B5 give the gain above. Memory: about 0.55 GB per walker at
L = 24 (stack 24 × 2 × 2 × 5.3 MB) and 2.1 GB at L = 32, so 30–100+ walkers fit on an 80 GB H100.
These are estimates from the shares, not measurements; B0 and each B step measure sweeps/s on Helma.

PART A gives no speed by itself (same work per chain); it is the base for B and lets one process hold several
chains with one copy of the model data.

## Open questions for the manager

1. PART A from `Code-modularity-CPU` as planned (no GPU file touched); the GPU guard as merge resolution or as
   `cm/feat/t12-walker-gpu-guard`?
2. Observables shared over walkers (one bin per process, format unchanged) — OK, or does the owner want
   per-walker bins?
3. Langevin/HMC/MALA and tempering refused for N_walkers > 1 in PART A (follow-ups A-L, A-T) — OK?

## PART A — result (2026-11-27)

Canvas `cm/feat/t12-walker` f04f901f (6 commits on Code-modularity-CPU 4853a472), dev `cm/dev/t12-walker` d19ea7c0
(same tree). CI Tests run 45970996433: success, 26/26 jobs. (Run 45969282741 on 1195ded8 found a leak in Valgrind:
`walkers(:)` not deallocated in main; fixed by commit 6.)

Changes against this note:
- Only `nsigma%f` is swapped: `nsigma%t` and `%flip_protocol` come from `Op_V`, are the same for every chain and
  are read outside the walker loop (`Write_info_parameters`).
- `Lowrank_assert_flushed` already existed: no change to `lowrank_update_mod`.
- `Chain_seed` lives in `Fields_mod` (the operator tests link `Fields_mod.o` without `Set_random_mod.o`).
- The swap test extends `40-walker` (no new ctest, no CMakeLists change). The negative control is the wrong
  pairing (W chain 1 must differ from separate run 0), not an env switch.
- Acceptance W vs MPI: equal within 1e-15 relative, not bitwise: `Control_Print` averages the per-rank ratios, the
  walkers form one ratio of sums.

Checks (melmac, GNU, -j16): every commit builds (noMPI); 16/16 scenarios byte-identical to Code-modularity-CPU;
ctest 93/93 noMPI and MPI, 75/75 Tempering; gate `testsuite/walkers/walker_gate.py` 9/9 scenarios (Hubbard ladder, PAM projector, Kondo,
LRC global-tau, tV, Z2_Matter, Spin_Peierls, Hubbard global moves, Hubbard bilayer submatrix N_delay 3): 4 walkers in
one process = 4 separate runs = 4 MPI ranks = 2 ranks x 2 walkers (confout byte-identical), restart too; observables
W vs M max rel 2.2e-16.

## GPU-line integration (2026-11-27)

`cm/feat/t12-walker-gpu` f790d597 = Code-modularity-GPU ad11a3b4 + merge of Code-modularity-CPU 9e66c269 (walkers, QR_PREPIVOT 2/3;
conflicts cgr1/cgr2_2 -> CPU side with QDRP_prepivot, unused prepivot_qdrp removed; qmc_setup public union; main: Setup_gpu /
Setup_gpu_stack per walker inside the setup loop, Finalize_gpu before dealloc) + guard (N_walkers > 1 refused in ALF_GPU builds,
ctest case walkers_gpu). Checks melmac: GPU=none 16/16 byte-identical vs the GPU tip, ctest 94/94; GPU=host 16/16 identical, ctest
146/146; -DQR_PREPIVOT (v1) 16/16 identical vs the tip (helper = old inline v1); GPU=host N_walkers = 2 stops with the message.
CI Tests run 45978553186.

## PART B, steps B0-B2 (2026-11-29)

Base Code-modularity-GPU cc38c804. Delivered: B0 (measurement) and B1 (device state per walker). B2 is not done (see below).

### B0: batched against single ZGEMM on the H100 (Helma job 1487900, nvhpc 25.7 nvcc, cuBLAS, driver 620.70)

`cublasZgemmStridedBatched` against nb single `cublasZgemm` calls on the same operands, every output element compared
bit for bit (scratch program `b0_batched.cu`; random operands, 3 timed repetitions after one warm-up):

| n | k | nb | single ms (TF/s) | batched ms (TF/s) | bitwise |
|---|---|---|---|---|---|
| 576 | 576 | 4 | 0.152 (40.2) | 0.128 (47.7) | yes, 0 of 1.3 M differ |
| 576 | 576 | 8 | 0.296 (41.3) | 0.254 (48.2) | yes |
| 576 | 32 | 8 | 0.076 (8.9) | 0.049 (13.8) | yes |
| 576 | 64 | 8 | 0.090 (15.2) | 0.058 (23.6) | yes |
| 1024 | 1024 | 4 | 0.650 (52.8) | 0.684 (50.2) | yes |
| 1024 | 1024 | 8 | 1.299 (52.9) | 1.353 (50.8) | yes |
| 1024 | 32 | 8 | 0.149 (14.5) | 0.127 (16.9) | yes |
| 1024 | 64 | 8 | 0.182 (23.5) | 0.149 (28.9) | yes |

So for B3 (batched B products and wraps) and B5 (rank-k flushes, k = N_delay) the batched GEMM keeps the per-chain
bitwise gate at these sizes. Gain: 1.17x at N = 576, 1.5x for the k = 32/64 flush shapes, none at N = 1024 (batched
is 5 % slower there). B4 (batched QR / CGR) was not measured: cuSOLVER has no batched pivoted QR at this size.

### B1: device state per walker

`gpu_walker_store(iw, nw)` / `gpu_walker_load(iw, nw)` (gpu_stab_mod) save and restore the device chain state at the
walker switch in `main`: G_d with `g_dev_ok/g_host_ok`, `udv_*`, `udw_*` with the tracked `udv_det/udw_det` and their
flags, `nsigma_d` (device and, after the load, its host copy: the low-rank fast path reads the host copy). Device to
device copies into `wk_c(:, nw)`, `wk_r(:, nw)` instead of a walker dimension on every kernel array: the kernels and
the cached device pointers (`devz(G_d)` etc.) stay untouched, and a `move_alloc` swap would leave the mapped
descriptors pointing at the old device data. Cost: one copy of the stack per walker switch (about 1 ms at L = 24),
not measurable in the sweep time below. Memory: twice the chain state per walker (stash + active). Scratch and the
low-rank state are shared (empty at a sweep boundary; the store asserts it). `Setup_gpu` runs once (walker 1),
`Setup_gpu_stack` per walker (also uploads that walker's fields). Guard: N_walkers > 1 is refused only in
GPU=amd/intel builds.

Gate (bitwise per chain, `walker_gate.py`: 4 walkers in one process = 4 separate runs, confout byte-identical, also
after a restart):
- GPU=host, melmac: 9/9 scenarios (device path active in 120 run directories); ctest `-R
  "gpu|lowrank|rank-r|42-QMC|fuzz|walker"` 83/83 (new ctest `walkers-gate`, 2 scenarios); GPU=none and GPU=host 16/16
  byte-identical to cc38c804.
- H100 (job 1487950): Hubbard_N_Leg_Ladder, Hubbard_Bilayer (submatrix, N_delay 3), Hubbard_PAM_1 on the device path,
  Hubbard_Global_moves (host path): 4/4 OK. The first H100 run (1487900) failed on the submatrix case: the stale host
  copy of `nsigma_d` (GPU=host shares host and device memory, so only an offload device sees it); fixed by the D->H
  of `nsigma_d` in the load.
- Negative control `ALF_GPU_FAULT=walker` (skip the load): the 4-walker run stops with "Unstable matrix".

### Throughput, H100, L = 24 (Hubbard defect input of `~/gpuspeed`, submatrix N_delay 32, NSweep 1; job 1487950)

| layout | sweeps/s per GPU |
|---|---|
| 1 process, 1 walker | 0.352 |
| 1 process, N_w = 4 (B1) | 0.354 |
| 1 process, N_w = 8 (B1) | 0.357 |
| 8 MPI processes under MPS (25 % each), 1 walker each (this tip) | 1.66 |

B1 runs the walkers one after another on one stream, so it is exactly as fast as one chain per process, 4.7x below
MPS. The MPS number of this tip (1.66) is above the old 1.18 (CG_ALF_PLAN, older tip and other N_delay).

### B2: not done

B2 needs every device kernel and library call of the sweep to address the walker's own G, stacks, fields and low-rank
state (walker dimension on ~300 references in 8 gpu_* files plus the pending state of gpu_lowrank_mod x N_w), one
CUDA stream and cuBLAS handle per walker in linalg_mod, and the walker loop moved from `main` into the slice/vertex
loop of Sweep_up/Sweep_down with the host-side walker swap (fields, RNG) per vertex. That is not a reasonable-effort
step on top of B1 and was not started. With B0 showing batched GEMM bitwise, a direct B3-style path (walker
dimension + batched calls, no per-walker streams) may be the better next step than B2's streams.
