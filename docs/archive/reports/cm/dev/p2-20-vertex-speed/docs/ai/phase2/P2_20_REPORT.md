> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_20_REPORT.md from tag archive/cm/dev/p2-20-vertex-speed, commit a0297cf3121750d331e50044fec3bc7c07326176, commit date 2026-12-02. Read-only record; the code it describes is not in the tip unless stated.

# P2.20: vertex-update speed (cards G19, G18)

Branch `cm/dev/p2-20-vertex-speed`, cut from `Code-modularity-GPU` a1f9fd59. Status: **G19 partial 1 (G19a) delivered;
D5 not reached for Spin_Peierls (the tau pass is now the main cost, moved to the P2.18 worker); G18: first lever measured, not
faster, reverted; tV Ltau 0 already > 1x a CPU node at L >= 32; the lever for L <= 24 (walker batching) is not started** (weekly usage limit).

## 1. G19a: the vertex blocks for every model that declares it (5454eacc)

**What changed.** The device vertex-block pass (P2.11/P2.13) draws all proposals of a slice before any update of that slice.
That is valid only when `ham%S0(n,nt,.)` and `nsigma%flip(n,nt)` depend on no other field of slice nt. The gate asked for the
model names Kondo and tV. Now the model declares the property:

- `Hamiltonian_main`: public `S0_slice_local`, default `.false.`.
- Set to `.true.` at the end of `Ham_Set` in Kondo, tV (no S0), Spin_Peierls (S0 of a type-4 field couples it to the same
  field on slices nt +- 1 only, which the pass does not change), Hubbard (S0 depends on the field itself).
- Z2_Matter and LRC keep `.false.` (their S0 couples fields of one slice). A user model opts in with one line.
- `gpu_vxblock_mod`: gate `ok .and. S0_slice_local` instead of the model names. The kernel limits are unchanged
  (N_FL = 1, rank <= 2, N <= 4); Spin_Peierls (N_FL 1, type-2 N = 1 and type-4 N = 2 rank 2, N_SUN 2) fits them.

Spin_Peierls with `Sequential_scheme = auto` now runs the vertex blocks (native kernel on the Max 1550) instead of the
per-vertex standard device path.

**Correctness.**
- Mac, GPU=host, `gpu_e2e.py`: new cases `sp-auto`, `sp-vxb-m8`, `sp-vxb-nat` (host reference of the native kernel),
  `sp-vxb-omp` (OpenMP block kernel): confout byte-identical to the CPU path, observables within the tolerance rule
  (max scaled diff 3e-11 .. 9e-11 vs tol 2e-10); `fault-upd-sp-vxb` seen (Pot differs by 12.6). The Kondo/tV vertex-block
  cases (`kondo-auto`, `kondo-vxb-*`, `tV-auto`, `tV-vxb-*`) still pass; the other sp cases pass.
- Max 1550 timing runs: acceptance identical to the last digit between the base and the G19a binary at L = 16 and 32 (same chain).
- CI: `gh workflow run tests.yml --ref cm/dev/p2-20-vertex-speed` dispatched on 5454eacc (run 46940439468).

**Speed** (SuperMUC-NG Phase 2, sng2 harness of P2.13/P2.18: GPU node = 4x Max 1550, w4t3, 32 walkers; beta 4, Dtau 0.1,
Ltau 1, auto; 8 bins at L <= 24, 4 bins at L >= 32, one run each). Base = P2.18 head binary (`build_pp_head`, 7cb70415);
after = build of 96b89617 (= P2.18 head 0b57e266 + 5454eacc, timing only, not on a line). Jobs 570156 (base), 570157/570158 (after).

| L | GPU s/sweep/walker base | after | GPU node sweeps/h base | after | gain | CPU node sweeps/h | GPU/CPU node |
|---|---|---|---|---|---|---|---|
| 16 | 24.63 | 5.57 | 4678 | 20688 | 4.4x | pending (job 570154) | pending |
| 24 | 66.94 (P2.18) | 22.29 | 1721 (P2.18) | 5167 | 3.0x | 11441 (P2.18) | **0.45** |
| 32 | 164.75 | 92.65 | 699 | 1243 | 1.8x | pending (job 570154) | pending |
| 40 | not run | 211.32 | not run | 545 | n/a | pending (job 570155) | pending |

**D5: not met** at L = 24 (0.45x). The CPU node numbers for L = 16, 32, 40 are queued (general partition, P2.18 CPU binary,
112 ranks x 1 thread); they are not extrapolated here. KNOWN_ISSUES G19 stays open with the new numbers.

**Where the rest goes** (job 570166: same binary and layout, `ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1`, 2 sweeps; the timers
synchronise the device, so absolute times are a little above production). Per sweep and process, L = 24:

| phase | Ltau = 1 | Ltau = 0 |
|---|---|---|
| sequential updates (all) | 7.48 s | 7.42 s |
| - vertex-block kernel (847 us per block, 72 blocks per slice) | 4.88 s | 4.87 s |
| - flush GEMMs | 1.61 s | 1.55 s |
| - scatter / gather | 0.63 s | 0.65 s |
| - host proposals, k_wmats, results | 0.36 s | 0.34 s |
| whole sweep (CPU time of the process) | 29.8 s | 12.3 s |
| rest: stabilisation, equal-time observables, (Ltau 1) tau pass | 22.3 s | 4.9 s |

- **The update is now ~25 % of the Ltau = 1 sweep.** The device tau pass with tau observables costs ~17.5 s per sweep
  (Ltau 1 minus Ltau 0), ~59 %. Even a zero-cost update gives at most ~1.3x on the sweep, i.e. ~0.6x a CPU node at L = 24.
- **D5 for Spin_Peierls at Ltau = 1 needs the tau pass faster** (`gpu_tau_mod` / tau observables: the P2.18 worker's files,
  G15-G17, not touched here). Not analysed further here.
- Inside the update the block kernel's per-block latency dominates (65 %), as for tV at L = 24: the G18 lever "several
  walkers per launch" is the one that addresses it; the delayed flush addresses the 21 % GEMM share (more at L >= 32).
- L = 40 profile: in the same job (not read yet).

## 2. Open (cards needed, L1)

- **G19b** (kernel limits): rank up to 8, N up to 8, N_FL > 1 in `alf_vxb_body.h` / `k_vertices` (P2.17 G3a/b). No stock model
  that declares `S0_slice_local` needs it today (Hubbard has diagonal vertices: auto picks submatrix). The rank > 2 ratio
  needs the CPU's `Det` (LU) on the device: a decision can differ at rounding level, so byte-identity would need the same LU.
- **G19c** (models with slice-coupled S0: Z2_Matter, LRC): the up-front proposal is invalid; needs S0 on the device or
  per-block host round trips. Not started.
- **G18**: see section 2a.

## 2a. G18: tV Ltau = 0

**Measured state** (same harness, Ltau 0, jobs 570188 = binary 96b89617, which for tV is the P2.18 head; CPU node values of
`docs/benchmarks/sng2/README.md`):

| L | GPU s/sweep/walker | GPU node sweeps/h | CPU node sweeps/h | GPU/CPU node |
|---|---|---|---|---|
| 16 | 3.01 | 38219 | 126097 | **0.30** |
| 24 | 7.39 | 15592 | 17302 | **0.90** |
| 32 | 16.09 | 7160 | 2575 | **2.78** |
| 40 | 34.05 | 3383 | 926 | **3.65** |

D5 for tV Ltau 0 holds at L = 32 and 40 already (the P2.18 device observables did it; P2.13 had 0.82 / 1.19). It misses at L =
16 and 24 (L = 24 reproduces P2.18's 0.89x).

**Tried, not kept: G18a, `k_scatter` without the per-element search** (rows S written everywhere, the corner (S,S) by a third
m x m kernel; same values, e2e byte-identical on the Mac). Jobs 570187 vs 570188: 36733 / 14953 / 7015 sweeps/h at L = 16 / 24 /
32 against 38219 / 15592 / 7160, i.e. -2 to -4 % (noise level). Stop rule: reverted (7ac55d1f).

**Why the other levers of the prototype do not close L <= 24:**
- *Device wrap matrices* are already in ALF (`k_wmats`, P2.11); the prototype added them to itself, not to ALF.
- *Delayed block flush with K factors* cuts the flush GEMM traffic; the prototype measured it as a loss at L <= 24 (more launches
  than it saves; TV_BATCH_PROTO 7.4) and a gain only at L >= 32, where D5 is already met.
- *Several walkers per launch* is the lever for L <= 24 (prototype 4.6-5.8x on the update at 32 walkers per tile; the block kernel's
  per-block latency is 65 % of the update, section 1). In ALF the walkers of one process run whole sweeps one after another
  (`qmc_walker_mod`: Walker_activate / deactivate per sweep). Batching needs the sweep to step all walkers of a process slice by
  slice with per-walker device G, stacks and fields, and the vertex-block launches to take a walker index. That is a multi-day
  change of `qmc_sweep_mod`, `qmc_walker_mod`, `gpu_state_mod`, `gpu_vxblock_mod` and the native kernel: **not started** (weekly
  usage at 94 %). Proposed card G18b with that scope; random numbers stay host-drawn per walker (owner rule 2 Dec: device RNG
  only where faster, with a CPU-RNG switch for the A/B tests).

## 3. For P2.15 (one low-rank module)

P2.15 must carry: the gate `S0_slice_local` (Hamiltonian_main) in place of model names, and the e2e cases `sp-auto`,
`sp-vxb-m8`, `sp-vxb-nat`, `sp-vxb-omp`, `fault-upd-sp-vxb`. No kernel code changed.

## 4. Runs

SuperMUC `$SCRATCH/P220` (jobs copied from P218 with paths changed; build `build_pp_96b89617`, runs in `runs`, `runs_base`,
`runs_cpu`). Mac e2e in the session scratchpad. Machine log updated.
