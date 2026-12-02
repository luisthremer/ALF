# P2.20: vertex-update speed (cards G19, G18)

Branch `cm/dev/p2-20-vertex-speed`, cut from `Code-modularity-GPU` a1f9fd59. Status: **G19 partial 1 (G19a) delivered;
D5 not reached for Spin_Peierls; G19b and G18 not started** (weekly usage limit).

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

**Where the rest goes.** Spin_Peierls now runs the same block path as tV, so its remaining update time has the shape of the
tV profile of P2.13 (flush GEMMs, gather/scatter, kernel latency per block; one walker per launch). The G18 levers (batched
walkers per launch, delayed block flush, device wrap matrices; prototype `rd/tv-max-speed`, 2.7-8.8x on the update) apply to
Spin_Peierls unchanged: G18 is now the path for both cards. Not profiled with `ALF_GPU_UPROF` on Spin_Peierls (not run).

## 2. Open (cards needed, L1)

- **G19b** (kernel limits): rank up to 8, N up to 8, N_FL > 1 in `alf_vxb_body.h` / `k_vertices` (P2.17 G3a/b). No stock model
  that declares `S0_slice_local` needs it today (Hubbard has diagonal vertices: auto picks submatrix). The rank > 2 ratio
  needs the CPU's `Det` (LU) on the device: a decision can differ at rounding level, so byte-identity would need the same LU.
- **G19c** (models with slice-coupled S0: Z2_Matter, LRC): the up-front proposal is invalid; needs S0 on the device or
  per-block host round trips. Not started.
- **G18** (batched walkers, delayed flush with K factors for L >= 32, device wrap matrices, device RNG switch): not started.
  Applies to tV and Spin_Peierls.

## 3. For P2.15 (one low-rank module)

P2.15 must carry: the gate `S0_slice_local` (Hamiltonian_main) in place of model names, and the e2e cases `sp-auto`,
`sp-vxb-m8`, `sp-vxb-nat`, `sp-vxb-omp`, `fault-upd-sp-vxb`. No kernel code changed.

## 4. Runs

SuperMUC `$SCRATCH/P220` (jobs copied from P218 with paths changed; build `build_pp_96b89617`, runs in `runs`, `runs_base`,
`runs_cpu`). Mac e2e in the session scratchpad. Machine log updated.
