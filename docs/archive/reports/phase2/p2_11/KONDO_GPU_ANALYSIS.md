# Why Kondo (Bilayer_square) is slow on the GPU path: code-only analysis

Worktree `kondo-tv-bbf1ef` (base Code-modularity-GPU). Nothing was built or run. Tags: **[R]** = read in code, **[I]** = inferred.
Paths are under `Prog/`. The measured table (README `docs/benchmarks/sng2/README.md`) is used only as a consistency check in section 4.
Assumption: the Kondo benchmark `parameters` file is not in this worktree. Model defaults are assumed: `Ham_Uc=0, Ham_Uf=2, Ham_JK=2, N_SUN=2, N_FL=1`
(`Hamiltonians/Hamiltonian_Kondo_smod.F90:171-173`) [R], Ltrot = beta/dtau = 40.

## 1. Which scheme does Kondo get with `Sequential_scheme = "auto"`?

**STANDARD on the device. The README sentence "runs on the delayed-update path" (sng2/README.md:5, :79) is wrong for the GPU side.** [R]

- `Setup_gpu` re-runs `Lowrank_init(..., on_device=.true.)` when the path is active and the scheme is AUTO (`qmc_setup_mod.F90:350-354`).
- `Lowrank_init` sets `nd_any = .true.` if any eligible vertex has `.not. Op_V(n,nf)%diag` (`lowrank_update_mod.F90:374`). The Kondo J vertex has an
  off-diagonal `Op%O(1,2)` (`Predefined_Int_V_SUN`, `Predefined_Int_mod.F90:200-219`), and `Op_set` then sets `diag=.false.` (`Operator_mod.F90:298,316`).
- With `on_device` and `nd_any`: `lr_dev_auto_std = .true.`, info line `Sequential scheme: AUTO -> STANDARD (GPU rule ...)`, return (`lowrank_update_mod.F90:384-398`).
- `gpu_lr_init`: AUTO plus `Lowrank_device_auto_std()` gives `mode = LR_STD` and returns before any delayed/submatrix allocation (`gpu_lowrank_mod.F90:280-281`).
  `GPU_SCHEME_RULE.md` and `GPU_FEATURES.md:191` say the same, so they are right.
- The CPU side with auto is DELAYED (`lowrank_update_mod.F90:404-406`). So the benchmark compares **GPU standard against CPU delayed**. The "delayed" in the README
  probably describes the CPU runs.
- `gpu_lr_gen_*` (delayed general path) is taken only when `mode == LR_DELAYED` (`gpu_lowrank_mod.F90:381`), i.e. only with an explicit `Sequential_scheme="delayed"`.
  With STANDARD it is never taken: `lrg = .false.` (`gpu_update_mod.F90:531`), `gpu_lr_flush_all` returns at once (`gpu_lowrank_mod.F90:713`).
- The block-mode / fast path of the Hubbard run needs every vertex to be a single-site table operator (`fast_check`, `gpu_lowrank_mod.F90:914-934`). For Kondo
  `fast = .false.` under any scheme, because of the J vertices. Forcing "submatrix" would flush before every J vertex (`site_wrap2`, `gpu_update_mod.F90:428-438`).
- To settle it for the benchmark runs: look for `AUTO -> STANDARD` in the `info` files of `results.csv`'s runs.

## 2. Operators per slice and per sweep

Local-update vertices per sweep = `2 * Ltrot * N_ops` (WRAPGRUP over Ltrot slices, `Wrapgr_mod.F90:129`; WRAPGRDO, `:310`). Each call handles all flavours of a vertex. [R]

| | Kondo (Bilayer_square, N_SUN=2) | Hubbard grant set (Square, N_FL=2, Mz=.F.) |
|---|---|---|
| Ndim | 2 L^2 (Norb=2, `Predefined_Latt_mod.F90:154`) | L^2 |
| N_FL | 1 | 2 (`template_parameters_RUN_L24.txt`, other worktree) |
| N_ops | L^2 [Uc!=0] + L^2 [Uf!=0] + L^2 (J, N_SUN=2) (`Hamiltonian_Kondo_smod.F90:477-486`); default: 2 L^2 | L^2 (`Hamiltonian_Hubbard_smod.F90:519`) |
| vertex kinds | L^2 x U_f: N=1, rank 1, diagonal, type 2. Then L^2 x J: N=2, `N_non_zero`=2, **non-diagonal**, type 2 (order: Uc, Uf, J) | N=1, rank 1, diagonal, both flavours |
| vertices per sweep | `2*40*2L^2 = 160 L^2` | `2*40*L^2 = 80 L^2` |
| L=24 | 92160 (46080 U_f + 46080 J) | 46080 |

Two things follow. (1) At equal L the Kondo matrix is twice as large (Ndim 1152 vs 576). Hubbard at L=34 has the same Ndim and the same N_ops as Kondo L=24. (2) The 4 CPU
timings agree with this: CPU Kondo L=24 (100 s) is about half of Hubbard at Ndim 1152 (L=32: 164 s, L=36: 229 s) [I], because Kondo has N_FL=1.

## 3. Per vertex: launches, transfers, host work (standard path for Kondo; submatrix block mode for Hubbard)

Every `!$omp target` region without `nowait` and every `!$omp target update` is a blocking host round trip [I] (no `nowait`/`depend` anywhere in these routines [R]).
"K" = kernel launch, "T" = host<->device transfer.

**Kondo U_f vertex (rank 1, diagonal)** [R]: `site_wrap` -> `k_site_wrap` (1 K, `gpu_update_mod.F90:456`); `site_update`: flush no-op (`:532`),
`target update from(G_d(p1,p1,nf))` (1 T, `:591`); accept: `k_upd_prep` + `k_upd_geru` (2 K, `:664-665`), `target update to(nsigma_d)` (1 T, `:678`); `site_wrap2` returns at once (`:431`).
Rejected 1K+1T = 2 events. Accepted 3K+2T = 5 events.

**Kondo J vertex (rank 2, non-diagonal)** [R]:
- `site_wrap` -> `gpu_Vop_wrap` -> `nd_wrap` N_Type 1: `k_nd_cols` + `k_nd_rows` (2 K, `gpu_wrap_mod.F90:1096-1115`, called at `gpu_update_mod.F90:459`).
- `rk_block`: `target update to(rk_p)` (1 T), `k_rk_gpp` (1 K), `target update from(rk_g)` (1 T) (`:383-394`, called at `:557`).
- Host: ratio, 2x2 determinant, `rk_xtri` (r=2, a few dozen flops, `:396-424`). Negligible.
- `site_wrap2` -> `nd_wrap` N_Type 2 (2 K, `:437`).
- Accept: `target update to(rk_w, rk_p)` (1-2 T, `:641`), `k_rk_prep` + `k_rk_upd` (2 K, `:647-648`), `nsigma_d` H->D (1 T, `:678`).
Rejected 5K+2T = 7 events. Accepted 7K+5T = 12 events.

**Mean per vertex** with acceptance a: `((2+3a) + (7+5a))/2 = 4.5 + 4a`. At a=0.5: 6.5 events; a=0.3..0.8 gives 5.7..7.7.
**Per sweep at L=24:** `92160 * 6.5 = 5.99e5` events per walker (5.3e5..7.1e5). Acceptance is not given in the table: a is an assumption. [I]
Counters: `upd_cnt` (info file, `gpu_state_mod.F90:1566-1575`) report launches and transfers per run, but not the `rk_p`/`rk_w` H->D copies.

**Hubbard, submatrix, block mode** [R]: accept is host-only ("NO device work at all", `gpu_lowrank_mod.F90:35-50`); a block of up to N_delay=64 vertices works on a host copy of
the principal block; device round trips "~12 per block instead of ~2 per site" (`gpu_lowrank_mod.F90:1459-1460`). Per vertex ~0.19 events.
**Per sweep at L=24:** `46080/64 = 720` blocks x 12 = 8.6e3 events. That is about 70x fewer than Kondo, with half the vertices. On Intel the block path is also asynchronous
(`ALFSH_ASYNCBLK`, `AB_FUSE_DEFAULT=5`, `gpu_lowrank_mod.F90:131-135`). Hubbard host work per vertex is O(k^2), k <= 64 pending: a few microseconds. [I]

**Common to both, per sweep** [R]: hopping wraps: one launch per checkerboard group, `~2 sides x ~4 groups x 2 wraps x 2 directions x 40 slices ~ 640` launches (`hop_left`,
`gpu_wrap_mod.F90:411-444`), each reading and writing the full G (42 MB at Ndim 1152). About 0.1 s per sweep and tile at 4 walkers. Stabilisation: 8 stabilisation points
per sweep (Nwrap=10), `nd_slice` (Kondo) instead of `k_vslice` (Hubbard) in the slice propagation, same CGR. No BLAS/LAPACK call and no small-matrix library call is in the
per-vertex path (r=2 is plain Fortran; `Det` is used only for r>2, `gpu_update_mod.F90:581`). Kondo observables run on the HOST (`gpu_obs_mod.F90:305`, "Hubbard only"): about
576^2 dimer evaluations plus one G D->H (21 MB) per measurement (`Hamiltonian_Kondo_smod.F90:751-771`), the same host work as the CPU run. [R, magnitude I]

## 4. Cost model and consistency with the measured 68.9 s

Per vertex: `t_v = n_ev * t_ev  +  a * B/BW  +  t_rest`, with B = bytes of one accepted dense update, t_rest = stabilisation, hopping, observables per vertex.

- B: `k_rk_upd` reads and writes all of G: `2 * Ndim^2 * 16 B` = 42 MB at L=24 (N=1152), 79 MB at L=28. [R: `gpu_update_mod.F90:327-343`]
- BW: Max 1550 tile, nominal about 1.6 TB/s, say 1.1 TB/s achieved: 39 us per accepted update alone. At a=0.5 and 4 walkers per tile, 4 x 46080 x 39 us = **7 s of device time
  per tile per sweep**, i.e. at most about 7 s of a walker's 69 s. [I]
- O(N^2) compute (flops) is irrelevant: 1.3e6 elements x r=2 complex FMAs per accept is microseconds.

Calibration of `t_ev` from L=12 (N=288, G = 1.3 MB, so the bandwidth term is negligible; stabilisation is below 1 s, bounded by Hubbard L=16: 0.88 s for N_FL=2):
`(7.71 - ~1 s) / (23040 vertices * 6.5)` = **about 45 us per event** under the production layout (4 walkers per tile). [I, depends on a]

Per-vertex time from the README table (GPU in ms, CPU in us) and the constant-event model:

| L | Ndim | vertices/sweep | GPU ms/vertex | CPU us/vertex | GPU minus 0.29 ms (= 6.5 x 45 us) |
|---|---|---|---|---|---|
| 12 | 288 | 23040 | 0.335 | 65 | 0.045 |
| 16 | 512 | 40960 | 0.431 | 233 | 0.14 |
| 20 | 800 | 64000 | 0.498 | 484 | 0.21 |
| 24 | 1152 | 92160 | 0.747 | 1088 | 0.46 |
| 28 | 1568 | 125440 | 0.902 | 1760 | 0.61 |

Reading (all [I]):
- CPU per vertex grows about as N^1.95. GPU per vertex grows only about N^0.6: it is dominated by an N-independent term, about 0.3 ms per vertex. That explains why GPU/CPU rises
  steadily (0.06 to 0.56). Extrapolating the two power laws (not measured) gives a crossover near L = 34.
- **Does event latency alone explain 68.9 s at L=24?** No, only partly. 5.99e5 events x 45 us = 27 s (39%). Non-update work (stabilisation, hopping, host observables): bounded by
  Hubbard at similar Ndim, about 6-8 s. Bandwidth of the accept: up to about 7 s. That leaves about **30 s (about 45%) unexplained**. This residual grows with N (about 1.6e-4 ms per unit N at
  L=12 to 4e-4 at L=24..28), i.e. it is not a launch constant.
- Hypotheses for the residual: (a) queueing of the small kernels and transfers of one walker behind the 40-100 us dense kernels of the other three walkers on the same tile (4 processes
  per tile, `run_layouts.sh` sets `ZEX_NUMBER_OF_CCS = min(W,4)`; the dense kernel grows as N^2, the wait with it); (b) the dense accept kernels are slower than the bandwidth model (complex
  `collapse(2)` offload code from ifx, 16 B loads); (c) per-event cost depends on N in the runtime (unlikely for 16-byte transfers). Cannot be separated without measurement.
- The Hubbard anchor says the update scheme is the cause, not stabilisation: Hubbard at nearly the same Ndim (L=32: N=1024, 9.1 s; L=36: N=1296, 15.4 s per walker, both with N_FL=2 and the
  same stabilisation) is 5-7x faster than Kondo at N=1152 with N_FL=1. [I]

## 5. Other suspects

| Suspect | Verdict | Evidence |
|---|---|---|
| Flush frequency of pending delayed/submatrix updates | Not applicable with STANDARD: nothing is pending. With forced `delayed`: no forced flush for general vertices that fit (`gpu_lr_gen_ok`, `:375-387`), one ZGEMM per N_delay columns, so flushes are cheap. With forced `submatrix`: a flush before every J vertex (K_ND=1). | [R] |
| Wraps through the non-diagonal Op_T | Hopping is checkerboard groups (`k_cb_left_g`), no dense wraps; about 640 launches per sweep, about 0.1 s. Not a suspect. | [R/I] |
| Wraps of the non-diagonal Op_V (2x2 dense, `nd_wrap`) | 4 launches per J vertex, each cheap in work (N threads), but they are 4 of the 7-12 events. `k_nd_rows/cols` recompute `nd_factors` (complex exponentials) in every thread: N x per vertex, microseconds. | [R] `gpu_wrap_mod.F90:1236-1312` |
| Small-matrix BLAS/LAPACK on device | None in the per-vertex path. | [R] |
| Stabilisation | Same CGR as Hubbard; `nd_slice` launches `N x L^2` threads per slice that each recompute `nd_factors`: order 0.3 ms per slice and side, about 1-2 s per sweep. Second order. If STAB3 with host ZGEQP3 is in the build, host QR is shared with Hubbard (bounded by the Hubbard anchor). | [R/I] |
| 8 tiles x 4 walkers contention | Likely contributes to the 45% residual (section 4), see cause 2. | [I] |
| Host work `rk_xtri`, ratio, RNG | Microseconds per vertex, 92160 per sweep: below 0.3 s. Not a suspect. | [R/I] |
| Host observables | One G D->H plus 331k dimer evaluations per measurement: at most 1-2 s, the same on CPU. | [R, magnitude I] |
| Baseline asymmetry | CPU runs DELAYED (O(N k) per accept, no dense update), the GPU runs STANDARD (O(N^2) per accept). The GPU node drives only 32 walkers on 32 x 3 host threads; the 3 threads per rank do nothing on the update path. The CPU node uses all 112 cores. | [R/I] |

## 6. Ranked causes, measurements, fixes

**1. Per-vertex synchronous micro-launches (about 6 events per vertex, 6e5 per sweep, about 70x Hubbard).** Share: about 40% at L=24, about 85% at L=12 [I].
- Confirm: info file counters (`GPU update counts / transfers`) for launches and transfers per vertex; per-call time of one `target update from` and of `k_site_wrap` with the
  L0 tracing tool of the installation (name of the libomptarget profile switch to be checked, not verified here). Test at one walker per tile: if t_ev falls toward 15-20 us, the rest was queueing.
- Fix: a fused "general vertex" step in the style of `gpu_lr_step_up` / `gpu_lr_defer` / `gpu_lr_commit` (they exist for rank-1 diagonal vertices only): in `site_update`
  (JK branch, `:552-650`), `rk_block`, `site_wrap`, `site_wrap2`, `nd_wrap`: (a) one kernel = N_Type 1 wrap of vertex n + gather of G(P,P), P passed by value (no `rk_p` H->D);
  (b) `k_rk_prep`+`k_rk_upd` as one kernel with X, Tri passed by value (8 complex) and `nsigma_d` written on the device (no H->D); (c) the N_Type 2 wrap deferred into the next step kernel.
  Leaves one blocking D->H of 4 elements per vertex.
- Gain: events 6.5 -> about 1.3 blocking plus async launches; latency share 27 s -> about 8 s. Total 69 -> about 45-50 s at L=24, GPU/CPU 0.42 -> **about 0.6-0.7**. Not enough alone for 2.0. Uncertain by about +-30%
  because the residual (cause 2) may shrink too.

**2. Unexplained N-proportional residual, about 30 s (45%) at L=24: contention of 4 walkers per tile and/or slow dense accept kernels.**
- Confirm (no code change): Kondo L=24 on one node with W = 1, 2, 4, 8 walkers per tile (`run_layouts.sh` already has the layouts 1:14 2:7 4:3 8:1 4:1; for Kondo only w4t3 was measured).
  Per-walker s/sweep flat in W means host-latency bound. Per-walker time rising in proportion to W means device or time-slicing bound. Also one kernel's time for `k_rk_upd` at N=1152
  against the 39 us model.
- Fix: layout without code change: w8t1 (64 walkers) or more, up to 112 ranks. If the device is mostly idle (est. busy time per tile 16-24 s of 69 s at w4, [I]), the node throughput can rise up to
  about 2-3x until the device saturates; if time-slicing is the problem it gets worse. If the dense kernel is slow: rewrite `k_rk_upd`/`k_rk_prep` (`gpu_update_mod.F90:296-343`) as one kernel with a
  tiled loop. Gain: unknown, 0.8x to 3x. This is the cheapest test and should be run first.

**3. Standard path applies a dense O(N^2) rank-2 update to G on every accepted vertex (42 MB read+write at L=24), and the GPU scheme rule was derived at L <= 12.**
- Basis of the rule: `GPU_SCHEME_RULE.md` (H100: Kondo L=6/8/12, MI210 L=8 only; delayed slowest there). At L=24 and 4 walkers per tile the bandwidth term is no longer negligible.
- Confirm: Kondo L=24 with explicit `Sequential_scheme="delayed"`, N_delay 16/32/64, against standard (no code change; uses `gpu_lr_gen_*`, rank-2 columns, one ZGEMM per flush).
  Events per vertex stay about the same (gen_block 1K+1T, accept 1K, 2 wraps x 2K), so delayed wins only if bandwidth or queueing matters, which is exactly what this distinguishes.
- Fix (large): block mode for general vertices, the Hubbard design (host principal block, M-form, one gather and flush per block): needs a rank-2 version of `blk_gpp` / `blk_wrap_vertex` /
  `blk_flush` (`gpu_lowrank_mod.F90:2055-2127`) with 2x2 wrap transforms and sites 2b; J-vertices of one slice act on disjoint site pairs, so the end-of-block wrap can use `gpu_nd_wrap_seg`
  (`gpu_wrap_mod.F90:1120-1141`). The U_f vertices before the J vertices are the existing diagonal case.
- Gain, rough [I]: Kondo would approach the Hubbard cost per vertex (about 0.11-0.17 ms per vertex all-in at Ndim 1024-1296 with N_FL=2). That is about 5-10 s per sweep at L=24
  instead of 69 s, GPU/CPU about **2-4**. Hubbard is a lower bound for the cost; the rank-2 pending set is 2b, so host O(k^2) work doubles in size. Honest uncertainty: factor 2.

**4. Baseline asymmetry (not a defect): CPU delayed, GPU standard; 32 of 112 cores busy on the GPU node.** Explains why the ratio is below 1 at all, not why it is 0.06 at L=12.
Fix: none in code; report it. Cause 2's layout test also addresses the core count.

**5. Second order (together below about 10%):** stabilisation `nd_slice` redundancy (`nd_factors` per thread), host observables (Kondo is host-only), `hop` launches, 2x2 wrap kernels recomputing `nd_factors`.
Confirm with one `LOBS` / `Ltau=0` run and the per-phase timers if any; fix only after causes 1-3.

## Not checked

Acceptance rate of the Kondo run, N_delay and the real Kondo parameters of the benchmark; the Intel runtime's per-event latency (the 45 us is calibrated, not measured); STAB variant of the
SNG2 build; whether `ZEX_NUMBER_OF_CCS` was set for the Kondo runs. All timings in section 4 are taken from the README table, nothing was re-measured.
