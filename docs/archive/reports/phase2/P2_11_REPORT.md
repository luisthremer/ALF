# P2.11 report: Kondo on the GPU node (device vertex blocks, delayed rank-k update, device observables)

Branch `cm/feat/kondo-speedup` (from `cm/dev/kondo-speedup` ff2b455c). Handoff: `P2_11_HANDOFF.md`. Status, measurements and open points below; numbers are measured unless marked otherwise.

## 1. What was built

### 1.1 Device vertex blocks (`Prog/gpu_vxblock_mod.F90`, new)
With `Sequential_scheme = "auto"` on the device and non-diagonal vertices (Kondo, tV), the sequential pass of a time slice
(`gpu_wrapgrup` / `gpu_wrapgrdo`) no longer runs vertex by vertex with host round trips. Instead:

- **Host, once per pass**: proposals and random numbers in exactly ALF's order (per vertex `nsigma%flip`, `ham%S0`, the T0 draw,
  the acceptance draw), the field-dependent scalars of the ratio (exp(Z1 E_m), exp(Z1 alpha), Gama new/old) and the partition
  into blocks (<= `MB` sites, default 64, and <= MB pending update columns). Valid because a vertex's proposal depends only on its
  own field, which no other vertex of the pass changes, and `ham%S0 = 1` for the admitted models (Kondo, tV; gate in `gpu_vxb_on`).
  One upload per pass, one download (accept flags, phase) at its end.
- **Device, one launch per pass**: the wrap matrices E (rows P) and F (columns P) of every vertex for the wrap before the update and
  the two possible wraps after it (old/new field) (`k_wmats`, same WORK elements as `k_nd_rows` / `k_nd_cols` / `k_site_wrap`).
- **Device, per block** (site set S, m = |S|; R = the other sites): **the whole vertex update runs on the device** in one kernel
  (`k_vertices`, one team): wrap, Gs(P,P), ratio (Upgrade2's formulas, the 2x2 determinant branch), Metropolis decision with the
  host-drawn number, phase update, Upgrade2's X and Tri (`rk_xtri`), and the **delayed rank-k update** of the block state:

  $$G_{SS} = G^0_{SS} - XY^T,\quad A = A_w - A_P Y^T,\quad B = B_w + X B_P^T,\quad K = A_P B_P^T,$$
  $$G_{RS} = G_{RS}(0)\,A,\quad G_{SR} = B\,G_{SR}(0),\quad G_{RR} = G_{RR}(0) + G_{RS}(0)\,K\,G_{SR}(0).$$

  An accepted rank-r vertex appends r columns to X, Y, A_P, B_P (O(m k) work); a wrap E/F touches rows/columns P only.
  `k_blkend` forms G_SS, A, B, K; the flush is one gather, three ZGEMMs (`TC = C [K | A]`, `G += (C K) Rr`, `BR = B Rr`) and two
  scatter kernels. Derivation and the numerical check against the full inverse: `p2_11/block_oracle.py` (handoff).
- Env (debug runs only, allow-list in `gpu_state_mod`): `ALF_GPU_VXB=0` (old standard device path), `ALF_GPU_VXB_M` (sites per
  block), `ALF_GPU_VXB_NT` (threads of the block kernel), `ALF_GPU_VXB_DBG` (timing experiments, results wrong).
  `ALF_GPU_FAULT=upd` perturbs X (negative control).

### 1.2 Kondo device observables (`Prog/gpu_obs_mod.F90`, `Hamiltonian_Kondo_smod.F90`)
Kondo measured every slice on the host after a D->H copy of G (handoff: "no device observables"). Now: Kondo scalars (Kin, Pot =
Uc Hubc + J, Part, Ener, Constraint) and the dimer correlation (N_FL = 1, N_SUN = 2: the formula of `Predefined_Obs_dimer_eq`)
on the device; Green, SpinZ (SpinSUN) and Den reuse the existing kernels. Other N_SUN / N_FL keep the host `Obser` (reason in
the info line). `ALF_GPU_FAULT=obs` perturbs J (negative control).

## 2. Correctness

Rule: `GPU_TOLERANCE_RULE.md` (same binary, same seeds, GPU path vs `ALF_GPU_DISABLE=1`), harness `testsuite/GPU.tests/gpu_e2e.py`.
New cases: `kondo-vxb-m8`, `tV-auto`, `tV-vxb-m8` (blocks of 8 sites: several blocks and flushes per slice), `kondo-auto-vxb0`
(`ALF_GPU_VXB=0`, byte-identical to `kondo-standard`: the old device path stays covered), `fault-upd-kondo-vxb`, `fault-obs-kondo`
(negative controls, must be rejected). Kondo vertex-block cases also require the info lines of the vertex blocks and of the Kondo
device observables.

| Machine, build | Cases | Result |
|---|---|---|
| melmac, GPU=host (gfortran, 1 thread), 0f63afd6 | `kondo\|tV` (16 cases) | PASSED: confout byte-identical to the CPU path in every numeric case, max scaled diff 1.8e-12 (tol 7.8e-11) Kondo, 6e-13 (tol 4.2e-11) tV; faults rejected (upd 4e-6, obs 1e-3); `kondo-auto-vxb0` byte-identical to `kondo-standard` |
| SuperMUC-NG Ph. 2, Max 1550, ifx `gpu-ser`, 7fac143b | `kondo\|tV` | update chain correct (confout byte-identical, scalars <= 4e-13), but **Dimer_eq wrong (scaled 0.91)**: the dimer went to the SYCL correlation kernel (no kind 5). Fixed in 0f63afd6 (review finding 2) |
| Max 1550, 0f63afd6 (job 568920) | `kondo\|tV` | PASSED, Dimer_eq now correct (see 2.1) |
| A30 (nvhpc 26.11, 256-thread kernel), d68695a2 | `kondo\|tV` | PASSED (see 2.1) |

Same-chain check at production size: the Max 1550 and A30 runs reproduce the acceptance of the pre-P2.11 runs exactly
(L=24 w4t3: 0.404753494262695 in SNG2 job 568526 and in P2.11 job 568915; A30 L=16/24: auto = standard to all digits).

Independent numerics review (numerics-reviewer, read-only, on ed39f5f7): block algebra, per-vertex equivalence with
Wrapgr_mod/Upgrade2 (wrap N_Type order, old/new field, random-number order), phase, Kondo scalars and dimer checked correct; three
must-fix bugs found and fixed in 0f63afd6: (1) race on the staged per-vertex buffer at a wrap without barrier (U_f -> J boundary),
(2) the dimer on the oneMKL/HIP correlation kernels, (3) interleaved if/endif with `ALF_LA_HIP` in `measure_on` (would have skipped
the Hubbard scalars on AMD with `hk_enabled`). Also applied: gate N_FL = 1 only, `kondo-auto-vxb0` reference case, dimer in the obs
fault control.

### 2.1 Checks after the fixes
- Max 1550, 0f63afd6 (job 568920): `kondo|tV` e2e PASSED; confout byte-identical to the CPU path; Dimer_eq within tolerance.
- A30, text build (the HDF5 build writes no comparable text output): with 0f63afd6 the Kondo device scalars were NaN. Cause:
  nvfortran corrupts complex scalars captured into target regions. Fix d68695a2: real scalars in `k_corr` and `kondo_scalars`
  (same values on the other backends). After the fix `kondo|tV` e2e PASSED.
- melmac ctest, ed39f5f7 (the two later fixes only touch device code paths of GPU builds): GNU MPI 109/109; GNU noMPI 118/119;
  GNU noMPI GPU=host 178/179 (incl. `gpu-state-e2e`); convention checks (USE without ONLY, implicit SAVE) pass. The one failure,
  `walkers-gate`, fails the same way on the base ff2b455c (pre-existing).

## 3. Speed

### 3.1 Node throughput, SuperMUC-NG Phase 2 (GPU node 4x Max 1550, CPU node 2x Xeon 8480)
Harness and parameters of `docs/benchmarks/sng2` (`run_set.sh`, `mk.py`, Kondo Bilayer_square, beta = 4, Ltau = 0, 8 bins,
`analyse.py`). CPU values: `KONDO_TV_SPEEDUP_TABLE.md` (not re-measured; the CPU path is unchanged).

Build 7fac143b (job 568915; the update and the timing are those of the final code up to the review fixes):

| L | layout | GPU s/sweep per walker | GPU node sweeps/h | CPU node sweeps/h | speedup | before P2.11 |
|---|---|---|---|---|---|---|
| 12 | w4t3 | 1.62 | 71202 | 270924 | 0.26 | 0.06 |
| 16 | w4t3 | 3.62 | 31846 | 42182 | 0.75 | 0.15 |
| 20 | w4t3 | 6.39 | 18037 | 13002 | 1.39 | 0.28 |
| **24** | **w4t3** | **11.20** | **10287** | **4020** | **2.56** | 0.42 |
| 24 | w2t7 | 6.79 | 8477 | 4020 | 2.11 | |
| 24 | w8t1 | 32.13 | 7171 | 4020 | 1.78 | |
| 28 | w4t3 | 18.75 | 6144 | 1826 | 3.36 | 0.56 |

Final build 0f63afd6 (job 568921, same harness; s/sweep for L != 24 computed as 32 x 3600 / sweeps per hour; d68695a2 only
changes nvfortran-specific scalar handling and was not re-timed on the Max 1550):

| L | layout | GPU s/sweep per walker | GPU node sweeps/h | CPU node sweeps/h | speedup |
|---|---|---|---|---|---|
| 12 | w4t3 | 1.62 | 71308 | 270924 | 0.26 |
| 16 | w4t3 | 3.56 | 32327 | 42182 | 0.77 |
| 20 | w4t3 | 6.36 | 18108 | 13002 | 1.39 |
| **24** | **w4t3** | **11.12** | **10357** | **4020** | **2.58** |
| 24 | w2t7 | | 8537 | 4020 | 2.12 |
| 24 | w8t1 | | 7201 | 4020 | 1.79 |
| 28 | w4t3 | 18.70 | 6162 | 1826 | 3.37 |

**Goal (>= 2x at L=24, beta=4, Ltau=0) reached: 2.58x.**

### 3.2 One walker on an A30 (nividia, nvhpc 26.11), s/sweep, all slices measured (LOBS default), 4 sweeps (L=28: 2)
`standard` = explicit `Sequential_scheme="standard"` with the same binary (device observables on); before P2.11 (handoff):
L=16 6.18, L=24 21.28 with host observables.

| L | auto (vertex blocks) | standard (old device update) | ratio |
|---|---|---|---|
| 12 | 0.76 | 2.36 | 3.1 |
| 16 | 1.34 | 3.98 | 3.0 |
| 20 | 2.27 | 6.16 | 2.7 |
| 24 | 3.67 | 10.47 | 2.9 |
| 28 | 5.79 | not run | |

Where the time goes (A30, L=24, nsys, 4 sweeps, 7fac143b): GPU busy 3.4 s/sweep, of which the block kernel `k_vertices`
2.3 s/sweep (~25 us per vertex), flush and stabilisation GEMMs ~0.6 s, the rest < 0.3 s. Host measurement before the device
observables: ~9 s/sweep at L=24 (one walker).

## 4. Open points and limits
- The block kernel is latency bound (one team; one OpenMP barrier costs ~1 us with nvfortran; dependent L2 loads). nvfortran places
  team-private arrays in shared memory only up to ~48 KB, so G_SS/A/B (3 m^2 complex) do not fit for m = 64. Options measured as
  not or little helpful: thread count 128-1024 (no change), m = 16/32/128 (+-15%). Not tried: native CUDA/SYCL kernel of the
  block loop, m = 24 with the block state in shared memory, fusing the wrap after vertex v with the wrap before v + 1.
- Vertex blocks are gated to Kondo and tV (ham%S0 = 1; a model with its own S0 must not be added), N_FL = 1, rank <= 2, N <= 4, no
  time-dependent coupling; everything else keeps the old device path (then the info file has no "GPU vertex blocks" line).
- Kondo device observables: N_FL = 1, N_SUN = 2 only (dimer formula); other N_SUN keep the host Obser. Ltau = 1 tau
  observables of Kondo stay on the host (not measured here).
- tV node throughput not measured.
- Incident (SuperMUC, 2026-12-01 12:16): a copied build script with old default paths deleted and rebuilt
  `ANTRAG_2026-11-27/build_pp` from its own source src_410c7b04 (same script); old binary md5 d1469afd..., new 9bda348b...
  No job used it at the time.
