# P2.11 handoff: Kondo GPU speed-up (2026-12-01)

Branch `cm/dev/kondo-speedup` (from `Code-modularity-GPU` 8a61df04). Canvas name for CI: `cm/feat/kondo-speedup`. No Fortran has been changed yet. Commits: 737e9925 (table) and the handoff commit on top.

## Goal and done-when
- Goal: Kondo (and, where it follows, t-V) on a GPU node much faster; target Kondo GPU node >= 2x a CPU node at L=24, beta=4, Ltau=0 (node vs node as in `docs/benchmarks/sng2`: 4x Max 1550 vs 2x Xeon 8480).
- Today 0.42x (68.85 s/sweep per walker, 32 walkers; CPU 100.3 s/sweep per rank, 112 ranks = 4020 sweeps/h). Needed: >= 8040 sweeps/h, i.e. about 3.6 s per sweep per tile (Max tile) against about 17 s now (= 68.85/4 walkers per tile): factor about 4.8 on the sequential chain.
- Owner decision (2026-12-01, via manager): do both: (b) a true rank-k delayed update on the GPU AND (a) the whole vertex step on the device, for optimal speed.
- Rules: CPU path (GPU=none) bitwise unchanged; GPU results inside `GPU_TOLERANCE_RULE.md`; numerics-reviewer before "ready"; Hubbard fast path not slower; no merge (manager merges); push only to `fork`; commits `P2.11: <area>: <state>`, author `Luis Thremer <you@example.com>`, trailer `Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>`; report to manager only "ready P2.11" / "partial P2.11" / "blocked: why". Table `docs/benchmarks/sng2/KONDO_TV_SPEEDUP_TABLE.md` is a history: append a block per new measurement, measured values only.

## Measured facts
- Scheme: on the GPU, `Sequential_scheme="auto"` resolves to STANDARD for Kondo/t-V (info line `AUTO -> STANDARD (GPU rule: non-diagonal vertices in the sequential range)`; `qmc_setup_mod.F90:350`, `lowrank_update_mod.F90:374,384-398`, `gpu_lowrank_mod.F90:280`). The CPU resolves auto to DELAYED (`lowrank_update_mod.F90:404`). So SNG2 compared GPU standard against CPU delayed. README/ANSWER_FAKHER corrected by the manager (8a61df04).
- Explicit delayed on the GPU (`gpu_lr_gen_*`, `gpu_lowrank_mod.F90:381-515`) works but is slower: A30, one walker, s/sweep, L=16: standard 6.18, delayed N_delay 16/32/64 = 7.91/8.10/8.18; L=24: 21.28 vs 23.96/23.90/24.37. Observables agree to ~1e-10 (Ener_scal etc.). L=12 auto: 2.80 s/sweep.
- Profile (nsys, A30, L=16, Ltau=0, per sweep): GPU 6.21 s vs 7.20 s for one CPU thread (`ALF_GPU_DISABLE=1`); `cuStreamSynchronize` 242394 calls (1.55 s), `cuLaunchKernel` 157344 (0.83 s), D2H copies 41120 (0.87 s), H2D 53032 (0.27 s); top kernels (calls/sweep, avg): `k_nd_rows` 41040 (9.2 us), `k_nd_cols` 40960 (8.0 us), `k_rk_upd` 8340, `k_site_wrap` 20480, `k_upd_geru` 7460, `k_rk_gpp` 20480; kernels busy only ~1.3 s of 6.2 s; stabilisation `geqr2` 95 calls, 0.07 s. Acceptance 0.386 (L=16), 0.383 (L=24), GPU = CPU. Full tables: `~/alf-gpu/runs_kondo_prof/RESULT.md` on nividia.
- Event model (read from code): 160*L^2 vertex updates per sweep (Kondo: L^2 diagonal rank-1 `U_f` vertices then L^2 non-diagonal rank-2 J vertices; N_FL=1, Ndim=2L^2); about 4.5+4a blocking events (launch or host<->device copy) per vertex (a = acceptance): ~266k predicted vs 251k measured at L=16. About 25 us per event on the A30. At L=24: ~6e5 events, ~15 s of the 21 s on the A30. Hubbard submatrix block mode needs ~12 round trips per block of 64 vertices.
- Processes on one A30 do not overlap (no MPS): 1/2/4/8 processes, L=16: 6.22/12.64/25.70/52.76 s per sweep each, GPU 28% busy. Node throughput = tiles x (1 sweep per ~17 s at L=24); A30 single walker 21.3 s agrees. (Behaviour of the Max 1550 is inferred, not measured.)
- Kondo has no device observables and no device tau pass: `gpu_obs_setup` is called only from `Hamiltonian_Hubbard_smod.F90`; G goes to the host at every measured slice, `Obser`, `TAU_M`, `OBSERT` run on the host. Cost at L=24 not measured (possible extra part of the unexplained ~45% in the analysis).
- Not measured: Kondo GPU L>=32, acceptance/params of the SNG2 runs, Max 1550 event latency, H100 numbers for this task.

## Papers
- arXiv 1708.00744 (McDaniel, D'Azevedo, Li, Wong, Kent) is the right one but covers only batching k rank-1 column moves (Eqs. 1-4: determinant lemma and Woodbury at the flush, one GEMM; look-ahead small determinants on the CPU). It gives no per-proposal formulas, no incremental small-matrix update, no non-diagonal or rank>1 vertices. Read via ar5iv only (PDF unreadable).
- Candidate sources for rank-k, not yet read (owner offered to supply them): Sun and Xu, arXiv 2308.12005 (PRB 109, 235140); published McDaniel et al. (DOI 10.1063/1.4998616); Gull et al., PRB 83, 075122 (2011) (submatrix update; source of ALF's submatrix scheme); Nukala and Kent, J. Chem. Phys. 130, 204105 (2009); the ALF 2.0 paper section on delayed/submatrix. Citation details are from memory: verify.

## Derivation done (independent of the papers), verified numerically
Generalised block mode, rank-1 Hubbard being the special case. A block of vertices at one slice touches a site set S (m sites, overlaps allowed); R = all other sites. State kept on the host: G_SS exact (m x m) and A, B, K (m x m), start A=B=1, K=0. Then G_RS = G0_RS A, G_SR = B G0_SR, G_RR = G0_RR + G0_RS K G0_SR. Per vertex on P in S, with E the wrap factor (identity outside P):
- wrap: G_SS <- E G_SS E^-1, A <- A E^-1, B <- E B (K unchanged);
- update (Delta on P, B_mat -> (1+Delta) B_mat): Z = (1 + Delta (1-G)_PP)^-1 Delta; K <- K + A e_P Z e_P^T B; A <- A (1 - e_P Z (1-G)_PS); B <- (1 + G_SP Z e_P^T) B; G_SS <- G_SS - G_SP Z (1-G)_PS (use the A, B before the update in K).
Decisions need only G_SS (host, O(r m^2) per accepted vertex): no device round trip inside a block. Flush on the device: gather C = G0(:,S), Rr = G0(S,:) once; G(:,S) = C A, G(S,:) = B Rr, G += C K Rr with S rows/cols overwritten by G_SS: two GEMMs like `blk_flush`. `docs/ai/phase2/p2_11/block_oracle.py` checks this against the full inverse: max error 3e-16..8e-16 for rank 1, 2, 3, real and complex, overlapping sites (run: `python3 -I block_oracle.py`, needs numpy). Not yet derived: the hopping wrap (Op_T) interplay at slice ends (separate whole-G kernels exist), N_FL > 1 and `Symm`/time-dependent half steps, the exact mapping of Kondo's Op_V (`P`, `E`, type, `V_exp` tables) onto E and Delta.

## Code places that matter
- Per-vertex path today: `Prog/gpu_update_mod.F90`: `site_update` :506, `rk_block` :372, `rk_xtri` :388 (host, X/Tri of rank r), `site_wrap2` :428, `site_wrap` :441, `gpu_wrapgrup` :801, `gpu_wrapgrdo` :880, kernels `k_rk_gpp` :273, `k_rk_prep` :296, `k_rk_upd` :326, `k_site_wrap` :201.
- Delayed general path: `Prog/gpu_lowrank_mod.F90`: `gpu_lr_gen_ok` :~370-387, `gpu_lr_gen_wrap` :391, `gpu_lr_gen_block` :426, `k_gen_block` :440, `gpu_lr_gen_accept` :462, `k_gen_accept` :482 (G = G0 - X Y^T); wrap kernels `k_nd_rows/k_nd_cols` in `gpu_wrap_mod`.
- Block mode to generalise (Hubbard submatrix): `gpu_lr_blockmode` :1468, `blk_begin` :1684, `blk_end` :1763, `blk_flush` :2025, `gpu_lr_blk_enter/leave` :2057/:2074, `blk_wrap_vertex` :2083, `blk_gpp` :2100, `k_blk_gather` :1612, `k_blk_scale` :1645; fused step/commit/sync (rank-1): `gpu_lr_step_up` :1298, `gpu_lr_step_down` :1331, `gpu_lr_defer` :1367, `gpu_lr_commit` :1394, `gpu_lr_sync` :1427; `fast_check` :914 (Hubbard fast/block mode impossible for Kondo today).
- Model: `Prog/Hamiltonians/Hamiltonian_Kondo_smod.F90` (Op_V per slice: rank-1 diagonal U_f vertices, rank-2 non-diagonal J vertices); CPU delayed general: `Prog/lowrank_update_mod.F90`.
- Device observables for Hubbard only: `gpu_obs_setup`; tau pass: `gpu_tau_pass`, `Obs_FT_hook`. Flow of one Ltau=1 bin with host/device split and equations: `docs/ai/phase2/p2_11/alf-bin-flow-ltau1.html` (Archify page, MathJax needs network).
- Structured code analysis (read from code, with file:line and read/inferred tags): `docs/ai/phase2/p2_11/KONDO_GPU_ANALYSIS.md`. Note its 45 us per event came from calibrating the README table; the A30 profile gives ~25 us and says latency explains most of L=24, not 39%.

## Tried and ruled out
- Explicit `Sequential_scheme="delayed"` (N_delay 16/32/64): slower on A30 (see above).
- More processes per GPU: no gain (serialised, no MPS). Not tested on Max 1550.
- Not tried: MPS on nividia, `ZEX_NUMBER_OF_CCS` on Intel, H100 runs, device observables for Kondo.

## Open design questions
1. Block size: sites m <= N_delay (auto n0 = 32 at L=24, 16 at L=16) or larger (m up to 64-128 costs host m^2 r per accept; GEMM N x N x m per block). Does a block span U_f and J vertices of a slice (allowed: overlaps are fine)?
2. Keep the existing submatrix M/S code for Hubbard and add the general (G_SS, A, B, K) mode beside it first, or unify later (A, B diagonal for rank-1)?
3. Option (a) device-resident Metropolis (random numbers drawn on the host in order, uploaded per slice): needed once the host block decisions are the bottleneck? The block mode already removes most round trips; decide after measuring.
4. Device observables for Kondo (G to host per measured slice at L=24): measure first.
5. Tolerance: delayed vs standard differ ~1e-10 on Ener_scal (A30); check against `GPU_TOLERANCE_RULE.md`.
6. N_FL > 1, `Symm`, time-dependent vertices, Ltau=1 tau pass with the new mode.

## Machines, builds, inputs
- nividia (ssh, 1x A30, nvhpc 26.11, driver 620.70.10): build `~/alf-gpu/build_kondo.sh` (`. ~/alf-gpu/env/nvhpc26_11.sh; ./configure.sh PGI MPI HDF5 GPU=nvidia NO-INTERACTIVE; ALF_GPU_CC=cc80; make -j12 all`), source copy `~/alf-gpu/src/ALF-kondo` (rsync of this worktree at 8a61df04-equivalent 13df9011, not a git checkout), binary `~/alf-gpu/bin/ALF-kondo-nvhpc26.11.out` (~100 s build). Runs hold `flock ~/alf-gpu/gpu.lock`; one MPI-free process, `OMP_NUM_THREADS=1`; the seeds file from `Scripts_and_Parameters_files/Start` must be in each run dir. Runs: `~/alf-gpu/runs_kondo_prof/{L12,L16,L16_cpu}`, `~/alf-gpu/runs_kondo_exp/` (scripts `common.sh exp1.sh exp2.sh`, `RESULT.md`).
- Input: `docs/ai/phase2/p2_11/parameters_kondo_L16_ltau0.txt` (Kondo, Bilayer_square, N_SUN=2, N_FL=1, beta=4, Dtau=0.1, Nwrap=10, NSweep=2, NBin=1, Ltau=0, Sequential_scheme="auto", N_delay=0). Per-sweep time = ALF "CPU Time" / 2.
- Other machines allowed for this task: ssh intel; helma/H100; SuperMUC-NG Phase 2 test queue via the `supermuc2` skill (owner login needed). Local checks on melmac before any canvas push (`AGENTS.md` "Checks before you say done").
- Haiku subagents (`test-runner`) built, profiled and ran the experiments; the owner allows Haiku subagents. `rtk` is installed (`/opt/homebrew/bin/rtk`) for shorter shell output.

## Scratch artifacts
Copied here: `docs/ai/phase2/p2_11/` (analysis, oracle, flow page, parameters). Not copied (session scratchpad, may vanish): Archify clone and working files.
