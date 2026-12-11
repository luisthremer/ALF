> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_17_INVENTORY.md from tag archive/cm/dev/p2-17-residency, commit e2e8842a921d84fe99df48920875acd04a00b7a7, commit date 2026-12-02. Read-only record; the code it describes is not in the tip unless stated.

# P2.17 step 1: inventory of host <-> device traffic and host work on the GPU path

Base: `fork/Code-modularity-GPU` ede8f1fa. Branch `cm/dev/p2-17-residency`. This step reads and measures; it changes no code and no numerics.
Owner's goal (2 Dec): data move to the host only at measurement of user-defined observables and output; "do it for everything" (D3.2): every model and
every feature through general mechanisms, not per-model code.

Notation: N = Ndim (sites x orbitals), nfl = N_FL_eff, Ltrot, nst = NSTM = Ltrot/Nwrap, Nop = vertices per slice, r = N_non_zero of a vertex,
nd = N_delay, b = block length (<= nd), np = N_part (projector). Complex = 16 B. "sync" = host waits (target update, blocking target region, library call
with wait). Backends: nv = nvidia (cuSOLVER/cuBLAS), in = intel (oneMKL/SYCL), am = amd (hip), host = GPU=host (no real transfers).
Source of the rows: two read-only code surveys of the files named per group (2 Dec 2026); sizes are from the code, frequencies from the call graph.
Rows marked *unclear* were not settled by reading. Self-test and debug-only transfers (`gpu_wrap_selftest` and every `target update` in
`gpu_wrap_mod.F90` 1721-2674, `dl_state`, `gpu_stab_selftest*`, `ALF_GPU_FAULT*`, `ALF_GPU_CGR_LU` modes on nv/in) are excluded.

## 1. Static inventory (production paths)

### 1.1 Where the whole run, a whole feature or the whole tau pass is on the host (gates)

| ID | gate | file:line | consequence |
|---|---|---|---|
| R1 | `gpu_supported` refuses: ALF_GPU_DISABLE; STAB1/STAB2; STAB3 or global tau moves on HIP; timed `N_delay<0`; no offload device (not GPU=host); Op_V type outside 1..4; diagonal type-4; field types differing between flavours; `Op_V%N > 8`; time-dependent coupling `g_t`; unknown or oversized time-dependent hopping; static element after a time-dependent one | `gpu_state_mod.F90:555-682` | the WHOLE run is the CPU path |
| R2 | device tau pass is on only if `gpu_stab_on`, `Ltau=1`, no projector, no reconstruction, **and** `gpu_obs_tau_active()` (device tau observables exist: Hubbard, Kondo) | `gpu_tau_mod.F90:160-186` | every other model with `Ltau=1`: TAU_M (propagation, CGR2_2, stabilisation) and `Tau_p` on the host, stacks exported D->H every backward stab point (Q3) |
| R3 | device observables refused (host `Obser` after D->H of G every measured slice): every model except Hubbard and Kondo (only those two call `gpu_obs_setup`: tV, Spin_Peierls, Z2_Matter, LRC, Hubbard_Plain_Vanilla, user models); and in Hubbard/Kondo: N_FL not 1 or 2, `Calc_Fl` reconstruction, (Langevin/HMC/global MALA) with Ltau=1, Kondo with N_FL != 1 or N_SUN != 2, h0 != 0 without `Obs_local`, nonstandard `Obs_eq` layout, `td_symm_active .and. Symm` | `gpu_obs_mod.F90:175-228, 316-337` | host Obser, Symm, GR_reconstruction; and R2 for Ltau=1 |
| R4 | vertex-block kernel (`gpu_vxb_on`) only for model name KONDO or TV, N_FL=1, rank <= 2, N <= 4, no `g_t`, no reconstruction, `lr_mode=0` | `gpu_vxblock_mod.F90` | every other model: per-vertex or delayed path (R5) |
| R5 | per-vertex Metropolis on host: STD path (U3), general vertex STD (U5), delayed non-fast (L1, L8), submatrix non-block (L2/L13) | see 1.3 | one sync per vertex per flavour |
| R6 | sequential MALA / global tau MALA: `gpu_host_sweep(on)` switches device stab, tau and update off for the whole sweep | `main.F90:413-423`, `gpu_tau_mod.F90:131-151` | whole sweep on host + stack round trip (M1) every sweep |
| R7 | Global moves (`Global_Updates`), tempering `Exchange_Step`, HMC/MALA determinants (`Compute_Fermion_Det` host WRAPUL/QR/Det), Langevin/HMC/MALA proposals and Metropolis | `Global_mod.F90:111-649`, `Langevin_HMC_mod.F90:520-781` | wholly host, device only brackets them (M1, G5) |
| R8 | projector: host LU of the np x np S at every CGRP (Q10/ST15); projector with Ltau=1: D->H of U and G | `gpu_stab_mod.F90:2506-2567` | per stab point |
| R9 | STAB3 / STABLOG builds: host ZGEQP3 per CGR and per CGR2_2 (ST10, TA4) | `gpu_stab_mod.F90:1054-1060`, `gpu_tau_mod.F90:450-455` | largest byte source of those builds |

### 1.2 Stabilisation, CGR, tau pass, backend libraries (`gpu_stab_mod`, `gpu_tau_mod`, `gpu_wrap_mod`, `Libraries/Modules/linalg_*`)

| ID | file:line | what moves / host work | size | frequency | trigger | backends |
|---|---|---|---|---|---|---|
| ST2 / Q3 | gpu_stab_mod 518-549 | D->H of U, V, D of the new stack slot (projector: U only) | 32N^2+16N per flavour | per backward stab point (nst per sweep per flavour) | Ltau=1 and device tau off (R2), projector | all |
| ST1 / G7 | gpu_stab_mod 476-498 | D->H U,V,D of every stack slot (`gpu_stab_get_st`) | (32N^2+16N) x nst x nfl | per Langevin/HMC/MALA reset | Langevin etc. with Ltau=1 | all |
| ST3, ST11, TA5, CU2, ON1, HP1 | gpu_stab_mod 625, 1062; gpu_tau_mod ~458; linalg_*_mod `*_zqrpp` | pre-pivoted QR: column norms D->H, **host stable insertion sort O(n^2)**, ipvt H->D; host `Pivot_phase` loop O(N) | 8n down + 4n up (n = N, tau: 2N) | per decompose per flavour (2 per stab point), per CGR, per tau stab point | default QR (all builds without STAB3/STABLOG) | nv, in, am; host trivially |
| ST4 / Q8 | gpu_stab_mod 633-644, 713-735 | STABLOG: norms D->H, host selection sort O(N^2), perm H->D | 12N | per decompose | STABLOG | all |
| ST5 / Q4 | gpu_stab_mod 745, 1983-2008 | `dev_testscale`: D->H of 3 reals + implicit tofrom of scalars after a reduction and a *serial* target region | ~30 B, 1-2 syncs | per decompose per flavour | default | all |
| ST6 / Q5 | gpu_stab_mod 851; linalg_cuda_mod 229-245 | `la_device_sync` + D->H phase (16 B); CUDA also reads back `dinfo(1:islot)` | 16 + 4 islot B | per CGR per flavour (2 nst nfl per sweep) | always | all |
| ST7 / TA7 | gpu_stab_mod 920, 2011-2056 | `dev_prec`: D->H 4 reals, serial device regions; tau pass does it 4x per stab point | 32 B each | per CGR with precision control; 4x per tau stab point | default | all |
| ST10 / Q7 | gpu_stab_mod 1054-1060 | **STAB3/STABLOG: D->H of N x N T, host ZGEQP3 O(N^3), H->D T, tau, ipvt** | 32N^2+20N | per CGR per flavour = 2 nst nfl per sweep | STAB3, STABLOG builds | nv, in, host (STAB3 refused on am) |
| TA4 / T3 | gpu_tau_mod 450-455 | same for the 2N x 2N matrix of CGR2_2 | 128N^2+24N | per tau stab point per flavour (nst nfl per sweep) | STAB3/LOG + Ltau=1 | nv, in, host |
| ST12 | gpu_stab_mod 1524, 1249, 1956 | `k_phase`, `k_cgr_phase`, `k_det_phase_u`: serial O(N) device regions with `map(to: ph0)` (16 B) | 16 B + serial O(N) | per decompose / CGR | default | nv, in, host (am: hk_* kernels) |
| ST15 / Q10 | gpu_stab_mod 2506-2554 | projector CGRP: D->H p_S (np x np), host ZGETRF O(np^3), host phase+perm, H->D | 32 np^2+20 np | per CGRP per flavour (2 nst nfl per sweep) | projector | all |
| ST16 / Q2 | gpu_stab_mod 2558-2567; qmc_sweep 240, 284, 305 | projector Ltau=1: D->H udw_U(:,1:np,2) and G | 16 N np + 16N^2 | per sweep (stab points in the Theta window) | projector Ltau=1 | all |
| ST17 / Q13 | gpu_stab_mod 1265-1289 | `gpu_stab_put_udv`: H->D all stacks, then (2+nst) device QRs per flavour for the det tracking, D->H dets | 32N^2 (nst+2) nfl up | once at setup; after every tempering exchange and every sweep with Global_moves | tempering, Global_moves | all |
| ST18, ST19 / M1 | gpu_stab_mod 1298-1334 | `gpu_temper_pre`: D->H all stacks + G; `gpu_temper_post`: H->D nsigma_d + ST17 | 2 x 32N^2 (nst+2) nfl + 2 x 16N^2 nfl | per exchange (every N_Tempering_frequency sweeps); **every sweep** with Global_moves; every sweep of sequential/global-tau MALA (R6) | tempering (non-PP), Global_moves, MALA | all |
| ST20 / M5 | gpu_stab_mod 1365-1419 | walker store/load: D2D of the whole device state, D->H nsigma_d on load | state size; 16 Nop Ltrot | per walker per sweep | N_walkers>1 | host, nv checked |
| ST21 | `Operator_mod.F90:160-173` via gpu_stab_mod 898-900 | host `Op_phase`: cos/sin loop over Nop x Ltrot reading host nsigma%Phi, per CGR per flavour | no bytes; host Nop Ltrot | per CGR per flavour | always | all (whether host `nsigma%Phi` is current on the device path: *unclear*) |
| TA2 / T2 | gpu_tau_mod 414/418 | D->H D1(1), D2(1) to pick the CGR2_2 branch (blocking) | 32 B | per tau stab point per flavour | Ltau=1 device tau | all |
| ON2 | linalg_onemkl_mod, linalg_sycl_shim.cpp | every oneMKL LAPACK call ends in `wait_and_throw` + host scratchpad-size queries; hybrid host panels inside oneMKL *unclear* (library internals) | 0 explicit | per LAPACK call: per decompose 2, per CGR 1, per tau stab point 4 | production | in |
| HP2, HP3, HP4 | linalg_hip_mod, alf_la_hip_shim.cpp, alf_hip_kernels.hip.cpp | hipSOLVER calls: sync + 4 B info readback; NaN guard D->H; `presync` turns every later `target update` into a hard sync | 4 B + sync | per call | tau pass; large N | am |
| TA9 / WR3 | gpu_tau_mod 330-349; gpu_wrap_mod 1096-1141, 1360-1383, 1557-1575 | host loops that launch kernels per operator/segment/group (launch overhead only) | 0 B | per slice | non-table operators, td operators, tau pass | all |
| WR1, WR2 | gpu_wrap_mod 266-288, 366-396 | H->D of the identity matrix inside each `k_set_c` | 16N^2 x few | once | ALF_GPU_HOPD=1 (opt-in), Symm setup | all |

### 1.3 Updates (`gpu_update_mod`, `gpu_lowrank_mod`, `gpu_vxblock_mod`, `qmc_sweep_mod`)

| ID | file:line | what moves / host work | size | frequency | trigger | backends |
|---|---|---|---|---|---|---|
| U3 | gpu_update_mod 595 | STD path: D->H G(p,p); ratio, decision, `ranf_wrap`, `ham%S0`, `nsigma%flip` on the host | 16 B | **per vertex per flavour: 2 Nop Ltrot nfl syncs per sweep** | rank-1 diagonal vertex, STD mode | all |
| U4 | 682 | H->D one nsigma_d element | 16 B | per accepted vertex | STD | all |
| U5, U6 | gpu_update_mod 382-384, 645 | general vertex STD: H->D rk_p (r ints), kernel, D->H rk_g (r^2), host `rk_xtri` O(r^3); accept: H->D 2r^2+r | 16r^2 down, 32r^2+4r up | per vertex per flavour | rank > 1 or N > 1 (Kondo, tV, Spin_Peierls, type-4, Z2) when vxb refuses | all |
| U7 | 747 | H->D each restored flip after a rejected multi-flip global tau move | 16 B/flip | per rejected move | `N_Global_tau>0` | nv, in, host |
| U8 | 805-975 | per-vertex host work in the non-block paths: `nsigma%flip`, `ham%S0`, T0, `ranf_wrap`, `Control_upgrade[_eff]`, phase | host scalar | per vertex | every non-vxb, non-block path | all |
| L1 | gpu_lowrank_mod 800 | delayed non-fast: D->H res2 | 16 B | per vertex per flavour | delayed with nfl>2 or multi-site vertices | all |
| L4 | 1156, 1200 | delayed fast: 1 fused launch + D->H gbuf | 16 B (nfl=1) or 32(nd+1) B (nfl=2) | **per vertex, 1 sync** | delayed, nfl<=2, single-site table ops | all |
| L8, L9 | 433-435, 472 | delayed + general vertex: H->D gp (r), D->H gb (r^2); accept H->D 2r^2+r | 16r^2, 32r^2+4r | per vertex per flavour | delayed + rank>1 | all |
| L10-L12 | 1741-1743, 1801, 1836 | submatrix **block mode**: begin: H->D bsd(nd,2), `k_blk_gather`, D->H gbd(nd,nd,2); end: H->D cbuf (2nd+nd^2) x2, bS_d, nsigma_d(b), per-flavour gather + 2 GEMMs | down 32 nd^2, up ~32(2nd+nd^2)+16b | per block (about Nop/nd per slice side) | submatrix + fast (default for Hubbard `auto`) | nv, am, host; in: own async path (BL1-BL3: `alfsb_copy/gather`, drain per block, `ALFSH_BLKFUSE`) |
| L13 | blk_wrap_vertex, blk_gpp, gpu_lr_accept | **host per-vertex O(b + k^2) factors, ratio, accept (`M_h`, `W_h`)** | host | per vertex | block mode | all |
| L2, L3, L6 | 808-812, 1000, 1074, 692-696 | submatrix non-block paths (probably unreachable for table operators; *unclear*) | small | per vertex / flush | submatrix + non-fast | all |
| X1, X6 | gpu_vxblock_mod 237-375 | vxb pass: host loop per vertex (`nsigma%flip`, `ham%S0`, T0, 2 `ranf_wrap`, block partition), random numbers drawn up front for the slice; host counters and `nsigma%f = vhs` after | host O(Nop) | per slice pass | Kondo, tV | all |
| X2, X5 | 342-343, 357 | one H->D bundle (nv x ~100 B + blocks) and one D->H (4 nv + 16 B) per pass | ~100 Nop B | per slice pass (1 each) | Kondo, tV | all |
| X4 | 460-484 | per block 7 launches (native) / 8 (OpenMP): gather, kernel, 3 GEMMs, scatter(2), no transfer | 0 | per block (<= 64 sites) | Kondo, tV | nv, in native; am OpenMP |
| U9, U11 | 805-975, 471-505 | hopping wraps on device: kernels per checkerboard group per product per flavour, 4 products per slice (HOPD: 1 GEMM); gpu_placegr: Nop kernels per move | 0 | per slice | all | all |

### 1.4 Observables, output, bins (`gpu_obs_mod`, `observables_mod`)

| ID | file:line | what moves / host work | size | frequency | trigger | backends |
|---|---|---|---|---|---|---|
| Q1 / U2 | qmc_sweep_mod 151, 209; gpu_update_mod 182 | **D->H G of every flavour, then host `Obser`, Symm, GR_reconstruction** | 2 Ltrot nfl 16N^2 per sweep | per measured slice | every model without device obs (R3) | all |
| O2 | gpu_obs_mod 459-521 | device measure: 3-5 scalar reductions (each an implicit D->H + sync), one `k_corr` per observable (3-5), Symm = 2 GEMMs per flavour; HIP: one `hk_scalars` D->H 48 B | 48-80 B | per measured slice | Hubbard, Kondo | all |
| O3 | 822, 829 | D->H tacc, tacc0; H->D zeros | 16 N Nt Norb^2 nobs each way | per bin | Ltau=1 device tau | all |
| O4 | 833, 842 | D->H acc, acc0, acc_loc; H->D zeros | 16 N Norb^2 nobs each way | per bin | device obs | all |
| O5 | 1140, 1142 | device Fourier transform: H->D X(ns,m), 1 GEMM, D->H Y(ns,m) | 16 ns m each way, m = Ntau Norb^2 | per Obs_Latt with Ntau>1 per bin | Ltau=1 on a GPU-active run | all |
| O6 | gpu_obs_mod 887-1095 | device tau measure: symm_apply x3-4 per flavour + `k_tcorr` per observable | 0 | per tau slice per pass | device tau | all |
| O7 | observables_mod `Print_bin_*`, `Pr_obs`; `nsigma%out` | normalisation, MPI reduce, file/HDF5 write (zlib), formatted text output | host | per bin | all | all (must stay, output) |
| O8 | Hamiltonian `Obser`/`ObserT` | user/pre-defined observables as host code | host O(N^2..N^3) per slice | per measured slice | models without `gpu_obs_setup` | all |

### 1.5 Langevin, HMC, MALA, global moves, tempering (`gpu_langevin_mod`, `Langevin_HMC_mod`, `Global_mod`, `main.F90`)

| ID | file:line | what moves / host work | size | frequency | trigger |
|---|---|---|---|---|---|
| G3 | gpu_langevin_mod 270 | D->H forces lg_F(Nop, Ltrot) | 16 Nop Ltrot | per force pass (every leapfrog step / proposal) | Langevin, HMC, MALA |
| G5 | 291 | H->D whole nsigma_d | 16 Nop Ltrot | per storage reset (every leapfrog step / proposal / accept-reject) | same |
| G4 | 222-260 | per force pass: per slice wraps, force kernels, CGR with host `Op_phase`, `Control_PrecisionP`; observables via device `Obser` if active else D->H G + host | | per force pass | same |
| G7 | 313-322 | Ltau=1: D->H of all stacks + G (device obs/tau are off for this combination) | 32N^2 nst nfl + 16N^2 nfl | per reset | same, Ltau=1 |
| G8 | Langevin_HMC_mod 520-531, 774 | host noise `rang_wrap`, field update loops, accept `ranf_wrap`; fields on the host | host Nop Ltrot | per update / step | same |
| G9 | 538-545, 605, 642, 732-735, 781 | `Compute_Fermion_Det` on the host, `storage="Empty"`: full host WRAPUL/QR/Det of the whole chain per determinant (old if not cached, new) | host Ltrot N^3 | per HMC trajectory, per MALA proposal | HMC, global MALA |
| M2 | Global_mod 460-649 | `Global_Updates` wholly host (2 host `Compute_Fermion_Det` per move, host CGR for new G) + M1 round trip | host N_Global Ltrot N^3 | per sweep | Global_moves |
| M3 | Global_mod 111-418 | `Exchange_Step` wholly host + MPI swap of nsigma, GR, stacks | | per tempering step | tempering |
| M4 | main.F90 413-423 | R6 | | per sweep | sequential MALA, global tau MALA |
| M6 | main.F90 331-345, 435 | per bin: flush (O3, O4), `Pr_obs`, `nsigma%out`, `Langevin_HMC_cache_pack` | | per bin | all |

### 1.6 Features that run wholly on the CPU path (`gpu_supported`, R1) and soft fallbacks

Whole run on the CPU path: see R1. No refusal exists for projector, Symm, N_FL, N_SUN, rank-r vertices, LRC, Spin_Peierls, Z2, tV, bilayers, Ltau=1,
Langevin, HMC, MALA, tempering or Global_moves; these are accepted and then run partly or wholly on the host as listed above. The header comment of
`gpu_state_mod.F90` ("Hubbard model only (D3)", lines 43, 71-95) is outdated: nothing checks the model name. Soft refusals: `ALF_GPU_NOUPDATE=1` turns
device stabilisation, observables and tau off together; `fast_check` (gpu_lowrank 917) decides the delayed fast path.

## 2. Measured inventory

### 2.1 A30 (nividia), nsys, per sweep

Binary: tip ede8f1fa, nvfortran 26.11, `GPU=nvidia`, HDF5, `OMP_NUM_THREADS=1`, every run under the machine lock. Per sweep = (run NSweep 4 - run NSweep 2) / 2,
NBin 1, Beta 4, Dtau 0.1, Nwrap 10. Size L1 = L2 = 16 (Kondo and bilayer Hubbard 12 x 12 because `Bilayer_square` needs even L; ladder 128 x 2; Z2_Matter
Dtau 0.05). `s/sweep` is the ALF wall time under nsys (profiling overhead included, 5-15 %); "GPU idle" = 1 - union of kernel and memcpy intervals / wall,
so it is **host work + launch latency + synchronisation waits**. Copies are CUPTI MEMCPY H->D / D->H records, syncs are CUPTI synchronisation records.
Raw: `p2_17/a30/` (`results.tsv`, `results_auto.tsv`, `all_runs_metrics.tsv`, scripts, csv of 6 cases). Every run: `GPU path (gpu_state): ACTIVE`;
no correctness comparison was made (measurement only). Machine overlap: two builds of another session ran on the A30 without the lock at
15:45-15:47 and 15:53-15:55 CET; they did not overlap the locked runs (every run of this step went through the lock, builds ran earlier at ~15:35);
timings of this table are therefore without a known overlap, but another session's builds and the
host load average (1-1.5, other users) were not controlled; counts and bytes do not depend on that.

**Caveat on the scheme.** The case file of the non-Hubbard rows (first table) inherited `Sequential_scheme = "standard"` from `Start/parameters`; production uses
`auto`. The Hubbard rows have all four schemes. Table 2.1b repeats Kondo, tV, Spin_Peierls, Z2_Matter, LRC and the projector with `auto, N_delay 64`.
With `auto` the info file says: Kondo and tV -> STANDARD with the vertex-block kernel (P2.11/P2.13, "GPU vertex blocks ... native block kernel"); Spin_Peierls,
Z2_Matter, LRC -> "AUTO -> STANDARD (non-diagonal vertices)" **without** vertex blocks (the per-vertex path U5/U6): identical to the `standard` rows.

#### 2.1a All cases as first run (Hubbard: four schemes; others: scheme `standard`, see caveat)

| case | tau pass | obs | s/sweep | MB H->D | MB D->H | copies H->D | copies D->H | syncs | sync s | memcpy s | kernel s | GPU idle |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hubMz-L0-auto | OFF | DEVICE | 0.46 | 12.8 | 10.6 | 5896 | 1677 | 15198 | 0.17 | 0.010 | 0.16 | 73% |
| hubMz-L1-auto | ACTIVE | DEVICE | 0.63 | 12.9 | 10.6 | 6115 | 1854 | 19067 | 0.27 | 0.009 | 0.27 | 65% |
| hubMz-L0-dly32 | OFF | DEVICE | 1.19 | 0.3 | 21.7 | 776 | 20877 | 54795 | 0.42 | 0.033 | 0.36 | 70% |
| hubMz-L1-dly32 | ACTIVE | DEVICE | 1.39 | 0.5 | 21.7 | 995 | 21054 | 58664 | 0.53 | 0.033 | 0.48 | 67% |
| hubMz-L0-sub32 | OFF | DEVICE | 0.35 | 23.3 | 21.0 | 3336 | 1037 | 10078 | 0.14 | 0.009 | 0.14 | 73% |
| hubMz-L1-sub32 | ACTIVE | DEVICE | 0.53 | 23.4 | 21.1 | 3555 | 1214 | 13947 | 0.25 | 0.011 | 0.26 | 63% |
| hubMz-L0-std | OFF | DEVICE | 2.40 | 0.5 | 0.7 | 9598 | 41357 | 130988 | 0.94 | 0.090 | 0.53 | 75% |
| hubMz-L1-std | ACTIVE | DEVICE | 2.31 | 0.6 | 0.8 | 9817 | 41534 | 134857 | 0.80 | 0.072 | 0.50 | 76% |
| hubSU2-L0-auto | OFF | DEVICE | 0.30 | 12.7 | 10.5 | 5745 | 1597 | 11674 | 0.11 | 0.010 | 0.09 | 75% |
| hubSU2-L1-auto | ACTIVE | DEVICE | 0.39 | 12.8 | 10.5 | 5916 | 1686 | 13671 | 0.16 | 0.009 | 0.14 | 69% |
| hubSU2-L0-dly32 | OFF | DEVICE | 1.04 | 0.2 | 0.4 | 625 | 20797 | 50936 | 0.34 | 0.031 | 0.28 | 71% |
| hubSU2-L1-dly32 | ACTIVE | DEVICE | 1.12 | 0.3 | 0.4 | 796 | 20886 | 52933 | 0.39 | 0.032 | 0.34 | 70% |
| hubSU2-L0-sub32 | OFF | DEVICE | 0.23 | 23.2 | 21.0 | 3185 | 957 | 7196 | 0.08 | 0.009 | 0.07 | 75% |
| hubSU2-L1-sub32 | ACTIVE | DEVICE | 0.28 | 23.3 | 21.0 | 3356 | 1046 | 9193 | 0.13 | 0.006 | 0.13 | 68% |
| hubSU2-L0-std | OFF | DEVICE | 1.26 | 0.4 | 0.4 | 7831 | 20797 | 65294 | 0.49 | 0.052 | 0.27 | 77% |
| hubSU2-L1-std | ACTIVE | DEVICE | 1.21 | 0.5 | 0.4 | 8002 | 20886 | 67291 | 0.41 | 0.040 | 0.24 | 77% |
| hubp-L0 | OFF | DEVICE | 4.73 | 9.0 | 9.7 | 18645 | 82400 | 261459 | 1.79 | 0.199 | 0.97 | 76% |
| hubp-L1 | OFF | DEVICE | 7.51 | 9.0 | 20.2 | 18645 | 82418 | 261477 | 1.80 | 0.202 | 0.98 | 85% |
| kondo-L0 | OFF | DEVICE | 2.86 | 1.2 | 1.0 | 31369 | 23515 | 139603 | 1.10 | 0.086 | 0.68 | 73% |
| kondo-L1 | OFF | DEVICE | 3.70 | 1.2 | 10.3 | 31369 | 23525 | 139610 | 1.08 | 0.092 | 0.67 | 79% |
| tv-L0 | OFF | HOST | 13.73 | 4.9 | 87.5 | 155519 | 71839 | 616172 | 5.23 | 0.409 | 3.22 | 74% |
| tv-L1 | OFF | HOST | 15.46 | 4.9 | 94.8 | 155519 | 71849 | 616179 | 5.04 | 0.406 | 3.21 | 77% |
| sp-L0 | OFF | HOST | 9.89 | 1.6 | 85.8 | 70018 | 61599 | 380206 | 3.13 | 0.251 | 2.08 | 77% |
| sp-L1 | OFF | HOST | 13.82 | 1.6 | 93.2 | 70018 | 61609 | 380213 | 3.16 | 0.260 | 2.09 | 83% |
| z2-L0 | OFF | HOST | 14.91 | 1.4 | 172.0 | 94928 | 82239 | 653150 | 4.81 | 0.347 | 3.52 | 74% |
| z2-L1 | OFF | HOST | 16.61 | 1.4 | 187.8 | 94928 | 82261 | 653165 | 5.03 | 0.357 | 3.62 | 76% |
| lrc-L0 | OFF | HOST | 3.17 | 0.4 | 83.2 | 20399 | 20639 | 124663 | 1.02 | 0.101 | 0.62 | 77% |
| lrc-L1 | OFF | HOST | 4.80 | 0.4 | 90.6 | 20399 | 20649 | 124670 | 1.01 | 0.103 | 0.62 | 85% |
| bilayer-L0 | OFF | DEVICE | 0.73 | 0.3 | 0.2 | 4616 | 11837 | 36290 | 0.28 | 0.027 | 0.18 | 74% |
| bilayer-L1 | ACTIVE | DEVICE | 0.73 | 0.4 | 0.3 | 4787 | 11926 | 37087 | 0.28 | 0.022 | 0.21 | 71% |
| ladder-L0 | OFF | DEVICE | 2.38 | 0.5 | 0.7 | 9423 | 41357 | 129153 | 0.92 | 0.092 | 0.53 | 75% |
| ladder-L1 | ACTIVE | DEVICE | 2.25 | 0.6 | 0.8 | 9642 | 41534 | 132222 | 0.81 | 0.073 | 0.51 | 75% |
| phiX-L0 | OFF | DEVICE | 1.22 | 0.4 | 0.4 | 7802 | 20797 | 65208 | 0.48 | 0.052 | 0.26 | 76% |
| phiX-L1 | ACTIVE | DEVICE | 1.18 | 0.5 | 0.4 | 7973 | 20886 | 67205 | 0.39 | 0.038 | 0.23 | 77% |
| flux-L0 | OFF | DEVICE | 1.22 | 0.4 | 0.4 | 7835 | 20797 | 63866 | 0.46 | 0.053 | 0.26 | 76% |
| flux-L1 | ACTIVE | DEVICE | 1.11 | 0.5 | 0.4 | 8006 | 20886 | 64663 | 0.38 | 0.040 | 0.23 | 76% |
| nsun4-L0 | OFF | DEVICE | 2.33 | 0.4 | 0.7 | 9398 | 41357 | 130620 | 0.90 | 0.090 | 0.52 | 75% |
| nsun4-L1 | ACTIVE | DEVICE | 2.27 | 0.5 | 0.8 | 9617 | 41534 | 134489 | 0.81 | 0.072 | 0.50 | 76% |
| symmF-L0 | OFF | DEVICE | 1.24 | 0.4 | 0.4 | 7844 | 20797 | 64614 | 0.46 | 0.052 | 0.25 | 77% |
| symmF-L1 | ACTIVE | DEVICE | 1.12 | 0.5 | 0.4 | 8015 | 20886 | 66011 | 0.39 | 0.041 | 0.22 | 77% |
| cbF-L0 | OFF | DEVICE | 2.36 | 0.5 | 0.7 | 9616 | 41357 | 128198 | 0.92 | 0.092 | 0.52 | 75% |
| cbF-L1 | ACTIVE | DEVICE | 2.24 | 0.6 | 0.8 | 9835 | 41534 | 129667 | 0.80 | 0.074 | 0.49 | 75% |
| globdisc-L0 | OFF | DEVICE | 3.84 | 28.0 | 28.0 | 9639 | 41367 | 131124 | 0.98 | 0.111 | 0.58 | 83% |
| globdisc-L1 | ACTIVE | DEVICE | 4.03 | 28.1 | 28.1 | 9858 | 41544 | 134993 | 1.01 | 0.100 | 0.65 | 82% |
| globcont-L0 | OFF | DEVICE | 3.70 | 27.8 | 27.4 | 1301 | 1527 | 90916 | 0.69 | 0.018 | 0.68 | 82% |
| globcont-L1 | ACTIVE | DEVICE | 3.65 | 28.0 | 27.5 | 1520 | 1704 | 94785 | 0.78 | 0.021 | 0.77 | 81% |
| globtau-L0 | OFF | DEVICE | 0.79 | 0.3 | 0.1 | 813 | 557 | 46423 | 0.36 | 0.002 | 0.24 | 73% |
| globtau-L1 | ACTIVE | DEVICE | 0.98 | 0.5 | 0.1 | 1032 | 734 | 50292 | 0.46 | 0.002 | 0.37 | 68% |
| propS0-L0 | OFF | DEVICE | 2.41 | 0.5 | 0.7 | 9598 | 41357 | 130988 | 0.94 | 0.092 | 0.54 | 75% |
| propS0-L1 | ACTIVE | DEVICE | 2.31 | 0.6 | 0.8 | 9817 | 41534 | 134857 | 0.82 | 0.073 | 0.51 | 76% |
| lang-L0 | OFF | DEVICE | 0.08 | 0.3 | 0.2 | 333 | 176 | 1945 | 0.05 | 0.001 | 0.05 | 86% |
| lang-L1 | OFF | HOST | 2.01 | 0.2 | 9.5 | 17 | 28 | 447 | 0.02 | 0.003 | 0.02 | 98% |
| hmc-L0 | OFF | DEVICE | 0.80 | 1.5 | 1.2 | 615 | 471 | 10708 | 0.23 | 0.002 | 0.23 | 75% |
| hmc-L1 | OFF | HOST | 2.71 | 1.2 | 57.7 | 282 | 373 | 8817 | 0.28 | 0.019 | 0.27 | 90% |
| mala-L0 | OFF | DEVICE | 2.70 | 12.8 | 12.6 | 13 | 8 | 18 | 0.01 | 0.005 | 0.01 | 99% |
| mala-L1 | ACTIVE | DEVICE | 4.75 | 12.8 | 12.6 | 13 | 8 | 18 | 0.01 | 0.008 | 0.01 | 100% |


#### 2.1b Production scheme (`auto`, N_delay 64)

| case | tau pass | obs | s/sweep | MB H->D | MB D->H | copies H->D | copies D->H | syncs | sync s | memcpy s | kernel s | GPU idle |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hubp-L0-a | OFF | DEVICE | 0.58 | 96.5 | 92.3 | 3424 | 1120 | 13832 | 0.17 | 0.054 | 0.17 | 69% |
| hubp-L1-a | OFF | DEVICE | 2.88 | 96.5 | 102.8 | 3424 | 1138 | 13850 | 0.21 | 0.059 | 0.20 | 91% |
| kondo-L0-a | OFF | DEVICE | 0.36 | 4.0 | 0.1 | 1901 | 635 | 5434 | 0.24 | 0.003 | 0.26 | 36% |
| kondo-L1-a | OFF | DEVICE | 1.31 | 4.0 | 9.4 | 1901 | 645 | 5441 | 0.25 | 0.007 | 0.28 | 78% |
| tv-L0-a | OFF | HOST | 1.42 | 11.6 | 83.2 | 1032 | 319 | 12162 | 0.66 | 0.033 | 0.76 | 48% |
| tv-L1-a | OFF | HOST | 3.37 | 11.6 | 90.5 | 1032 | 329 | 12169 | 0.71 | 0.036 | 0.80 | 75% |
| sp-L0-a | OFF | HOST | 9.71 | 1.6 | 85.8 | 70018 | 61599 | 380206 | 3.07 | 0.256 | 2.08 | 77% |
| sp-L1-a | OFF | HOST | 13.88 | 1.6 | 93.2 | 70018 | 61609 | 380213 | 3.16 | 0.257 | 2.09 | 83% |
| z2-L0-a | OFF | HOST | 14.89 | 1.4 | 172.0 | 94928 | 82239 | 653150 | 4.95 | 0.360 | 3.59 | 74% |
| z2-L1-a | OFF | HOST | 16.46 | 1.4 | 187.8 | 94928 | 82261 | 653165 | 4.90 | 0.366 | 3.58 | 76% |
| lrc-L0-a | OFF | HOST | 3.03 | 0.4 | 83.2 | 20399 | 20639 | 124663 | 1.03 | 0.102 | 0.62 | 77% |
| lrc-L1-a | OFF | HOST | 4.81 | 0.4 | 90.6 | 20399 | 20649 | 124670 | 1.02 | 0.101 | 0.62 | 85% |


Reading (A30, L = 16):
- Bytes are not the cost for the models with device observables: memcpy time is 0.002-0.09 s per sweep (<= 4 %). The cost is **synchronisation and host logic**:
  GPU idle is 63-86 % in every row, 130k-650k syncs per sweep on the per-vertex paths, 15k-19k even on the Hubbard `auto` path.
- Host observables (tV, Spin_Peierls, Z2_Matter, LRC): 83-188 MB D->H per sweep (G of every flavour at every measured slice, Q1) and the host `Obser`.
  tV `auto`: 1.42 s per sweep (Ltau 0), 83 MB D->H, memcpy only 0.033 s: the host `Obser` and its sync, not the copy, are the cost (GPU idle 48 %).
- Ltau = 1 where the tau pass is host (Kondo, tV, projector, Spin_Peierls, Z2_Matter, LRC): tV auto 1.42 -> 3.37 s (x2.4), Kondo auto 0.36 -> 1.31 (x3.6),
  projector auto 0.58 -> 2.88 (x5.0), against Hubbard auto 0.46 -> 0.63 (x1.4) with the device tau pass.
- Spin_Peierls, Z2_Matter, LRC run the per-vertex path (380k, 653k, 125k syncs per sweep): 9.7, 14.9, 3.0 s per sweep, 6.8x, 10x and 2.1x tV `auto` at Ltau 0.
- Hubbard `std` (2.4 s) is 5x `auto` (0.46 s), `dly32` 1.2 s (21k D->H per sweep), `sub32` 0.35 s: the per-vertex sync is the dominant cost class.
- Global moves (discrete or continuous): 28 MB each way per sweep (stack and G round trip, M1) and +1.4 s over the same run without moves (globdisc 3.8 s, std 2.4 s).
- Langevin, HMC, MALA: Ltau 1 turns off device observables and tau pass: Langevin 0.08 -> 2.0 s (x25, GPU idle 98 %), HMC 0.8 -> 2.7 s; MALA runs wholly on the host
  (`gpu_host_sweep`): 13 copies per sweep, GPU idle 99-100 %, 2.7 s (Ltau 0) and 4.7 s (Ltau 1) for a sweep the device does in <0.1 s (Langevin Ltau 0).
- Info file: tau pass ON for Hubbard (all schemes), phiX, flux, N_SUN 4, Symm off, Checkerboard off, global moves, global tau, Propose_S0, bilayer Hubbard, ladder, MALA(!);
  OFF for projector ("Projector or reconstruction"), Kondo ("device tau observables inactive"), tV, Spin_Peierls, Z2_Matter, LRC ("no device observables"), Langevin, HMC.
- The info file reports ACTIVE for HMC, MALA, global moves and LRC although `GPU_FEATURES.md` lists refusals for some; not investigated here (the run is active,
  the host does the feature, see R6, R7).

### 2.2 Max 1550 (SuperMUC-NG Phase 2), tip ede8f1fa

ifx 2025.3, oneMKL, `GPU=intel`; jobs 569982/3 (builds), 569985 (one process on one tile, 3 threads, NSweep 1 and 3, timers `ALF_GPU_UPROF=1`), 569986
(node, w4t3, 32 walkers, Beta 4, 8 bins). No `unitrace`/`onetrace` on the cluster (and `sycl-trace` not on the PATH): **transfer counts and bytes were not
measured on the Max 1550**; only per-sweep times and node throughput. Raw: `p2_17/max1550/`.

| case (L = 24, Beta 4) | s/sweep, one tile, timers on | node s/sweep per walker | node sweeps/h | CPU node sweeps/h (table, not re-measured) | GPU/CPU node |
|---|---|---|---|---|---|
| Kondo Ltau 0 | 3.61 | 8.91 | 12922 | 4020 | **3.21** |
| Kondo Ltau 1 | 25.94 | 125.28 | 920 | 1692 | **0.54** |
| tV Ltau 0 | 5.90 | 12.32 | 9351 | 17302 | **0.54** |
| tV Ltau 1 | 10.83 | 29.84 | 3860 | 9804 | **0.39** |
| Hubbard grant Ltau 0 | 0.75 (noisy start-up subtraction) | not run | | | |
| Hubbard grant Ltau 1 | 1.95 | not run | | | |
| projector Theta 2 Ltau 0 | 1.05 | not run | | | |

Node GPU utilisation (xpu): Kondo Ltau 0 57 %, Kondo Ltau 1 **6.7 %**, tV Ltau 0 71 %, tV Ltau 1 35 %.
Kondo Ltau 1 per tile: `sequential updates` 1.98 s of 25.9 s per sweep, i.e. **22 s per sweep (86 %) is the host tau pass** (TAU_M, CGR2_2, host Obser_tau, stacks
exported D->H every stab point); tV Ltau 1: 4.2 s updates of 10.8 s, **4.9 s (45 %) host tau pass**. With the Hubbard ratio (Ltau 1 = 1.4-1.6x Ltau 0 with the device
tau pass) Kondo Ltau 1 would be ~5.5 s per sweep (node ~4 x CPU?) and tV Ltau 1 ~8.5 s (node ~0.6 x CPU?): estimates, not measurements.
Update timers (Ltau 0, per sweep, Kondo L = 24): flush GEMMs 0.39, `k_vertices` 1.38, `k_scatter`/`k_gather` 0.11/0.06, 3520 blocks; tV: 0.66/3.14/0.24/0.10, 8080 blocks (P2.13 section 1a.3: with 4 processes per tile gather/scatter/GEMM launches dominate).

### 2.3 Not measured here (and why)

STAB3 and STABLOG (compile options: not built; sizes from the code: 32N^2 per CGR, 128N^2 per CGR2_2); tempering (MPI build, 2 ranks); Max 1550 copy counts and bytes (no tracer);
amd; H100; N_walkers > 1; projector with Ltau 1 on the Max 1550; weight reconstruction (`Calc_Fl`: no stock model run reached it with the GPU path, unclear which does);
time-dependent hopping/coupling (refused by `gpu_supported`: whole run on the CPU path, so nothing to measure on the GPU).

## 3. Ranking: where the time goes (production-relevant cases)

Cost = measured excess seconds per sweep over the same case with the item removed (the same model with Ltau 0 for the tau pass, the Hubbard `auto` path as the lower bound for the
per-vertex paths), A30 L = 16 unless marked Max (L = 24). "Total over cases" = sum over the listed cases of the excess; the relative order is what matters.

| rank | item (IDs) | cases and measured excess per sweep | mechanism |
|---|---|---|---|
| 1 | Host tau pass: TAU_M, CGR2_2, stabilisation, Obser_tau, stack export (R2, Q2, Q3, ST2, ST16, G7, G10) | Kondo Max L24 +22 s (86 % of the sweep, node 0.54 vs 3.21); tV Max +4.9 s (node 0.39); A30: Kondo +0.95, tV +1.95, projector +2.3, Spin_Peierls +4.2, Z2 +1.6, LRC +1.8, Langevin +1.9, HMC +1.9 | no device tau observables outside Hubbard (`gpu_obs_tau_active`) |
| 2 | Per-vertex Metropolis, host ratio, one sync per vertex (U3, U5, U6, L1, L4, L8, L13, U8; R4, R5) | Spin_Peierls 9.7 s, Z2 14.9 s, LRC 3.0 s vs tV auto 1.42 s: 380k-650k syncs per sweep (sync wait 3.1-4.9 s); Hubbard std +1.9 s over auto, dly32 +0.7 s | the vertex-block kernel exists only for Kondo/tV (N_FL = 1, rank <= 2, N <= 4) and the submatrix block mode keeps the O(b + k^2) ratio on the host |
| 3 | Host observables: D->H of G every measured slice + host Obser/Symm (Q1, U2, O8; R3) | tV, SP, Z2, LRC: 83-188 MB per sweep; memcpy 0.03-0.37 s, host Obser + syncs the rest (tV auto: 48 % GPU idle at Ltau 0) | only Hubbard and Kondo call `gpu_obs_setup`; formulas per model |
| 4 | Host feature loops: Global_Updates, HMC/MALA determinants, MALA host sweep, Langevin/HMC steps, tempering exchange (R6, R7, M1-M4, G3-G9) | Global moves +1.4 s and 28 MB each way per sweep; MALA 2.7-4.7 s with GPU idle 99-100 %; Langevin Ltau 0 0.08 s is the device ideal | stack and G round trips plus full host `Compute_Fermion_Det` |
| 5 | Scalar read-backs and syncs per stab point (ST5-ST7, ST6, TA2, TA7, CU1, ON2, HP2) | 15k-19k syncs per sweep on the Hubbard auto path (sync wait 0.17-0.27 s of 0.46-0.63 s, 38-43 %) | 6-7 blocking points per flavour per stab point |
| 6 | Host sort in the pre-pivoted QR (ST3, ST11, TA5, CU2, ON1, HP1) | part of rank 5: 2 D->H + 2 H->D per decompose, 4 per tau stab point; not separated by timers | norms D->H, host insertion sort, ipvt H->D |
| 7 | Block copies of the submatrix block mode (L10-L12, BL1-BL3) | Hubbard sub32: 23 MB H->D and 21 MB D->H per sweep, 3300 + 1000 copies (memcpy 0.01 s: small); `auto` 13/11 MB | per block gather/scatter |
| 8 | Projector host LU of S per CGRP (ST15, Q10) | projector auto Ltau 0: 0.58 s, 96 MB each way per sweep (vs Hubbard 0.46 s without the projector); small | np x np LU on host |
| 9 | STAB3/STABLOG host ZGEQP3 per CGR and per CGR2_2 (ST10, TA4) | not measured; 2 nst nfl x 32N^2 + nst nfl x 128N^2 B per sweep, serial host O(N^3) | build option |
| 10 | Refusals: whole run on the CPU path (R1: `g_t` coupling, type-4 diagonal, N > 8, differing field types, time-dependent hopping, STAB1/2, N_delay < 0) | not measured: the CPU path is 2-8x slower than a GPU node for production sizes | `gpu_supported` |

## 4. Plan of general fixes

Order: mechanisms that remove a class for all models first; every later item is small and its own canvas. "Gain" = expected change of the measured
excess of section 3, "effort" in worker-days for a Sonnet/Opus pair with review, "numerics" says whether results may differ from the CPU path beyond the tolerance rule
(confout byte-identical and observables inside the tolerance of `GPU_TOLERANCE_RULE.md`).

| # | item | one mechanism | removes | models and features covered | gain | effort | numerics |
|---|---|---|---|---|---|---|---|
| G1 | **Generic device observable engine** (equal time) driven by the observable definitions, not per-model formulas: `Predefined_Obs_eq_*` as device kernels `(lattice, imj, orbitals, G, Op_T/Op_V hopping) -> accumulators`; Symm done once; per-model `Obser` stays only for user-defined observables (`ham%Obser` on host after one D->H). Hubbard and Kondo move from their special `gpu_obs_*` code to it | `gpu_obs_setup` gets its observable list from `Obs_eq` (Predefined_Obs_eq_Green/SpinZ/SpinXY/Den/R_Green/...) instead of the model name | R3, Q1, U2, O8 | tV, Spin_Peierls, Z2, LRC, Plain_Vanilla, bilayers, ladders, user models that use Predefined_Obs | rank 3: 83-188 MB per sweep and the host Obser; tV auto Ltau 0 1.42 s -> est. ~0.8 s | 6-8 d (split G1a: list + Green/Den/Spin, G1b: remaining Predefined_Obs_eq_*, G1c: Kondo/Hubbard formulas re-expressed, check bitwise vs old) | rounding only (order of sums) |
| G2 | **Generic device tau pass**: same as G1 for `Obs_tau` (`Predefined_Obs_tau_*`) and lift `gpu_obs_tau_active` gate; tau pass (stacks, TAU_M, CGR2_2) already generic | `gpu_tau_setup` no longer asks `gpu_obs_tau_active`; tau accumulators from the same observable list | R2, Q2, Q3, ST2, G7, rank 1 | Kondo, tV, Spin_Peierls, Z2, LRC, Plain_Vanilla, bilayers; projector and Langevin/HMC/MALA come with G7/G9 | rank 1: Kondo Max L24 -22 s of 26 s per sweep (node 0.54 -> est. ~4 x CPU), tV Max -4.9 s (0.39 -> est. ~0.6), A30 Ltau 1 excess of Kondo, tV, SP, Z2, LRC | 6-8 d after G1 (G2a: gate + Green/Den/Spin tau, G2b: Kondo tau formulas, G2c: validation per model) | rounding only |
| G3 | **Vertex-block kernel for all vertices**: generalise `alf_vxb_body.h` from (Kondo, tV, N_FL = 1, rank <= 2, N <= 4) to the Op_V table: any N_FL (flavour loop in the work-group or one group per flavour), rank up to V_NMAX = 8, N <= 8 (shared-memory budget: the 40-48 site blocks shrink); host-drawn random numbers per slice as already done in `gpu_vxb_pass` | one block kernel replaces STD (U3, U5, U6), delayed (L1, L4, L8) and submatrix-block host ratio (L13) | rank 2, R4, R5 | Spin_Peierls, Z2_Matter, LRC, Plain_Vanilla, Hubbard N_FL = 2 (Mz and SU(2)), type-3/4 fields, bilayers | SP 9.7 s, Z2 14.9 s, LRC 3.0 s per sweep -> est. tV-like 1.5-3 s (3-5x); Hubbard: the 38-43 % sync share of auto | 10-14 d (G3a: N_FL = 2 and rank up to 4 (Hubbard, Z2), G3b: N up to 8, G3c: Spin_Peierls/LRC specials, per-vertex phase and `ham%S0` terms) | same Markov chain if the random numbers are drawn identically (as now); rounding level otherwise |
| G4 | **One status buffer per stab point**: collect testscale, phase, precision, branch flags of CGR/decompose/CGR2_2 in one device array, one D->H per flavour per stab point; the branch of CGR2_2 (TA2) and the NaN/overflow guard decided on the device; device-side pivot sort (bitonic / `thrust::sort_by_key` / oneDPL) so `la_zqrpp` never leaves the device | removes ST3, ST5, ST6, ST7, ST11, TA2, TA5, TA7, CU1, CU2, ON1, HP1 | rank 5, 6 | all models, all backends | 38-43 % of the Hubbard auto sweep is sync wait; expected 20-30 % of the sweep | 4-6 d (G4a: status buffer, G4b: device sort per backend: CUDA, SYCL, HIP) | none (same operations); permutation must equal the host stable sort (ties) |
| G5 | **Device pivoted QR for STAB3/STABLOG and CGR2_2 2N matrices**: use the device pre-pivoted QR with a column-graded fallback, or Householder QR with pivoting kernel; or shifted CholeskyQR3 of the R&D results (section 2 there) | removes ST10, TA4 (32N^2 per CGR, 128N^2 per CGR2_2 plus serial host O(N^3)) | rank 9 | STAB3, STABLOG builds, all models | not measured; largest byte source of those builds | 6-8 d (precision on non-graded columns is the known risk: P2.6 stab, 2x noisier Green) | Green precision must stay inside the tolerance rule |
| G6 | **Device-resident feature loops**: (a) device `Compute_Fermion_Det` from the stab buffers (WRAPUL + QR + det, `storage = Empty` on the device); (b) Global_Updates, HMC and MALA drive it; (c) Langevin/HMC/MALA fields authoritative on the device (`nsigma_d`), proposals and Metropolis on the device or host-drawn noise array per step; (d) tempering exchanges `nsigma` only and recomputes the stacks on the device (one decompose sweep) instead of moving 32N^2 (nst + 2) nfl B each way; (e) MALA and global-tau MALA stop using `gpu_host_sweep` | removes M1 (temper_pre/post), M2-M4, G3, G5, G7-G9, ST17-ST19 | rank 4, R6, R7 | Global_moves, HMC, MALA (sequential and global), Langevin Ltau 1, tempering | Global moves +1.4 s and 28 MB per sweep; MALA 2.7-4.7 s -> ~0.8 s; HMC/Langevin Ltau 1 per G2 | 12-16 d, split: G6a device det, G6b Global_Updates, G6c HMC/MALA, G6d Langevin/MALA sweep on device, G6e tempering exchange | host noise per step keeps the A/B method; device RNG changes the chain (see below) |
| G7 | **Projector on the device**: device LU of the np x np S in `dev_cgrp`, device `udvr` handling for the tau pass (projector Ltau 1 through the generic tau pass) | removes ST15, ST16, Q10, the projector part of R2 | rank 8, rank 1 | projector, all models | projector auto Ltau 1 +2.3 s over Ltau 0; Ltau 0 96 MB per sweep | 4-6 d (G2 first) | rounding |
| G8 | **Lift the `gpu_supported` refusals one by one** through the general vertex path: time-dependent coupling `g_t` (host `g_t` per slice uploaded as a table), type-4 diagonal, operator size > 8 (blocked), differing field types per flavour (per-flavour type table), time-dependent hopping beyond the 2 GB limit (chunked) | R1 | Plain_Vanilla `Adiabatic`, models with type-4, defect runs with time-dependent hopping | not measured (whole run is the CPU path today) | 1-3 d each, 5 items | per case |
| G9 | **Weight reconstruction** (`Calc_Fl` models: Plain_Vanilla, Spin_Peierls): device `GR_reconstruction` and `reconstruction_needed` lifted from G1/G2/G3 gates; first find out which stock model sets it and whether the CPU path really reconstructs | R3 (reconstruction), R4, R2 | Plain_Vanilla, Spin_Peierls | not measured | 3-4 d | rounding |
| G10 | **Per-block cleanup of the submatrix block mode and oneMKL async path**: keep the block state on the device (no gbd D->H / cbuf H->D per block: absorbed by G3 for Hubbard), drop the unreachable non-block paths L2, L3 | L10-L14, BL1-BL4 | Hubbard, Kondo (submatrix) | memcpy only 0.01 s per sweep: low value alone; do inside G3 | small | 1-2 d | none |
| G11 | **Launch reduction without changing algorithms**: CUDA graph / SYCL graph of the per-slice wrap sequences (U9, TA9, WR3), hopping wraps as one fused kernel per slice, `ALF_GPU_HOPD` default for small N | launch count (57-71k API calls per Hubbard sweep) | all models | est. 10-15 % of the Hubbard sweep | 3-5 d, backend by backend | none |

Sequencing for workers: G4 (all models, no model code), G1 -> G2 (the two big Ltau and observable classes), G3 in parallel (touches `alf_vxb_*`, `gpu_vxblock_mod`; P2.15 and P2.16
work in the low-rank files and the walker batching, so G3 must start from the merged low-rank module), then G7, G6a-e, G5, G8-G11. G1/G2 do not touch the update files,
G4 touches `gpu_stab_mod`/`gpu_tau_mod`/`linalg_*`, G6 touches `Global_mod`/`Langevin_HMC_mod`/`qmc_driver_mod`.

Decision for the owner (numerics): device random numbers (counter-based generator in the kernels) would remove the per-pass proposal uploads and make G3 and G6 fully device-resident, but
change the Markov chain, so the A/B test "confout byte-identical to the CPU path" no longer applies; a statistical test (acceptance, energy, `Obser` against the CPU run within error bars)
would replace it. Recommended: first keep host-drawn numbers (one array per slice or per leapfrog step, as `gpu_vxb_pass` does today); the upload is <= 16 Nop B per slice and is not a measured cost.

## 5. Transfers that must stay

- Measurement of user-defined observables: `ham%Obser`/`ObserT` of user models (and any Predefined_Obs the engine of G1/G2 does not cover): one D->H of G (and G(tau) blocks) per measured slice, only for those observables.
- Output: per-bin accumulator download (`gpu_obs_flush`, 16 N Norb^2 nobs B once per bin: O3, O4), the Fourier-transform result (O5, root rank), `Pr_obs`, HDF5/text files, `nsigma%out` and `confout` (once per bin or run), `info`.
- MPI: bin reductions, tempering exchange of `nsigma` and bookkeeping scalars (G6d), parallel-parameter sets.
- One-time setup: first upload of fields and stacks (`gpu_state_setup`, `gpu_stab_put_udv`), restart read; restart write at the end.
- The random numbers of the host-drawn mode (<= 16 Nop B per slice) while the device RNG is not chosen.
- Error paths (`h2_overflow_stop`, NaN guards) and `ALF_GPU_DEBUG` self tests.

## 6. Limits of this report

Counts and bytes are A30 only (nsys, L = 16); the Max 1550 has timings and node throughput but no copy counts (no tracer). The scheme caveat of 2.1 applies to the first table.
Rows marked *unclear* in section 1 were not settled by reading (hybrid host panels inside oneMKL, which models reach `reconstruction_needed`, reachability of L2/L3, whether host
`nsigma%Phi` is current on the device path for `Op_phase`). Nothing in this step changes code or numerics; the only repo changes are this file and `p2_17/`.
