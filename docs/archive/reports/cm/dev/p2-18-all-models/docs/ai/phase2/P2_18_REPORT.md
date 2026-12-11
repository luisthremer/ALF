> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_18_REPORT.md from tag archive/cm/dev/p2-18-all-models, commit 32471ff2ee7a6bd2d28f2a0cf3390f422f3d9f81, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# P2.18 report: device measurements for every model (decision D3.2)

Branch `cm/dev/p2-18-all-models` from `fork/Code-modularity-GPU` ede8f1fa. Design: [P2_18_DESIGN.md](P2_18_DESIGN.md).

## 1. What was built

| Step | Commit | Content |
|---|---|---|
| 1 | 25409482, 5b5ee974 | `gpu_tau_mod`: the device tau pass (TAU_M: propagation, WRAPUR, CGR2_2, precision checks) runs for every model with Ltau = 1. A model without device tau observables is measured through a host bridge (`tau_host_obs`): D->H of GT0, G0T, GTT (G00 only after a CGR2_2) of the computed flavours, then the host code of TAU_M (Hop_mod_Symm, GR/GRT_reconstruction, `ham%OBSERT`). Calc_Fl is covered this way. A device sync comes before the copy (cuBLAS stream). |
| 2 | ce0cdb83 | `obs_dev_mod` (every build, no GPU code): a model describes its measurements: predefined correlations per Obs_eq / Obs_tau entry; scalars and local observables as sparse Wick terms `const + sum c E1 [E2]` with E = GRC or GR. `gpu_obs_mod` reads that description: one Wick-term kernel (a team per target, CSR, accumulated on the device, flushed per bin) and the existing correlation kernels selected per registration. Hubbard and Kondo moved onto it; the hand-written Hubbard/Kondo selection and scalar kernels are gone. |
| 3 | 27cc41a9 | Orbital subsets per registration (Kondo `Green_tau` on the c orbitals), bond kinds dimer (equal time and tau) and cotunneling (tau), G-free remainders (`obs_dev_obsert`, `tau_rest`). tV, LRC, Spin_Peierls and Kondo tau described. |
| manager re-check 2 | 1221e65c | `gpu_temper_post` and the walker load (nsigma_d after tempering / exchange / Global_Updates, and with N_walkers > 1) through the helpers, `inject_fault` too (`gpu_h2d_r`); CI job `check_target_update` (`testsuite/check_target_update.py`) for the whole pattern |
| manager re-check | ebd10c77 (dev 67e5029e) | the remaining copies of the same pattern (gpu_stab_get_st, backward gpu_stab_exchange, udw_D diagonal, dl_state self-test, nsigma_d H->D in gpu_langevin_mod and qmc_setup_mod, G_d in 53-gpu-obs) through the helpers; registry released when the GPU path is inactive; nits |
| manager review | 9f24d671 | G14 class closed in both directions (`gpu_h2d` / `gpu_d2h` / `gpu_d2h_r` at every listed copy), registry bounded by OD_MAXC and released after the device copy, Spin_Peierls describes itself only for Norb = 1 and Invlist(I,1) = I, no description work on the CPU path, 53-gpu-obs control 3 (stale device G), e2e `fault-obs-sp-noobs` (negative control of the NOOBS comparison). |
| review | 1ae790cf, 7cb70415 | numerics-reviewer fixes (device FT hook had been reset: every tau FT ran on the host; FT sync; no registry on the CPU path; bond-table checks; e2e: bridge faults, FT call count, bridge counters, NOOBS file scale only for bond files). A30: D->H of the bridge through explicit-shape dummies (KNOWN_ISSUES G14), Wick terms summed in a fixed order (bit-identical scalars from run to run within one build; the correlation kernels still use OpenMP reductions). |

Canvas `cm/feat/p2-18-all-models-v2` (manager's choice: new branch, the old `cm/feat/p2-18-all-models` untouched): 5c2292cf step 1
with the explicit-shape copies, a462d283 step 2 with the models and the 53-gpu-obs unit test, ba35dc79 e2e, d772f8bb docs, then the
re-check fix (code commit of 67e5029e) and this docs update; its tree equals `cm/dev/p2-18-all-models`.

A model needs no GPU code: `Obs_dev_describe` in its submodule (the same expressions as its `Obser`), `If (obs_dev_obser(...)) Return` in `Obser`.
GPU=none: `obs_dev_obser` is always `.false.`, so the host path is unchanged.

## 2. Coverage

| Model | Equal-time obs | Tau pass | Tau obs | Host-only part and reason |
|---|---|---|---|---|
| Hubbard (N_FL 1/2, h0, bilayer U2, Symm) | device | device | device | none |
| Kondo | device (incl. c-f dimer) | device | device (c-orbital Green, SpinSUN, Den, cotunneling, dimer) | none |
| tV | device (Pot from Op_V) | device | device | none |
| LRC | device (Pot from LRC_V_int) | device | device | none |
| Spin_Peierls | device (Pot, Part, SpinSUN, bond dimer) | device | device (SpinSUN, dimer) | phonon observables (Obs_scal(3), Obs_eq(2), Obs_tau(2)): fields only, no G, run on the host after the device part |
| Z2_Matter (G15) | host | device | host bridge | its observables multiply G with the Z2 fields of the slice (Isigma, star_sigma_x, tau_x), with powers N_SUN; and the model runs with Calc_Fl (reconstruction is model code) |
| Hubbard_Plain_Vanilla (G15) | host | device | host bridge | hand-coded correlations with conventions of its own (no SpinZ/SpinT background, tau Green not divided by N_FL) and normally Calc_Fl |
| any model with Calc_Fl (G15) | host (GR_reconstruction is model code) | device | host bridge | reconstruction needs the host G |
| Projector (G16) | device for Hubbard etc. | host Tau_p | host | Tau_p is a separate pass |
| Langevin / HMC / global MALA, Ltau = 1 (G17) | host | host | host | TAU_M calls Wrap_Forces and Obser on host copies |

## 3. Tests

| Check | Where | Result |
|---|---|---|
| `gpu_e2e.py`, all cases (GPU path vs `ALF_GPU_DISABLE=1`, tolerance rule, NOOBS, HOSTFT, faults) | GPU=host, Mac (gfortran) | PASSED (7cb70415, 9f24d671, 67e5029e) |
| same | A30, nvfortran 26.11, GPU=nvidia MPI text build | 9f24d671: 120 OK, 1 FAILED `sp12-precision` = KNOWN_ISSUES G12 (pre-existing, identical on the base); 7cb70415 (run s4): 117 OK, the same single failure |
| GPU ctests (`ctest -R gpu- -E gpu-state-e2e`): incl. `gpu-tau-selftest-*` (ALF_GPU_SELFTEST=4) and `gpu-obs-control-stale-g` | A30 | 9f24d671: 59/59 passed |
| full ctest | Mac, GPU=host | 9f24d671: 179/179; 67e5029e: 179/179 |
| Langevin set (`docs/ai/phase2/p26_runs/cases_langevin.py`, incl. Ltau = 1: stack exports) and `cases_p26.py` | Mac, GPU=host | 67e5029e: all OK |
| sync question of the review: `la_device_sync` before the bridge copies removed, explicit-shape copies kept | A30, e2e subset mz-standard, su2-standard, su2-symm-F, z2-ltau1 and the three bridge tau faults | PASSED: the stale host copies came from G14 (target update of use-associated arrays), not from a missing sync (cuBLAS runs on the synchronous OpenMP stream, linalg_cuda_mod). The sync stays (harmless) |
| same | Max 1550, GPU=intel, text build | 7cb70415: PASSED (all cases in 3 jobs); 9f24d671: subset okd/NOOBS/pv/mz/su2-standard/fault-obs PASSED (job 570192) |
| GPU=none bitwise vs ede8f1fa (the base; a1f9fd59 adds docs only, same code), checked on the trees of 27cc41a9, 7cb70415 and 67e5029e | Mac, Start runs of Hubbard, Hubbard SU(2)+h0, Kondo, tV, LRC, Spin_Peierls, Z2_Matter, Plain_Vanilla, Ltau = 1 | every output file and the info files (incl. Precision lines) identical |
| canvas commits build | Mac, GPU=host (all three), GPU=none (step 1) | OK |
| numerics-reviewer | ede8f1fa..27cc41a9 | changes required: 2 must-fix (FT hook, FT sync), 2 should-fix, e2e 2 must-fix + 1 should-fix: all done in 1ae790cf; descriptions of all five models, counting rule and bridge order verified |
| A30 after the re-check fix | nvfortran 26.11 | ebd10c77: GPU ctests 59/59; Langevin set (cases_langevin.py, Ltau 0/1) 10 OK; full e2e 120 OK, 1 FAILED `sp12-precision` (G12) |
| A30 after re-check 2 | nvfortran 26.11 | 1221e65c: GPU ctests 59/59; walker gate (N_walkers = 4 vs separate runs, 9 scenarios) OK; tempering set (2 ranks, Tempering build) 14/14 as expected, incl. the negative controls tp-neg-temper and tp-z2-nodet-neg; e2e subset (okd, NOOBS, faults, pv, z2) PASSED |
| G14 pattern check | `testsuite/check_target_update.py` | 1221e65c: 0 sites; base a1f9fd59: 34 sites (all fixed in P2.18) |
| CI | -v2 | ba35dc79: 47083901274, 43/43 (after a runner rerun); ebd10c77: 47088929421, 43/43 |
| CI (old canvas) | canvas ea125de8 / 4b3dffc8 | 46923015573: failed (53-gpu-obs still used gpu_obs_setup); 46928446861 on 4b3dffc8: 42 jobs passed, 1 docker pull failure, rerun green |

New e2e cases: `tV-ltau1`, `tV-ltau1-symm-F`, `z2-ltau1`, okd cases `kondo-ltau1-okd`, `tV-ltau1-okd`, `sp-okd`, `lrc-okd` (each with a NOOBS run: device vs host observables on the same chain), `lrc-ltau0`, faults `fault-obs-tV`, `fault-obs-sp`, `fault-tau-prop-kondo`, `fault-tau-prop-z2`, `fault-tau-prop-tV` / `fault-tau-blocks-sp` through the bridge (NOOBS). All faults rejected by the rule.

Found on the A30 (not visible on GPU=host, where host and device memory are the same): (1) a sync before the bridge copies (5b5ee974) was added first, but the experiment above shows it was not the cause; (2) G14: `target update` of the use-associated tau matrices did not reach the device copy, fixed by explicit-shape dummies; (3) the team reduction of the Wick terms was not bit-reproducible run to run (byte checks auto vs explicit), fixed by a fixed summation order (the scalars only; the correlation kernels still use OpenMP reductions).

Not run: H100, MI210 (GPU=amd: the Wick-term kernel replaces the HIP `hk_scalars` call; `hk_corr` is kept for identity orbital tables), MPI ctest locally (CI).

## 4. Speed: GPU node vs CPU node, SuperMUC-NG Phase 2

sng2 harness of P2.13: GPU node = 4x Max 1550, w4t3 (4 processes x 3 threads per tile), 32 walkers; beta 4, Dtau 0.1, 8 bins
(7 timed), L = 24, Sequential_scheme auto, one run each (statistical error of sweeps/h 0.4-3 %). Base = ede8f1fa (includes P2.11
and P2.13), head = 7cb70415, same binaries settings, same chain (Precision Green max identical base/head). CPU node (2x Xeon 8480,
best layout): Kondo and tV from `docs/benchmarks/sng2/README.md`; Spin_Peierls measured here (head CPU build, 112 ranks x 1 thread,
35.24 s/sweep; 28 x 4 threads gave 5003 sweeps/h).

| Model, Ltau | GPU s/sweep/walker base | head | GPU node sweeps/h base | head | CPU node sweeps/h | GPU/CPU node base | **head** |
|---|---|---|---|---|---|---|---|
| Kondo, 0 | 8.90 | 8.99 | 12941 | 12814 | 4020 | 3.22 | **3.19** |
| Kondo, 1 | 125.07 | 16.27 | 921 | 7079 | 1692 | 0.54 | **4.18** |
| tV, 0 | 12.42 | 7.48 | 9272 | 15401 | 17302 | 0.54 | **0.89** |
| tV, 1 | 29.84 | 9.61 | 3860 | 11989 | 9804 | 0.39 | **1.22** |
| Spin_Peierls, 1 | 104.46 | 66.94 | 1103 | 1721 | 11441 | 0.096 | **0.15** |

Head info files: equal-time observables DEVICE (general layer, SYCL correlation kernel), with Ltau = 1 "GPU tau observables: DEVICE"
and the tau pass ACTIVE with observables on the device. Kondo Ltau = 1 gains 7.7x (the host TAU_M is gone), tV 3.1x (Ltau 1) and
1.7x (Ltau 0, equal-time observables), Spin_Peierls 1.6x. Kondo Ltau = 0 already had device observables (P2.11): unchanged.

Hubbard (grant set, L = 24, N_delay 64, submatrix), the hand-written device observables replaced by the general layer, base
ede8f1fa vs 9f24d671, same harness (jobs 570169/570190 base, 570189/570191 candidate):

| Ltau | GPU s/sweep/walker base | 9f24d671 | GPU node sweeps/h base | 9f24d671 | CPU node sweeps/h | GPU/CPU node base | 9f24d671 |
|---|---|---|---|---|---|---|---|
| 0 | 2.906 | 2.960 | 39637 | 38918 | 18311 | 2.16 | 2.13 |
| 1 | 6.816 | 6.909 | 16902 | 16674 | 7311 | 2.31 | 2.28 |

-1.8 % / -1.4 %, within the node-to-node spread of the test partition (single runs on different nodes, run error 0.6-0.7 %):
no regression. Max 1550 e2e subset (okd, NOOBS, pv, mz/su2-standard, fault-obs) on 9f24d671: PASSED (job 570192).
The Kondo / tV / Spin_Peierls numbers above are from 7cb70415; 9f24d671 changes only host/device copy routines and the registry
lifetime, not the device kernels.

D5 exceptions (measured slower than a CPU node): tV Ltau = 0 at L = 24 (0.89x; the rest is the update path, P2.13 territory) and
Spin_Peierls (0.15x; its time is in the type-4 vertex updates, not in the measurements): KNOWN_ISSUES G18, G19, cards requested.
Not measured: L other than 24, Hubbard (device observables before; the general layer replaces the hand-written kernels, the
e2e checks results; a Hubbard speed check is still open), LRC, A30 throughput.

