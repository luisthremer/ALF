# P2.18 report: device measurements for every model (decision D3.2)

Branch `cm/dev/p2-18-all-models` from `fork/Code-modularity-GPU` ede8f1fa. Design: [P2_18_DESIGN.md](P2_18_DESIGN.md).

## 1. What was built

| Step | Commit | Content |
|---|---|---|
| 1 | 25409482, 5b5ee974 | `gpu_tau_mod`: the device tau pass (TAU_M: propagation, WRAPUR, CGR2_2, precision checks) runs for every model with Ltau = 1. A model without device tau observables is measured through a host bridge (`tau_host_obs`): D->H of GT0, G0T, GTT (G00 only after a CGR2_2) of the computed flavours, then the host code of TAU_M (Hop_mod_Symm, GR/GRT_reconstruction, `ham%OBSERT`). Calc_Fl is covered this way. A device sync comes before the copy (cuBLAS stream). |
| 2 | ce0cdb83 | `obs_dev_mod` (every build, no GPU code): a model describes its measurements: predefined correlations per Obs_eq / Obs_tau entry; scalars and local observables as sparse Wick terms `const + sum c E1 [E2]` with E = GRC or GR. `gpu_obs_mod` reads that description: one Wick-term kernel (a team per target, CSR, accumulated on the device, flushed per bin) and the existing correlation kernels selected per registration. Hubbard and Kondo moved onto it; the hand-written Hubbard/Kondo selection and scalar kernels are gone. |
| 3 | 27cc41a9 | Orbital subsets per registration (Kondo `Green_tau` on the c orbitals), bond kinds dimer (equal time and tau) and cotunneling (tau), G-free remainders (`obs_dev_obsert`, `tau_rest`). tV, LRC, Spin_Peierls and Kondo tau described. |
| review | 1ae790cf, 7cb70415 | numerics-reviewer fixes (device FT hook had been reset: every tau FT ran on the host; FT sync; no registry on the CPU path; bond-table checks; e2e: bridge faults, FT call count, bridge counters, NOOBS file scale only for bond files). A30: D->H of the bridge through explicit-shape dummies (KNOWN_ISSUES G14), Wick terms summed in a fixed order (bit-identical runs). |

Canvas `cm/feat/p2-18-all-models`: 49104384 (step 1), 4d5efd4a (step 2 and the models), ea125de8 (e2e), then the docs commit.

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
| `gpu_e2e.py`, all cases (GPU path vs `ALF_GPU_DISABLE=1`, tolerance rule, NOOBS, HOSTFT, faults) | GPU=host, Mac (gfortran) | PASSED (7cb70415) |
| same | A30, nvfortran 26.11, GPU=nvidia MPI text build | 117 OK, 1 FAILED: `sp12-precision` = KNOWN_ISSUES G12 (pre-existing, identical on the base) (7cb70415, run s4) |
| same | Max 1550, GPU=intel, text build of 7cb70415 | PASSED (all cases in 3 jobs: `^(mz\|su2)`, `^(proj\|pv\|sp)`, the rest) |
| GPU=none bitwise vs ede8f1fa | Mac, Start runs of Hubbard, Hubbard SU(2)+h0, Kondo, tV, LRC, Spin_Peierls, Z2_Matter, Plain_Vanilla, Ltau = 1 | every output file and the info files (incl. Precision lines) identical |
| canvas commits build | Mac, GPU=host (all three), GPU=none (step 1) | OK |
| numerics-reviewer | ede8f1fa..27cc41a9 | changes required: 2 must-fix (FT hook, FT sync), 2 should-fix, e2e 2 must-fix + 1 should-fix: all done in 1ae790cf; descriptions of all five models, counting rule and bridge order verified |
| CI | canvas ea125de8 | run 46923015573 (see message) |

New e2e cases: `tV-ltau1`, `tV-ltau1-symm-F`, `z2-ltau1`, okd cases `kondo-ltau1-okd`, `tV-ltau1-okd`, `sp-okd`, `lrc-okd` (each with a NOOBS run: device vs host observables on the same chain), `lrc-ltau0`, faults `fault-obs-tV`, `fault-obs-sp`, `fault-tau-prop-kondo`, `fault-tau-prop-z2`, `fault-tau-prop-tV` / `fault-tau-blocks-sp` through the bridge (NOOBS). All faults rejected by the rule.

Found on the A30 (not visible on GPU=host, where host and device memory are the same): (1) the bridge needs a sync after the cuBLAS work (5b5ee974); (2) G14: `target update` of the use-associated tau matrices did not reach the device copy, fixed by explicit-shape dummies; (3) the team reduction of the Wick terms was not bit-reproducible run to run (byte checks auto vs explicit), fixed by a fixed summation order.

Not run: H100, MI210 (GPU=amd: the Wick-term kernel replaces the HIP `hk_scalars` call; `hk_corr` is kept for identity orbital tables), MPI ctest locally (CI), the tau self-test on the A30 after the G14 fix.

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

D5 exceptions (measured slower than a CPU node): tV Ltau = 0 at L = 24 (0.89x; the rest is the update path, P2.13 territory) and
Spin_Peierls (0.15x; its time is in the type-4 vertex updates, not in the measurements): KNOWN_ISSUES G18, G19, cards requested.
Not measured: L other than 24, Hubbard (device observables before; the general layer replaces the hand-written kernels, the
e2e checks results; a Hubbard speed check is still open), LRC, A30 throughput.

