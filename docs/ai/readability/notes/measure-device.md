# Slot measure, device variant (ticket #28, branch cm/dev/readability-28) - notes for #30 and later

## Mechanism
- Models write every formula of `Obser` / `ObserT` that reads G as a call of a `Predefined_Obs` helper
  (`Prog/model/predefined_obs/`, README there). One definition per formula; the host result is the helper's.
- `Predefined_Obs_device` (`Predefined_Obs_Device_mod.F90`) has three modes: HOST (default: the helpers compute),
  RECORD (a dry `ham%Obser` / `ham%ObserT` writes the plan: one step per helper call with its index tables, Wick terms
  and target observable), RUN (the helpers hand their step to the engine installed by `Obs_dev_install`). It knows no
  device and no model.
- A model opts in with `Predefined_Obs_set_helpers_only()` in `Alloc_obs` (all seven in-tree models; the template does
  not, so an external model stays on the host until its author opts in). A formula without a helper is wrapped in
  `Predefined_Obs_host_formula('name')`: the plan then has a HOST step and the model is measured on the host.
- `Prog/gpu/gpu_measure_mod.F90` (was `gpu_obs_mod`) offers `openmp_offload` to the slot (first on-device variant =
  default in GPU builds). `gpu_measure_setup` (end of `Setup_gpu`) records both plans (host observables snapshot and
  restored), checks every step has a kernel, builds the device tables and writes the info line
  `GPU observables (step 1e): DEVICE (... plan of n helper calls)` or `HOST, reason: ...`.
- Callers: sweep and Langevin pass `G_d` (after `gpu_measure_g_dev(GR)`, point 'G, before the measurement' for stale
  flavours) when `gpu_measure_eq_dev()`, else `walker%GR` after `gpu_g_host` (point 'G, after the device update').
  The tau pass passes `GT0_d, G0T_d, G00_d, GTT_d` when `gpu_measure_tau_dev()`. The variant checks the address: any
  other array goes to the host variant. Accumulators go to the host at 'observables, end of bin' and
  'tau observables, end of bin' (hook `Device_obs_flush`).
- `measure = "host"` in the acceleration file keeps the GPU path and measures on the host (reason `measure = host`).

## Formulas that stay on the host
Since the coverage ticket (branch cm/dev/coverage-obs) every supported model measures equal time and Ltau = 1 on the
device under sequential updates (ctest `gpu-obs-cover-<model>`, one per model of Prog/Hamiltonians.list, fails
otherwise). Left on the host:
| Model | Formula (helper) | Effect | Synchronisation point |
|---|---|---|---|
| Spin_Peierls | phonon observables (fields only, no G) | stay inline in `Obser`/`ObserT` (no G read, run on the host in every mode) | none needed |
| any | Langevin / HMC / global MALA with Ltau = 1 | measurements in the host `Tau_m` (GTT is propagated by the forces inside the tau pass; a device form needs the forces slot inside the tau pass, not a formula) | as before (#29) |
| Kondo, Spin_Peierls on GPU=amd | dimer, equal time and tau (`Predefined_Obs_eq_Dimer_measure`, `_tau_Dimer_measure`, `_tau_Cotunneling_measure`): the device step aborts on the MI210 (KNOWN_ISSUES T28-1) | whole model on the host (reason 'dimer correlation on GPU=amd (KNOWN_ISSUES T28-1)') | 'G, after the device update' (`gpu_g_host`) |
| any | dimer and cotunneling with N_FL /= 1 or N_SUN /= 2 (e.g. Spin_Peierls with N_FL = 2) | the device forms are the N_FL = 1, N_SUN = 2 polynomials; other cases are measured on the host with the reason in the info line | 'G, after the device update' |

Device forms added by the coverage ticket:
- `Predefined_Obs_{eq,tau}_SpinDen_measure` (Plain_Vanilla): the predefined Green (tau: scale N_FL, the host sums the
  flavours without 1/N_FL), SpinMz without background (`latt0 = .false.`) and Den correlations.
- `Predefined_Obs_parity_sum`, `_eq_parity_measure`, `_eq_Green_sign_measure` (Z2_Matter): steps WSUM / WCORR with the
  field weights of the slice uploaded per measurement (named point 'field weights of the measurement', N or N^2 + N reals).
- `Predefined_Obs_tau_Dimer_measure`, `_tau_Cotunneling_measure` (Kondo, Spin_Peierls): step TBOND; the device tau pass
  is on for these models now.
- Calc_Fl: `Predefined_Obs_reconstruct`, `_reconstruct_tau` (Plain_Vanilla's GR/GRT_reconstruction call them): steps
  RECON / TRECON; the plans record the reconstruction before Obser / ObserT (the order of measure_mod), and the device
  tau pass runs with Calc_Fl. A model whose reconstruction does not use the helpers is measured on the host
  ('Calc_Fl reconstruction outside the Predefined_Obs helpers').

Plan rules added in the review of #38 (host variant with the reason in the info line, or a stop at run time):
- Weighted correlations (parity, site signs) only in the equal-time plan; weight arrays exactly N x N + N or N.
- Recording probes `Obser` / `ObserT` twice on two different G (GRC is formed in RECORD mode): observables that differ
  were computed from G outside the helpers ('a formula of Obser reads G outside the Predefined_Obs helpers'). A
  reconstruction that writes G in RECORD mode used a loop of its own and is refused.
- RUN stops on a weight count other than the recorded one and on a sign table X other than the recorded one (X must be
  constant over the run). What the checks cannot see: KNOWN_ISSUES T38-5.

## Figures (2026-12-05/06)
- Host S1 of the model conversions (strict flags): 31 cases byte-identical. Production flags: Hubbard, tV, Z2, LRC
  byte-identical; Kondo 2e-28 (Dimer imaginary parts), Spin_Peierls <= 8.9e-16, PV <= 3.6e-15, LRC Langevin <= 3.7e-16;
  accept/reject identical (confout byte-identical in every case).
- GPU=host, device against host variant: 53-gpu-obs (S3, random G) <= 3.9e-15 in all 11 cases; gpu_e2e NOOBS <= 4.3e-14.
  Runs ref efcf0ecc vs new: Hubbard 0 to 4.4e-16, Kondo <= 6.7e-16, tV <= 4.5e-15, LRC <= 4.2e-14, Spin_Peierls
  3.4e-13 (Dimer_eq Fourier entries; the host result's own imaginary parts are 1e-12 there).
- Bytes per sweep (replay record): Hubbard/Kondo +0.1 % (plan tables, uploaded once at the first measurement),
  tV -34 %, Spin_Peierls -31 %, LRC Langevin -86 % (no G copy to the host per measurement).

## Checks
- `testsuite/Build.tests/check_gpu_model_free.py` (CI and ctest `gpu-model-free`): no model name, model module,
  `ham_*` parameter or observable index literal in `Prog/gpu/` and `Libraries/accelerate/`. One allow entry:
  `gpu_vxblock_mod` admits Kondo and tV by name, owner #23.
- `53-gpu-obs`: S3 through the slot (Hubbard x7, Kondo, tV, LRC, Spin_Peierls, Plain_Vanilla x4, Z2_Matter), control 1
  (G + 1e-6), fault obs; mode `plan <rule>` (wcorr-tau, weights-parity, weights-gsign); mode `cover <model>`.
