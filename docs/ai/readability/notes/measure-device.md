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

## Formulas that stay on the host (listed as the ticket asks)
| Model | Formula (helper) | Effect | Synchronisation point |
|---|---|---|---|
| Kondo | dimer and cotunnelling, time displaced (`Predefined_Obs_tau_Dimer_measure`, `_tau_Cotunneling_measure`) | equal time on the device, tau-resolved on the host | tau pass: host `TAU_M` (the device tau pass is off: "device tau observables inactive") |
| Spin_Peierls | dimer, time displaced (`Predefined_Obs_tau_Dimer_measure`) | as Kondo | as Kondo |
| Spin_Peierls | phonon observables (fields only, no G) | stay inline in `Obser`/`ObserT` (no G read, run on the host in every mode) | none needed |
| Hubbard_Plain_Vanilla | Green/spin/density in one pass (`Predefined_Obs_{eq,tau}_SpinDen_measure`), and Calc_Fl reconstruction | whole model on the host | 'G, after the device update' |
| Z2_Matter | site parity sum and correlation, Green with site signs (`Predefined_Obs_parity_sum`, `_eq_parity_measure`, `_eq_Green_sign_measure`) | whole model on the host | 'G, after the device update' |
| any | Langevin / HMC / global MALA with Ltau = 1 | measurements in the host `Tau_m` | as before (#29) |
| Kondo, Spin_Peierls on GPU=amd | dimer, equal time (`Predefined_Obs_eq_Dimer_measure`): the device step aborts on the MI210 (KNOWN_ISSUES T28-1) | whole model on the host (reason 'dimer correlation on GPU=amd (KNOWN_ISSUES T28-1)') | 'G, after the device update' (`gpu_g_host`) |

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
- `53-gpu-obs`: S3 through the slot (Hubbard x7, Kondo, tV, LRC, Spin_Peierls), control 1 (G + 1e-6), fault obs.
