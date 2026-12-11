> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_18_DESIGN.md from tag archive/cm/dev/p2-18-all-models, commit 32471ff2ee7a6bd2d28f2a0cf3390f422f3d9f81, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# P2.18 design: device measurements for every model (decision D3.2, 2 Dec 2026)

Goal: equal-time and time-displaced measurements of every model on the device through general mechanisms; the host gets data
only for user-defined observables and output. Baseline: `fork/Code-modularity-GPU` ede8f1fa.

## State at the start

| Part | Where today | Gate |
|---|---|---|
| equal-time obs, Hubbard / Kondo | device, hand-written kernels (`gpu_obs_mod`, kinds 1..5) | `gpu_obs_setup` from `Alloc_obs` |
| equal-time obs, all other models | host `Obser` after a D->H of G at every measured slice (`qmc_sweep_mod`) | - |
| tau pass (TAU_M: propagation, CGR2_2, precision) | device only if the model has device tau observables | `gpu_tau_setup`: `gpu_obs_tau_active()` |
| tau observables | device for Hubbard (`gpu_obs_tau_measure`), else host `ObserT` inside the host TAU_M | |
| Projector `Tau_p`, Langevin/HMC/MALA, Calc_Fl reconstruction | host | `gpu_tau_setup`, `gpu_obs_setup` |

## Step 1: device tau pass for every model (decoupled from the device tau observables)

`gpu_tau_setup` no longer asks for `gpu_obs_tau_active()`. `gpu_tau_pass` measures each slice either on the device
(`gpu_obs_tau_measure`, as before) or, when the model has no device tau observables, through a host bridge (`tau_host_obs`):

- D->H of GT0, G0T, GTT of the slice for the computed flavours (`Calc_Fl_map`), G00 only after a CGR2_2 changed it
  (`g00_same` flag of the pass: 3 instead of 4 matrices per slice);
- then exactly the host code of TAU_M: `Hop_mod_Symm` with the same time arguments (`(nt)` at NT = 0, `(0)`, `(nt1)`,
  `(Ltrot,nt1)`, `(nt1,Ltrot)` in the loop), `GR_reconstruction` / `GRT_reconstruction` for the flavours not computed, `ham%OBSERT`.

So the arithmetic of the observables is the host one; only the propagation / CGR2_2 / precision moves to the device (as for
Hubbard since step 1e). Calc_Fl (reconstruction) becomes possible in the device pass because the reconstruction runs on the host
copies. Still refused (info line "OFF, reason: ..."): Projector (Tau_p is a different pass, own step), Langevin/HMC with Ltau = 1
(TAU_M calls `Wrap_Forces` and `Obser(GTT)` there; the driver measures on host copies), STAB1/2 (refused by `dev_cgr22` already).

## Step 2: a general device measurement layer

Problem with the hand-written kernels: every model needs its own kinds and its own setup call. The general form:

1. **Correlations** (`Obs_Latt` / `Obs_Latt0`): every predefined correlation of `Predefined_Obs` is, per pair of sites (I, J) and
   orbitals, a fixed Wick contraction of G (equal time) or of GT0/G0T/G00/GTT (tau). One gather kernel family keyed by the kind
   (Green, SpinSUN, SpinMz (three outputs), Den, dimer, ...), the lattice tables (`imj` partner table, `Invlist`) and N_SUN / N_FL,
   exactly as the existing `k_corr` / `k_tcorr` (they are already lattice-generic; only their *selection* was Hubbard-specific).
2. **Scalars** (`Obs_scal`): a sparse **Wick term list** evaluated by one reduction kernel:
   - one-body terms `c * GRC(i,j,f)` (kinetic energy from the hopping matrix: generated from `Hopping_Matrix` as now; density);
   - two-body terms `c * (GRC(i,j,f) GRC(k,l,f') + delta_{ff'} GRC(i,l,f) GR(j,k,f))` (interaction energies from the model's
     `Op_V`/`Op_T`, Hubbard U terms, Kondo J, tV V);
   - a constant and an `N_SUN` factor per scalar, and the "sum of other scalars" (Ener = Kin + Pot) as a linear combination.
3. **Registration** in `Alloc_obs`: the model says which predefined observable fills which `Obs_eq` / `Obs_tau` / `Obs_scal` entry
   (`obs_dev_mod`, compiled in every build, no `#ifdef` in the model; a no-op on GPU=none). `Obser` / `ObserT` start with one line
   `If (Obs_dev_measure(...)) Return` (resp. `Obs_dev_measure_tau`): true when the device measured every registered part and the
   model has no user-defined remainder. A model with a user-defined remainder keeps its host code for that remainder; the registered
   parts are skipped on the host.
4. Hubbard and Kondo move to this registration; their hand-written selection (`o_kind`, Kondo scalars) is removed; the kernels stay.

Order of work: step 1 (smallest, largest win for tV/Kondo/SP/Z2 tau), then step 2 for the correlations + scalars, then step 3:
coverage of each model, e2e cases with Ltau = 1 for every model, the remaining host-only parts listed in `P2_18_REPORT.md`.

Checks: `gpu_e2e.py` (GPU path vs `ALF_GPU_DISABLE=1`, tolerance rule), negative controls (`ALF_GPU_FAULT=obs`,
`ALF_GPU_FAULT_TAU=prop|blocks`) also on a non-Hubbard model, GPU=none bitwise unchanged.
