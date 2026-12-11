> Archived copy (#200, 2026-12-11) of docs/ai/phase2/ADAPTIVE_NWRAP_RD.md from tag archive/production-QCF-pinning-adaptnwrap, commit ebf5635170afc216539e5ebea4da31ea0c6b105b, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# Adaptive Nwrap (R&D) — two-point control of the stabilisation interval

Branch `production-QCF-pinning-adaptnwrap` (from `production-QCF-pinning-RD` 59a71e84). Owner's idea (2026-12-01):
Nwrap is not fixed but follows the Precision Green (PG = max |G_wrapped − G_new| at a stabilisation) like a thermostat,
a bang-bang controller with hysteresis (Schmitt trigger). Physics unchanged: weight, update rule, fields, random numbers
untouched; only where the sweep stabilises changes.

## 1. How Nwrap enters the code

| Where | What |
|---|---|
| `qmc_walker_mod::Walker_layout` | `Stab_nt(0:NSTM)` = 0, Nwrap, 2 Nwrap, …, Ltrot, built once per walker |
| `qmc_walker_mod::Walker_alloc` | host stacks `udvst(NSTM, N_FL_eff)` |
| `gpu_state_mod` | device stacks `udv_U/V/D(Ndim,Ndim,NSTM,N_FL_eff)` (`g_NSTM`) |
| `gpu_stab_mod` | `s_nstm`, `s_nt` copy of the layout; det flags `st_det_ok(NSTM,·)`; per-walker save `wk_sd` |
| `qmc_sweep_mod` | `Sweep_up` stabilises at `Stab_nt(NST)` reading the left stack, writing the right one; `Sweep_down` the reverse |
| `Global_mod`, `Langevin_HMC_mod`, `tau_m`/`tau_p`, `gpu_tau_mod` | take NSTM from `size(udvst,1)` / `size(Stab_nt)` / `get_Nwrap()` |

The up sweep can only stabilise where the previous down sweep stored a left propagation, and vice versa. So the layout
can change only between sweeps, and a change needs the left stack rebuilt from the fields (one WRAPUL + decompose pass
over Ltrot slices, no updates, no CGR).

## 2. Design (simplest that works)

- **Allocation once**: with `Nwrap_adapt = .T.` the stacks (host and device) are allocated for `Nwrap_min`
  (`Nwrap_adapt_layout_nwrap()` in `main`). A re-layout only moves the stabilisation points: `walker%NSTM` ≤ allocated
  size. No allocation, no new kernels, no H<->D traffic.
- **Re-layout at the start of a sweep** (G on slice 0, no low-rank update pending): `Walker_relayout` (new `Stab_nt`,
  host stack rebuild when the host owns it) and `gpu_stab_relayout` (device `s_nstm`, `s_nt`, left stack rebuild with
  `gpu_stab_wrapul` + `gpu_stab_store_l`, as `gpu_lang_reset` without the CGR). G, udvr, phase, fields, RNG untouched.
  All walkers of a process share one layout (`s_nt` is process-wide on the device): `Nwrap_adapt_sweep(walkers)` loads,
  re-lays out and stores each walker.
- **Feedback**: `Control_PrecisionG_window` (control_mod): max PG since the last reset, fed by the host
  (`Control_PrecisionG`) and the device (`Control_PrecisionG_vals`) checks. Window = one sweep, all stabilisations, all
  walkers of the process. `Nwrap_adapt_note(ntau)` after each stabilisation records the slice of the sweep max.
- **Rule** (`Nwrap_adapt_decide`, pure, unit test `testsuite/Prog.tests/66-nwrap-adapt.F90`), step s = max(1, Nwrap/8):

  | sweep max PG | action |
  |---|---|
  | > `Nwrap_PG_hard` (or NaN) | `hard`: ceiling := Nwrap − 1 for the rest of the run, Nwrap −= 2 s |
  | > `Nwrap_PG_high` | `down`: Nwrap −= s |
  | < `Nwrap_PG_low` for `Nwrap_k_up` sweeps in a row | `up`: Nwrap += s (≤ ceiling = min(`Nwrap_max`, Ltrot)) |
  | in between (hysteresis band) | `keep`, quiet count reset |

  Never below `Nwrap_min` (`floor` / `hardfloor` in the log). Relative step: PG grows slowly with Nwrap at L = 28
  (main session, 4 sweeps: Nwrap 10 → 30 only ×6), so +1 steps would need tens of sweeps to reach the plateau.
- **Unstable step (PG > hard)**: the stabilisation that measured it has already replaced G by the fresh one, so the
  error is confined to one interval of one sweep; that Nwrap is banned and Nwrap drops by two steps for the next sweep.
  A rollback of the interval (restore fields, RNG and G, redo with a shorter interval) was considered and rejected:
  the observables of the interval are already accumulated (device accumulators), and refining inside a sweep needs
  extra wraps from the nearest stored point. The log marks the sweep, so the analysis can drop that bin.
- **Restrictions** (`check_Nwrap_adapt`, run stops otherwise): Sequential = .T., Ltau = 0, no Global_moves, Langevin,
  HMC, MALA, no tempering build. Those paths take the layout from the stack size or from Nwrap.
- **MPI**: one controller per rank (`Nwrap_log_<rank>`), no collective depends on Nwrap. Ranks may sit at different
  Nwrap; they meet only at the per-bin observable reduction.
- **Record**: `Nwrap_log` (append; one line per sweep: sweep, Nwrap, sweep max PG, slice of the max, action, next
  Nwrap; a header per run start and a summary line at the end) and two lines in `info` (settings at start; start /
  final / mean / range of Nwrap, steps up/down/hard, ceiling, max PG, re-layout time). A restart starts again from
  `Nwrap` (set it to the plateau of the previous run).

Parameters (`&VAR_QMC`): `Nwrap_adapt` (.F.), `Nwrap_min` (0 → Nwrap/2; sets the stack memory), `Nwrap_max`
(0 → Ltrot), `Nwrap_k_up` (2), `Nwrap_PG_low` (1e-11), `Nwrap_PG_high` (1e-10), `Nwrap_PG_hard` (1e-8).

## 3. Tests

All jakob_params (h0 = 1, N_FL = 2, Beta = L, N_Phi = L²/2, Mz = F, Symm/Checkerboard T, submatrix N_delay 64, Ltau 0),
U = 5.25 unless stated, seeds of `Scripts_and_Parameters_files/Start`. "base" = unchanged code 59a71e84.

### 3.1 Mac, `GPU=host` (gfortran, OMP_NUM_THREADS = 1)

| Run | Result |
|---|---|
| L = 8, 20 sweeps: controller off vs base | all output files byte-identical |
| L = 8: on with Nwrap_min = Nwrap_max = 10 vs base | all output files byte-identical (`Nwrap_log`: 20 × keep) |
| L = 8, 40 sweeps, thresholds 1e-10/1e-9 (first draft), k_up 1 | Nwrap 10 → 41, confout identical to fixed 10; **one hard event** (sweep 34, PG 1.26e-8 at Nwrap 41 after 12 sweeps at ~2-6e-10): heavy tail, led to the defaults 1e-11/1e-10 |
| L = 8, forced thresholds (3e-14/3e-13/1e-12), Nwrap_min 4 | down 10 → 4, floor and hardfloor paths, confout identical to fixed 10 |
| L = 8, N_walkers = 2, defaults, k_up 1 | Nwrap 10 → 30, both chains' confout identical to fixed 10 |
| L = 16, 30 sweeps, defaults, k_up 1 | trace 10 11 11 12 … 24 24 27 ×7 24 ×9 (plateau 24-27), max PG 3.2e-10, confout identical to fixed 10 |
| L = 8, U = 8, 100 sweeps, defaults (k_up 2) | climbs to 27-34 with three steps back, max PG 3.4e-10, confout identical to fixed 10 |
| ctest GNU noMPI | 119/120; `walkers-gate` fails the same on 59a71e84 (pre-existing: the generated parameter file has `N_walkers` twice, the second = 1 wins, no `confout_1`) |

### 3.2 SuperMUC-NG Phase 2 (Max 1550, `GPU=intel HDF5 noMPI`, job 569019, 1 chain per run)

| L | off vs base | fix (min = max = 10) vs base | adaptive vs base |
|---|---|---|---|
| 8 (40 sweeps) | data.h5 identical (h5diff), confout identical | identical, identical | confout identical; observables equal to < 1e-10 absolute; Nwrap 10 → 32 (range 10..34), max PG 1.0e-9, no hard event |
| 16 (30 sweeps) | identical, identical | identical, identical | confout identical; observables equal to < 1e-10 absolute; Nwrap 10 → 27 (10..30), max PG 3.9e-10, re-layout time 2.1 s in 30 sweeps |

(The L = 16 confout files differ byte-wise between any two runs, also base vs off: HDF5 metadata; `h5diff` of the
datasets `configuration` and `seed` finds 0 differences.)

### 3.3 Speed and Nwrap plateau, SuperMUC-NG Phase 2

Bundles 569035 (defaults 1e-11 / 1e-10 / 1e-8) and 569086 ("relaxed" 1e-10 / 1e-9 / 1e-8), shared runner
`$SCRATCH/qcf_bundle/job_bundle.sbatch` after its CPU-binding fix (224 CPUs per step), one node per set, 4 settings
per node on 2 tiles each. L = 28: 4 chains per tile (`ZEX_NUMBER_OF_CCS=4`), NSweep 1, CPU_MAX 9 min (569035) or
23 min (569086); L = 40: 1 chain per tile (Nwrap_min = 8 stacks need ~33 GB per chain), 25 min. All runs start from a
random configuration (the same seeds in every chain of a tile: each setting is one Markov chain, the 4 or 2 copies only
load the tile), so PG at the start is not that of a thermalised run. k_up = 1, Nwrap_min 10 (L = 28) / 8 (L = 40).
s/sweep/chain from the data.h5 mtimes (`eval_h5scan.py`), start-up excluded; compare only within one job.

| L, U | setting | s/sweep/chain | max PG of the run | Nwrap trace (plateau) |
|---|---|---|---|---|
| 28, 5.25 (569035) | fixed 10 | 23.5 | 1.1e-10 | |
| | fixed 20 | 17.5 | 1.9e-9 | |
| | default, start 10 | 23.8 | 3.9e-10 | 10 11 11 … 12 12 11 10 …: stays at 10 |
| | default, start 20 | 19.5 | 2.4e-10 | 20 → 18 → 16, plateau 16 |
| 28, 8 (569035) | fixed 10 | 23.2 | 9.6e-10 | |
| | fixed 20 | 17.7 | 3.7e-10 | |
| | default, start 10 | 23.3 | 9.6e-10 | 10 throughout (sweep max PG 1e-10 … 1e-9, band/high) |
| | default, start 20 | 20.4 | 7.0e-10 | 20 18 16 14 13 12, plateau 12 (still going down) |
| 28, 5.25 (569086) | fixed 16 | 18.6 | 1.2e-9 | |
| | fixed 28 | 15.9 | **4.1e-8** | |
| | relaxed, start 20 | 16.9 | **1.8e-8** (2 hard) | 20 → 30, bang-bang 24-33, after the bans plateau 24-27 (ceiling 27) |
| | relaxed, start 28 | 16.8 | **4.1e-8** (1 hard) | 28/25 alternating, then 27 (ceiling 27) |
| 28, 8 (569086) | fixed 16 | 18.1 | 9.9e-9 | |
| | fixed 28 | 15.7 | **1.4e-7** | |
| | relaxed, start 20 | 16.7 | 2.6e-9 | 20 → 27 → 33, plateau 28-31 |
| | relaxed, start 28 | 16.3 | 1.8e-9 | 28, 31, 25, 28 …, plateau 28-31 |
| 40, 5.25 (569035) | fixed 10 | 77.6 | 3.0e-9 | |
| | fixed 20 | 51.3 | **1.3e-8** | |
| | default, start 10 | 96.1 | 3.0e-10 | 10 9 8, floor 8 (re-layout 43 s in 17 sweeps) |
| | default, start 20 | 84.6 | 9.5e-10 | 20 18 16 14 13 12 11 11 10 10 9 8, floor 8 (107 s in 19 sweeps) |
| 40, 5.25 (569086) | fixed 12 | 69.4 | 1.3e-9 | |
| | fixed 16 | 58.2 | 4.7e-9 | |
| | relaxed, start 12 | 77.8 | 3.1e-9 | 10-12 (re-layout 83 s in 20 sweeps) |
| | relaxed, start 20 | 61.8 | 6.8e-9 | 20 → 16, plateau 14-16 |

Full traces (sweep, Nwrap, sweep max PG, slice, action) in [`adaptnwrap_runs/`](adaptnwrap_runs/) (`Nwrap_log_<set>_<job>_<setting>_t<tile>_0.log`),
precision lines and timings in `precision_*.txt` there.

### 3.4 What the data say

1. **Physics unchanged**: configurations are identical to the fixed-Nwrap run in every comparison (Mac L = 8, 16,
   L = 8 U = 8, N_walkers = 2; Max 1550 L = 8, 16); observables agree to < 1e-10 absolute. Off, and on with a fixed
   range, are bitwise identical to the unchanged code.
2. **The sweep max PG is heavy-tailed and not monotonic in Nwrap.** At a fixed Nwrap single sweeps lie 10-100x above
   the typical sweep (L = 8 Nwrap 41: typical 2-6e-10, one sweep 1.3e-8; L = 28 U = 8 fixed 28: max 1.4e-7 while the
   controller around 28-31 saw ≤ 2.6e-9 on the same chain). Fixed Nwrap 16 at L = 28 U = 8 reached 9.9e-9, and fixed
   10 (the production setting) 9.6e-10. A fixed Nwrap gives no guarantee either; a run must be judged by its max.
3. **Defaults (1e-11 / 1e-10)**: no hard event in any run, max PG ≤ 9.6e-10 everywhere (the 9.6e-10 is the fixed-10
   start of U = 8, where Nwrap_min = 10 stopped the descent). Plateau at L = 28: 16 (U = 5.25), ≤ 12 (U = 8, still
   falling); at L = 40: the floor 8. Speed at L = 28: 19.5-20.4 s/sweep/chain, i.e. 13-17 % faster than the
   production Nwrap 10 (23.5) and 11-15 % slower than fixed 20 (17.5, which is outside the 1e-8 rule at L = 40 and
   close to it at L = 28). At L = 40 the defaults cost speed (Nwrap 8 + re-layouts: 85-96 vs 77.6 s at fixed 10) and
   buy a factor 3-10 in PG.
4. **Relaxed (1e-10 / 1e-9)**: plateau 24-31 at L = 28 and 14-16 at L = 40, speed within 1 s of the matching fixed
   Nwrap (L = 28: 16.3-16.9 s, −29 % vs Nwrap 10), but at U = 5.25 three hard events in 81 sweeps (1.4e-8 … 4.1e-8).
   The ban and two-step drop worked (ceiling 27 afterwards, no further hard event), but the run max is above the
   limit. Not suitable for production under the 1e-8 rule.
5. **Re-layout cost** is one WRAPUL + decompose pass: ~0.5 s at L = 16, ~2-3 s at L = 28, ~12-20 s at L = 40 (15-25 %
   of a sweep). It matters only while the controller moves: 3 % of the run time at the L = 28 relaxed plateau, up to
   20 % in the short L = 40 runs that mostly descended. `Nwrap_k_up` = 2 (default) instead of 1 (tests) halves the
   bang-bang rate at the plateau.

## 4. Recommendation and open points

- For production under the 1e-8 rule: defaults (1e-11 / 1e-10 / 1e-8), `Nwrap_k_up = 2`, `Nwrap` = start near the
  expected plateau (L = 28: 16; L = 40: 10), `Nwrap_min` = 8-10 (memory: at L = 40 Nwrap_min = 8 needs ~33 GB per
  chain, so 1 chain per tile; Nwrap_min = 10 fits 2 per tile). Expected gain at L = 28 vs fixed 10: ~15 %.
- An intermediate band (3e-11 / 3e-10) is untested; it would sit between the two plateaus (L = 28 ≈ 20-24).
- Thermalised runs: all tests start from random fields and run ≤ 85 sweeps; at U = 8 PG grows with thermalisation
  (old code), so the plateau will drift down. The controller follows that by design; a long production-like run
  would confirm the plateau.
- The test chains of a tile share seeds (rd_tools design): one chain per setting. Independent seeds per chain would
  give the PG tail statistics properly.
- Possible refinement (not done): a hard event could drop the bin it occurred in (needs a snapshot of the bin
  accumulators); now the log marks the sweep and the analysis can drop it.
- Pre-existing, not from this branch: testsuite `walkers-gate` fails on 59a71e84 (duplicate `N_walkers` in the
  generated parameter file).

## 5. Files

`Prog/nwrap_adapt_mod.F90` (new), `Prog/qmc_walker_mod.F90` (`Walker_relayout`), `Prog/gpu_stab_mod.F90`
(`gpu_stab_relayout`, `wk_sd` sized by the allocated stack), `Prog/control_mod.F90` (`Control_PrecisionG_window`),
`Prog/QMC_runtime_var_mod.F90` + `default_parameters_generic.py` (7 parameters, `check_Nwrap_adapt`),
`Prog/qmc_sweep_mod.F90` (3 × `Nwrap_adapt_note`), `Prog/main.F90` (4 calls), `testsuite/Prog.tests/66-nwrap-adapt.F90`.
Tools: `rd_tools/job_adapt.sbatch` (sets chk, u525, u8, u40, u525r, u8r, u40r; run through the bundle runner with
`adapt_<set>.sh` wrappers), `rd_tools/mkjakob.py` (jakob_params start dir for the Mac).
