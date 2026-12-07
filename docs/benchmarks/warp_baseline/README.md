# Baseline timing of every supported model (ticket #42), 2026-12-07

Speed of the GPU path for the seven model families of the GPU port, at three sizes each, with and without the time-displaced pass,
on the Intel Max 1550 (SuperMUC-NG Phase 2) and the NVIDIA A30 (`nividia`), plus where the time of a sweep goes (per-slot timers).
All numbers: **Nwrap 10, median of 3 or more runs**, seconds per sweep of one walker. Nothing at Nwrap 20.

Commits: timings on **73167d6f** (integration tip `cm/dev/coverage-integrate` when the work started, production builds without DEBUG);
slot shares on **f6ed335a** (73167d6f + the slot timers of this ticket, DEBUG build: the timers are read only in DEBUG builds).
e4d728c4 only routes the same timer calls of the sweep loop through `device_path_mod` (layer rule), so the slot builds measure the same code.

## 1. Cells

Common: Beta 4, Dtau 0.1 (Ltrot 40), Nwrap 10, Checkerboard T, Symm T, `Sequential_scheme = "auto"`, `N_delay = 64`, no other accel key;
Ltau 0 or 1. Parameter files: `gen_cell.py` (template = `Scripts_and_Parameters_files/Start/parameters` of the tree, regex edits).

| model | sizes (L) | settings |
|---|---|---|
| hub: Hubbard (Square, pi flux) | 16, 24, 32 | N_Phi = L^2/2, U 5.25, N_SUN 2, N_FL 2, Mz F (as the R&D cells H256/H576/H1024) |
| pv: Hubbard_Plain_Vanilla | 16, 24, 32 | U 4 |
| tv: tV (Square) | 16, 24, 32 | N_SUN 1, V -1 (as R&D T1024) |
| kondo: Kondo (Bilayer_square, N = 2 L^2) | 12, 16, 24 | Uf 1, JK 2 (as R&D K1152) |
| sp: Spin_Peierls | 12, 16, 24 | U 1.5, Lambda 0.1, omega0 0.5 (as R&D S576) |
| z2: Z2_Matter | 8, 12, 16 | couplings of the template |
| lrc: LRC | 8, 12, 16 | U 4, alpha 0.1, chem 0 |

`auto` chose SUBMATRIX for hub, pv, lrc and DELAYED for tv, kondo, sp, z2 (info file). The R&D night at d75c61c5 recorded STANDARD
(vertex-block path) for tV and Kondo: the scheme choice changed since then.

## 2. Timing table

Max 1550: job **573077** (node i20r06c05s08, build `base` = 73167d6f, IntelLLVM noMPI GPU=intel AOT pvc HDF5, md5 89ffa907f565),
one process x 3 threads per tile, 8 cells at a time on the 8 tiles of the node, 3 repetitions in different rounds.
s/sweep = (end of bin 4 - end of bin 1) / (3 NSweep) from the write times of data.h5 (steady state, start-up excluded).

A30: production build of 73167d6f (nvfortran 26.11, PGI MPI HDF5 GPU=nvidia cc80, one rank), every run under the GPU lock
(`flock ~/alf-gpu/gpu.lock`), s/sweep = (T(n) - T(lo)) / (n - lo) from "CPU Time" of two runs, 3 repetitions (5 for the cells marked *,
whose first three had a disturbed repetition; the A30 is shared; the spread then includes the disturbed one).
The A30 builds have no `-Mnofma` (PR 65 was merged into the integration branch after these runs): section 6 shows it does not change
the device path.

CPU reference: one core per process (`numactl`, no offload environment), build `cpu`
(73167d6f, IntelLLVM noMPI HDF5, no GPU, md5 f1ca3f579fc7), job **573060** (4 processes of a cell at once, 96 processes on the node) and
**573219** (the five cells that were too short for the burst timing, NSweep 10, 20 processes on the node). The CPU numbers depend on
how busy the node is: z2_8 Ltau 0 gives 0.332 s with 96 processes on the node (573060, 2 of 4 processes timed) and 0.199 s with 20
(573219). So they are a reference for the order of magnitude, not for a few per cent. hub, tv and kondo CPU numbers
are in `docs/benchmarks/sng2/` (results.csv at 9ed9918c; "hubp" there is the projector, not Plain_Vanilla).

"spread" = (max - min) / median of the repetitions. "procs" = number of processes whose median is given.

| cell | Ltau | Max 1550 s/sweep (spread) | A30 s/sweep (spread) | CPU, one core s/sweep (procs, job) | A30 / Max |
|---|---|---|---|---|---|
| hub_16 | 0 | 0.3004 (2 %) | 0.3075 (19 %) * | - | 1.02 |
| hub_16 | 1 | 0.6429 (2 %) | 0.4615 (0 %) | - | 0.72 |
| hub_24 | 0 | 0.9227 (2 %) | 0.7461 (3 %) | - | 0.81 |
| hub_24 | 1 | 2.0898 (4 %) | 1.1792 (16 %) * | - | 0.56 |
| hub_32 | 0 | 2.5466 (1 %) | 1.8498 (1 %) | - | 0.73 |
| hub_32 | 1 | 5.6210 (2 %) | 3.1802 (100 %) * | - | 0.57 |
| pv_16 | 0 | 0.1619 (5 %) | 0.1997 (97 %) * | 1.5494 (4, 573060) | 1.23 |
| pv_16 | 1 | 0.3418 (3 %) | 0.2971 (41 %) * | 2.9519 (4, 573060) | 0.87 |
| pv_24 | 0 | 0.5635 (0 %) | 0.5108 (0 %) | 11.3185 (4, 573060) | 0.91 |
| pv_24 | 1 | 1.2591 (2 %) | 0.8620 (0 %) | 20.7515 (4, 573060) | 0.68 |
| pv_32 | 0 | 1.5588 (2 %) | 1.3264 (0 %) | 46.9406 (4, 573060) | 0.85 |
| pv_32 | 1 | 3.5351 (23 %) | 2.4925 (18 %) * | 98.3769 (4, 573060) | 0.71 |
| tv_16 | 0 | 1.9596 (2 %) | 0.9399 (0 %) | - | 0.48 |
| tv_16 | 1 | 2.1877 (1 %) | 1.0472 (0 %) | - | 0.48 |
| tv_24 | 0 | 4.6733 (1 %) | 2.3247 (0 %) | - | 0.50 |
| tv_24 | 1 | 5.3704 (1 %) | 2.6087 (0 %) | - | 0.49 |
| tv_32 | 0 | 9.0915 (24 %) | 5.1632 (0 %) | - | 0.57 |
| tv_32 | 1 | 10.9144 (3 %) | 6.0042 (0 %) | - | 0.55 |
| kondo_12 | 0 | 0.6202 (0 %) | 0.3475 (0 %) | - | 0.56 |
| kondo_12 | 1 | 0.8267 (1 %) | 0.4497 (0 %) | - | 0.54 |
| kondo_16 | 0 | 1.2824 (2 %) | 0.6275 (0 %) | - | 0.49 |
| kondo_16 | 1 | 1.7534 (32 %) | 0.8214 (0 %) | - | 0.47 |
| kondo_24 | 0 | 3.6022 (1 %) | 2.0028 (0 %) | - | 0.56 |
| kondo_24 | 1 | 5.6639 (4 %) | 2.9093 (0 %) | - | 0.51 |
| sp_12 | 0 | 0.7027 (1 %) | 0.3817 (1 %) | 0.8127 (4, 573060) | 0.54 |
| sp_12 | 1 | 0.9661 (1 %) | 0.9336 (0 %) | 1.5234 (4, 573060) | 0.97 |
| sp_16 | 0 | 1.2633 (1 %) | 0.7089 (7 %) | 2.7410 (4, 573060) | 0.56 |
| sp_16 | 1 | 2.0900 (1 %) | 2.9275 (1 %) | 4.6076 (4, 573060) | 1.40 |
| sp_24 | 0 | 3.3247 (4 %) | 2.0810 (3 %) | 14.4273 (4, 573060) | 0.63 |
| sp_24 | 1 | 6.8730 (1 %) | 10.7187 (0 %) | 23.1549 (4, 573060) | 1.56 |
| z2_8 | 0 | 4.0462 (3 %) | 3.6790 (0 %) | 0.1986 (4, 573219) | 0.91 |
| z2_8 | 1 | 5.4627 (2 %) | 4.2421 (3 %) | 0.2294 (4, 573219) | 0.78 |
| z2_12 | 0 | 9.3020 (2 %) | 8.2784 (2 %) | 0.8419 (4, 573060) | 0.89 |
| z2_12 | 1 | 12.1558 (3 %) | 9.7731 (0 %) | 0.9418 (4, 573060) | 0.80 |
| z2_16 | 0 | 16.5908 (2 %) | 14.9922 (3 %) | 2.9753 (4, 573060) | 0.90 |
| z2_16 | 1 | 22.6807 (2 %) | 17.5893 (2 %) | 3.4944 (4, 573060) | 0.78 |
| lrc_8 | 0 | 0.6070 (3 %) | 0.5570 (0 %) | 0.0501 (4, 573219) | 0.92 |
| lrc_8 | 1 | 0.6751 (4 %) | 0.5478 (1 %) | 0.0809 (4, 573219) | 0.81 |
| lrc_12 | 0 | 1.3106 (1 %) | 1.2364 (1 %) | 0.1933 (4, 573219) | 0.94 |
| lrc_12 | 1 | 1.4070 (4 %) | 1.1341 (3 %) | 0.3779 (4, 573060) | 0.81 |
| lrc_16 | 0 | 2.3500 (3 %) | 2.2085 (1 %) | 1.0688 (4, 573060) | 0.94 |
| lrc_16 | 1 | 2.5500 (2 %) | 2.0022 (3 %) | 2.0262 (4, 573060) | 0.79 |

Remarks:
- Outliers: Max pv_32 Ltau 1, tv_32 Ltau 0 and kondo_16 Ltau 1 have one slow or fast repetition (23-32 % spread); the median is the
  middle one and agrees with the slot run of the same cell (section 3) within 2 %.
- **Z2_Matter is 5 to 20 times slower on the GPU than on one CPU core** (z2_8 Ltau 0: Max 4.05 s, A30 3.68 s, CPU 0.20 s; z2_16: 16.6, 15.0, 2.98 s). The slot table shows
  why: 81-84 % of the sweep is wrap+update (DELAYED scheme), the GPU path is far from its CPU speed for this model. Input for the
  speed phase (#38). LRC is also slower on the GPU than on one CPU core, by 12 times at L 8 (0.61 vs 0.050 s) down to 1.3 times at L 16 Ltau 1 (2.55 vs 2.03 s).
- sp_12 on the Max: Precision Green max 4.1e-5 on this seed (sp_16, sp_24: 5e-8, 3e-8). The A30 gives 1.9e-9 on the same cell.
  Not investigated here (same family as KNOWN_ISSUES G7/G10/G12).
- Spin_Peierls Ltau 1 is slower on the A30 than on the Max (sp_24: 10.72 vs 6.87): 79 % of the A30 sweep is the tau pass (section 3).

## 3. Where the time goes (slot shares)

Per-slot timers of this ticket (`&DEBUG gpu_uprof = "1"`, DEBUG build of f6ed335a, device synchronised at the end of every timed piece).
Share of the timed sweep, from two runs of n and 3n sweeps (difference of the totals, so start-up drops out). The timers are exclusive:
a slot inside another pauses the outer one, so the slots add up to the sweep ("rest" = 0 %).

- Max: job **573078** rounds 1-12 → [results/max_slots.md](results/max_slots.md) (`slot_table.py results/max_573078.jsonl`).
- A30: `baseline.sh slots` → [results/a30_slots.md](results/a30_slots.md) (`slot_a30.py`).

Columns: wrap+update | stab (B-propagation / decompose / CGR, % of the sweep) | measure | tau pass (hopping / op segments / CGR2_2, % of
the tau pass). Findings (Max; the A30 is the same picture unless said):
- Hubbard and Plain_Vanilla are stabilisation-bound: stab 58-81 % (hub) and 47-65 % (pv) at Ltau 0, half of it decompose and half CGR.
  With Ltau 1 the tau pass takes 52-55 % of the sweep, and CGR2_2 is 46-65 % of the tau pass.
- tV, Kondo, Spin_Peierls, Z2, LRC are update-bound: wrap+update 57-95 % at Ltau 0.
- **Z2_Matter Ltau 1** (for #38): the tau pass is 25 % of the sweep on the Max (17-19 % on the A30); of the tau pass, operator segments
  (Vslice) 78-79 %, hopping 0 %, CGR2_2 1-2 %. Stab of Z2 is all B-propagation (10-13 % of the sweep).
- Spin_Peierls Ltau 1: tau pass 26-50 % (Max) and 56-79 % (A30) of the sweep, but the three timed parts cover only a small part of it;
  the rest of the tau pass is the wrap inside it (WRAPUR), its precision checks and the time-displaced measurement.

Planted delay (harness check, Max job 573078 rounds 13 and 14): build `slots_sleep` = `slots_f6ed335a` + `usleep(2000)` right after
`st_tic(ST_DEC)` (`plant_sleep.py`, never in the tree), 16 decompose calls per sweep at Nwrap 10, expected +0.032 s/sweep in decompose
only; control and planted build on neighbouring tiles of the same round, tiles swapped in the second round:

| cell | round | decompose s/sweep, control → planted | other slots |
|---|---|---|---|
| hub_16 | 13 | 0.0658 → 0.1017 (+0.036) | within ±0.003 |
| hub_16 | 14 | 0.0596 → 0.0944 (+0.035) | within ±0.003 |
| hub_32 | 13 | 0.9672 → 0.9975 (+0.030) | within ±0.003 |
| hub_32 | 14 | 0.9780 → 1.0106 (+0.033) | within ±0.003 |

## 4. Before / after (earlier numbers of the same cells)

Earlier: R&D night 2026-12-06 at **d75c61c5** (Max job 572748, `.readability-notes/rd-night/baseline_Max.md`; A30
`baseline_A30.md`), same parameters, Nwrap 10, median of 3. pv, z2 and lrc have no earlier number (first measurement here).

| model | machine | cell (earlier name) | earlier (d75c61c5) | now (73167d6f) | change |
|---|---|---|---|---|---|
| Hubbard | Max | hub_16 Ltau 0 (H256) | 0.3088 | 0.3004 | -2.7 % |
| Hubbard | Max | hub_24 Ltau 0 (H576) | 0.9396 | 0.9227 | -1.8 % |
| Hubbard | Max | hub_32 Ltau 0 (H1024) | 2.614 | 2.5466 | -2.6 % |
| Hubbard | Max | hub_32 Ltau 1 (H1024tau) | 5.744 | 5.621 | -2.1 % |
| Hubbard | A30 | hub_16 Ltau 0 (H256) | 0.3033 | 0.3075 | **+1.4 % (slower)** |
| Hubbard | A30 | hub_32 Ltau 0 (H1024) | 1.8353 | 1.8498 | **+0.8 % (slower)** |
| Hubbard | A30 | hub_32 Ltau 1 (H1024tau) | 3.1689 | 3.1802 | **+0.4 % (slower)** |
| tV | Max | tv_32 Ltau 0 (T1024) | 9.434 | 9.0915 | -3.6 % |
| tV | A30 | tv_32 Ltau 0 (T1024) | 5.1577 | 5.1633 | **+0.1 % (slower)** |
| Kondo | Max | kondo_24 Ltau 0 (K1152) | 3.584 | 3.6022 | **+0.5 % (slower)** |
| Kondo | A30 | kondo_24 Ltau 0 (K1152) | 10.266 | 2.0028 | -80 % (#44, re-measured) |
| Spin_Peierls | Max | sp_24 Ltau 0 (S576) | 19.151 | 3.3247 | -83 % (#44, re-measured) |
| Spin_Peierls | A30 | sp_24 Ltau 0 (S576) | 26.663 | 2.0810 | -92 % (#44, re-measured) |
| Plain_Vanilla, Z2_Matter, LRC | both | all | - | section 2 | no earlier number |

One line per model:
- **Hubbard**: Max 1.8-2.7 % faster; A30 0.4-1.4 % slower, inside the spread of the earlier runs (H256 8.9 %) and of these (hub_16 19 % with
  one outlier; without it 1 %). Not a real slowdown as far as these runs can tell.
- **tV**: Max 3.6 % faster; A30 0.1 % slower (noise).
- **Kondo**: Max 0.5 % slower, inside the spread of the earlier runs (4.9 %); A30 5 times faster (#44: device measurement, re-measured cell).
- **Spin_Peierls**: 6 to 13 times faster on both (#44, re-measured cell).
- **Plain_Vanilla, Z2_Matter, LRC**: first measurement; no comparison.

## 5. Timers off cost nothing measurable

The timers are off unless `gpu_uprof = "1"` is in the debug namelist of a DEBUG build; off, each timed piece costs one integer test.
Host (Mac, GNU, OMP 1, Start parameters, median of 5 or more, quiet machine), e4d728c4 against 73167d6f:
- GPU=host production build: 6.426 → 6.419 s (ratio 0.999).
- noMPI production build, three batches: 1.016 (reference first), 1.005 (new first), ABBA 10 each 1.013; fastest run of each equal
  (4.606 s). So at most about 1 %, within the 2 % of the rule; reported as measured.
- Max: the R&D night measured the same timers on (DEBUG build) at 2.624 s against 2.614 s off for H1024 (< 1 %).

## 6. Host time with and without -Mnofma on the A30 (KNOWN_ISSUES G12)

PR 65 (#53) was not merged when measured, so "with" = 73167d6f plus the configure.sh hunk of aebc17df (branch cm/dev/warp-a30gate:
`-Mnofma` for Prog/ under GPU=nvidia), "without" = 73167d6f; both production builds as in section 2. 5 alternating rounds
(base, nofma), each round the four runs below, load average 0.8-1.2, every run under the GPU lock (`fma.sh`, log `results/a30_fma.log`).
Host variant = accel `gpu_disable` (same binary, whole sweep on the host).

| cell | path | base s/sweep (5 runs) | -Mnofma s/sweep (5 runs) | median base → nofma |
|---|---|---|---|---|
| sp_12 Ltau 0 | host variant | 0.8885 0.8934 0.8893 0.9055 0.8961 | 0.9637 0.9762 0.9612 0.9741 0.9667 | 0.8934 → 0.9667 (+8.2 %) |
| sp_12 Ltau 0 | device | 0.3923 0.3884 0.3852 0.3906 0.3915 | 0.3908 0.3890 0.3938 0.3918 0.3899 | 0.3906 → 0.3908 (+0.0 %) |
| hub_24 Ltau 0 | host variant | 11.478 11.405 11.372 11.598 11.414 | 11.753 11.916 12.003 11.789 12.015 | 11.414 → 11.916 (+4.4 %) |
| hub_24 Ltau 0 | device | 0.7444 0.7667 0.7579 0.7468 0.7479 | 0.7477 0.7477 0.7473 0.7447 0.7456 | 0.7479 → 0.7473 (-0.1 %) |

On the device path the host part of the sweep (control flow, ratio and accept scalars) does not change the total measurably; the cost
of `-Mnofma` falls on the host variant only (+4 to +8 %).

## 7. GPU hours

Max: 573077 (16 min 35 s), 573078 (8 min 49 s), 573060 (6 min), 573219 (11 s), 573054 cancelled before it ran:
**2.20 GPU-h** (4 GPU-h per node-hour, each job rounded up to the full minute; limit of the ticket 35 GPU-h), all in docs/ai/readability/GPU_LEDGER.md. A30 runs are listed there too (no budget).

## 8. Commands

Max (login node, `supermuc2`):
```
git archive 73167d6f | tar -x -C $HOME/warp-baseline/base   # likewise cpu, slots_f6ed335a (f6ed335a)
harness_max/build.sh $HOME/warp-baseline/base                                   # production GPU=intel
ALF_BUILD_GPU= harness_max/build.sh $HOME/warp-baseline/cpu                     # CPU reference
ALF_BUILD_EXTRA=DEBUG harness_max/build.sh $HOME/warp-baseline/slots_f6ed335a   # slot timers
python3 harness_max/plant_sleep.py $HOME/warp-baseline/slots_sleep dec 2000 && ALF_BUILD_EXTRA=DEBUG harness_max/build.sh $HOME/warp-baseline/slots_sleep
sbatch -J wb_time harness_max/run_cell.sbatch harness_max/timing_all.txt        # 573077
sbatch -J wb_slots harness_max/run_cell.sbatch harness_max/slots_job.txt        # 573078 (rounds 13-14: planted delay)
sbatch -J wb_cpu harness_max/run_cell.sbatch harness_max/cpu_list.txt           # 573060
sbatch -J wb_cpu2 harness_max/run_cell.sbatch harness_max/cpu_list2.txt         # 573219
python3 harness_max/summarize.py results/max_573077.jsonl                       # timing table
python3 harness_max/slot_table.py results/max_573078.jsonl                      # slot shares; slot_diff.py: planted delay
```
A30 (`ssh nividia`, folder `~/alf-gpu/work/warp-baseline`):
```
harness_a30/build.sh base; harness_a30/build.sh slots_f6ed335a DEBUG; harness_a30/build.sh nofma
harness_a30/probe.sh; harness_a30/baseline.sh time; harness_a30/baseline.sh slots; harness_a30/extra.sh; harness_a30/fma.sh
python3 harness_a30/slot_a30.py logs/slots.log
```
Results: `results/` (jsonl of the Max jobs with every burst, per-process s/sweep, acceptance, Precision Green; A30 logs).
