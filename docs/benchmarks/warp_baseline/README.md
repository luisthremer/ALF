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
whose first three had a disturbed repetition; the A30 is shared).

CPU reference: one core per process (`numactl`, no offload environment), build `cpu`
(73167d6f, IntelLLVM noMPI HDF5, no GPU, md5 f1ca3f579fc7), job **573060** (4 processes of a cell at once, 96 processes on the node) and
**573219** (the five cells that were too short for the burst timing, NSweep 10, 20 processes on the node). hub, tv and kondo CPU numbers
are in `docs/benchmarks/sng2/` (results.csv at 9ed9918c; "hubp" there is the projector, not Plain_Vanilla).

"spread" = (max - min) / median of the repetitions. "procs" = number of processes whose median is given.

TABLE

Remarks:
- Outliers: Max pv_32 Ltau 1, tv_32 Ltau 0 and kondo_16 Ltau 1 have one slow or fast repetition (23-32 % spread); the median is the
  middle one and agrees with the slot run of the same cell (section 3) within 2 %.
- **Z2_Matter is 5 to 12 times slower on the GPU than on one CPU core** (z2_12 Ltau 0: Max 9.30 s, A30 8.28 s, CPU 0.84 s; z2_16: 16.6, 15.0, 2.98 s). The slot table shows
  why: 81-84 % of the sweep is wrap+update (DELAYED scheme), the GPU path is far from its CPU speed for this model. Input for the
  speed phase (#38). LRC at L 12 and 16 is also slower than one CPU core (lrc_16 Ltau 1: Max 2.55, CPU 2.03).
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

BEFORE_AFTER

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

Max: 573077 (16 min 35 s), 573078 (8 min 49 s), 573060 (6 min), 573219 (CPU_DUR), 573054 cancelled before it ran: GPU_TOTAL GPU-h
(4 GPU-h per node-hour), all in docs/ai/readability/GPU_LEDGER.md. A30 runs are listed there too (no budget).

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
