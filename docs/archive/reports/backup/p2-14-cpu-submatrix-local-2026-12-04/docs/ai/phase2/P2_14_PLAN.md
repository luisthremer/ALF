> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_14_PLAN.md from tag archive/backup/p2-14-cpu-submatrix-local-2026-12-04, commit 6b042ccc1c18cd31c2dc86170b63a183711edd75, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# P2.14 plan: CPU submatrix for non-diagonal rank-2 vertices (Kondo, tV)

Branch `cm/dev/p2-14-cpu-submatrix` from `fork/Code-modularity-CPU` 54c4ecfa. Steps 1-2 of the task (measure, plan).
Everything below is measured unless marked "estimate".

## 1. Setup

- melmac (AMD EPYC 9745, the session's cgroup has 96 logical CPUs = 92 distinct physical cores), ifx 2026.1 + MKL
  (`configure.sh IntelX noMPI`), 1 thread per process, `taskset` to one physical core each, `OMP/MKL_NUM_THREADS=1`.
  Second build with `-DALF_TIMERS` for the split (update / flush / stab / ...); its sweep times agree with the plain build
  within 5 %.
- Inputs: `Start` template; Kondo `Bilayer_square` L x L, N_SUN = 2, N_FL = 1, defaults Uf = 2, JK = 2 (Ndim = 2 L^2);
  tV `Square` N_SUN = 1, V = -1 (the template's V = 4 stops with "Unstable matrix" at N_SUN = 1; V = -1 as in
  `Lowrank.tests/scenarios.py`). Beta 4, Dtau 0.1, Nwrap 10, Ltau 0, one bin, 2-10 sweeps. N_delay = 0 (static rule) unless stated.
- Same chain everywhere: acceptance identical to all digits between the schemes of one input.
- Scripts and raw output: melmac `~/work/p214/` (`gen.py`, `run.sh`, `fullnode.sh`, `agg.py`; `runs_tm`, `tv_tm`, `scan`, `ndx`, `full`).
- "subnd" = an experimental build (not committed) with both non-diagonal guards of the submatrix scheme switched off
  (`K_ND = 100000`, no `Accept_direct` for non-diagonal rank 2): the M-form as fast as it can be, with its known precision
  loss. It is the upper bound of what a submatrix-type scheme gains with the current per-vertex algebra.

## 2. Today's schemes, 1 thread (s per sweep)

| case (Ndim) | scheme (N_delay) | update | flush | update+flush | stab | sweep | PG max |
|---|---|---|---|---|---|---|---|
| Kondo L=12 (288) | standard | 0.37 | 0 | 0.37 | 0.38 | 1.05 | 4.7e-11 |
| | delayed (8) | 0.05 | 0.18 | 0.23 | 0.38 | 0.93 | 4.8e-11 |
| | submatrix (auto) | 0.20 | 0.07 | 0.27 | 0.38 | 0.95 | 3.4e-11 |
| Kondo L=16 (512) | standard | 6.02 | 0 | 6.02 | 2.59 | 11.06 | 4.9e-11 |
| | delayed (16) | 0.19 | 1.02 | 1.21 | 2.59 | 6.27 | 2.8e-11 |
| | submatrix (32) | 5.12 | 0.36 | 5.48 | 2.59 | 10.50 | 2.2e-11 |
| | subnd (32) | 0.08 | 1.12 | 1.20 | 2.61 | 6.36 | 4.9e-11 |
| Kondo L=24 (1152) | standard | 35.78 | 0 | 35.78 | 18.91 | 62.12 | 2.7e-11 |
| | delayed (32, static) | 1.47 | 11.44 | 12.91 | 19.58 | 40.34 | 7.6e-12 |
| | delayed (16) | 0.87 | 11.16 | 12.03 | 18.61 | 37.71 | 1.0e-11 |
| | submatrix (64) | 23.47 | 3.86 | 27.33 | 19.19 | 53.94 | 1.9e-11 |
| | subnd (64) | 0.36 | 12.39 | 12.75 | 19.54 | 39.65 | 8.3e-11 |
| tV L=16 (256) | standard | 4.28 | 0 | 4.28 | 0.73 | 6.16 | 6.1e-12 |
| | delayed (8) | 0.19 | 0.60 | 0.79 | 0.72 | 2.67 | 6.6e-12 |
| | submatrix | 4.23 | 0 | 4.23 | 0.73 | 6.12 | 6.5e-12 |
| | subnd (16) | 0.12 | 0.64 | 0.76 | 0.75 | 2.68 | 6.1e-12 |
| tV L=24 (576) | standard | 10.97 | 0 | 10.97 | 2.78 | 15.87 | 1.2e-11 |
| | delayed (16, static) | 1.12 | 6.33 | 7.45 | 2.79 | 12.47 | 1.2e-11 |
| | submatrix | 9.58 | 0 | 9.58 | 2.78 | 14.44 | 1.3e-11 |
| | subnd (32) | 0.39 | 7.12 | 7.51 | 2.85 | 12.78 | 1.5e-11 |

### Where submatrix loses today
1. **It is the standard update for these models.** tV: every accept is a non-diagonal rank-2 vertex, so every accept goes
   through `Accept_direct` (G11 fix, Ndim^2 per accept, no flush at all: flush = 0 above). Kondo: the Uf vertices (diagonal) go into M,
   but every accepted J vertex flushes first (G11) and the block guard `K_ND = 1` flushes again; the result is the standard
   update plus flush overhead (Kondo L=24: update 23.5 s vs standard 35.8 s, delayed 1.5 s).
2. **Even without the guards it does not beat delayed (1 thread).** subnd vs best delayed, update+flush: Kondo L=24 12.75 vs
   12.03 s, L=16 1.20 vs 1.21 s, tV L=24 7.51 vs 7.45 s. Per-vertex work is smaller (0.36 vs 0.87-1.47 s), but the flush is
   larger, and the flush is 90 % of the local-update time.
3. **Why the flush cannot shrink: no site repeats inside a block.** The flush costs Ndim^2 x (rank). Delayed rank = accepted
   columns; submatrix rank = distinct pending sites. Measured total rank per sweep, Kondo L=24: delayed 53614, subnd 53614 at
   N_delay 61 and at 116 (identical); tV L=24: 121967 vs 122154. Reason (model code): Kondo lists all Uf vertices (one f site each),
   then the J bonds (c_i, f_i), disjoint pairs; tV goes bond family by family. A block of k << Ndim sites therefore never sees a site
   twice. Site reuse needs blocks spanning a whole slice (k ~ Ndim), where the per-accept O(k^2) work and the k^2 Ndim flush term
   exceed the saving (estimate: Kondo L=24, k ~ 1000: ~1.4e10 flop per slice per-vertex vs 1.4e10 for the whole delayed flush).
   The vertex order cannot be changed (it fixes the Markov chain).
4. The 1-thread flush already runs at ~50 GF/s per core (Kondo L=24 delayed: 8 Ndim^2 x 53614 flop in 11.4 s).

## 3. Full node (92 single-thread runs at once, one per physical core; s per sweep, mean over 92)

Part 1 (15:50-16:12 CET):

| case | scheme (N_delay) | update | flush | update+flush | stab | sweep |
|---|---|---|---|---|---|---|
| Kondo L=24 | delayed (16) | 1.25 | 46.59 | 47.84 | 41.68 | 110.28 |
| | delayed (64) | 3.32 | 17.10 | 20.42 | 43.42 | 85.40 |
| | subnd (64) | 0.47 | 19.38 | 19.85 | 44.47 | 86.48 |
| | subnd (128) | 1.09 | 17.53 | 18.62 | 43.45 | 83.42 |
| tV L=24 | delayed (16, static) | 1.48 | 13.87 | 15.35 | 4.29 | 24.59 |
| | delayed (64) | 4.07 | 8.25 | 12.32 | 3.74 | 20.03 |
| | subnd (64) | 0.94 | 10.03 | 10.97 | 4.49 | 19.90 |
| | subnd (128) | 2.67 | 10.75 | 13.42 | 3.67 | 20.64 |

Part 2 (16:15-16:55 CET), **contaminated**: melmac showed load ~80 from other tenants outside this session's cgroup afterwards
(stab, which does not depend on N_delay, is 10-40 % slower than in part 1). Kondo delayed (32, static) sweep 110.0 (flush 30.95),
delayed (128) 98.4 (update 8.68, flush 19.46); tV delayed (32) 28.3, delayed (128) 32.5 (update 10.73). Trends only.

Findings:
- **On a full node the flush is memory-bound**: Kondo L=24 delayed N_delay 16: flush 46.6 s vs 11.2 s at 1 thread (4.2x). A larger
  rank per flush (fewer passes over G) wins: N_delay 64 cuts the sweep from 110 to 85 s (-23 %); tV 24.6 -> 20.0 s (-19 %).
  The static rule picks 32 (Kondo) / 16 (tV) because it was tuned at 1 thread. The timed rule (`N_delay = -1`) tries
  {n0/2, n0, 2 n0} = {16, 32, 64} (Kondo) and {8, 16, 32} (tV): it would miss 64 for tV.
- **At large rank, the per-vertex cost decides**: delayed pays O(Ndim p) per vertex (Kondo update 3.3 s at 64, 8.7 s at 128),
  submatrix O(k^2) (0.5 / 1.1 s). That is the one place where a submatrix-type scheme wins: Kondo update+flush best delayed 20.4 s
  vs subnd 18.6 s (-9 % of update+flush, -2 % of the sweep); tV 12.3 vs 11.0 s (-11 %, sweep within noise: 20.0 vs 19.9).
- **The largest term for Kondo is not the update**: stabilisation is ~50 % of the Kondo L=24 sweep (1 thread and node).

## 4. Plan, cheapest first (expected gains for a full CPU node, Kondo / tV L=24)

| # | Item | Expected gain | Cost | Risk |
|---|---|---|---|---|
| 1 | **Clean full-node measurement** on an SNG2 CPU node (2x Xeon 8480, test queue, pn93la, own new directory): delayed N_delay 16/32/64/128 and subnd 64/128, Kondo L=16/24, tV L=24/32, 112 ranks x 1 thread. Decides items 2-3 (melmac is shared, part 2 above is contaminated). | none (decision data) | ~1 h of jobs, scripts exist | none |
| 2 | **N_delay rule for the delayed scheme on a loaded node**: timed candidates {n0, 2 n0, 4 n0} (or {n0/2 .. 4 n0}) so that `N_delay = -1` finds 64-128; and/or raise the static delayed rule by one doubling for Ndim >= 512. Same chain (summation order only), `compare_schemes.py` tolerance. | **-19 to -23 % per sweep** at full node (measured 110 -> 85 s Kondo, 24.6 -> 20.0 s tV); 1 thread: +0-6 % if the static rule is raised (Kondo L=24 37.7 -> 39.8 s), none with the timed rule | small (a few lines in `Lowrank_init` / `Lowrank_static_N_delay`, unit test 36 update) | low; changes the default N_delay (default path not bitwise identical: owner OK needed) |
| 3 | **Submatrix block form for non-diagonal vertices** (GPU P2.11 algebra on the CPU: G_SS explicit and updated in Upgrade2's grouping, A, B, K of size m; flush = three ZGEMMs; replaces `K_ND` and `Accept_direct` for the eligible non-diagonal vertices). Precision: G_SS exact is the point of the form; the M-form without guards (subnd) is 3-10x worse in PG max (Kondo L=24 8.3e-11 vs 7.6e-12), the block form must be checked against that. Then `auto` picks submatrix where the timing shows it faster. | upper bound from subnd: -9 to -11 % of update+flush at full node, **-2 % (Kondo) / ~0-6 % (tV) per sweep**; 1 thread: none (tie) | large (new state, accept, hook, flush, tests, review) | precision (G11 history); a second representation inside the submatrix scheme |
| 4 | Mixed block (diagonal Uf in M, J vertices delayed in the same block) | below item 3 | large | numerically delicate (P2.2 note) |

Recommendation: do 1 and 2 (the large gain, cheap). Item 3 meets the letter of the task ("submatrix faster than delayed") only by
a few percent at full node and not at 1 thread; it is not worth its cost unless the clean SNG2 numbers of item 1 show a larger
per-vertex share than melmac. The bigger Kondo lever is the stabilisation (~50 % of the sweep), which is P2.9, not this task.

Owner decisions needed: (a) item 2 changes the default N_delay (default delayed path not bitwise identical, same chain up to
roundoff); (b) item 3 yes/no after item 1.

**Owner decisions 2026-12-02 (in the P2.14 session):** item 1 yes (SNG2 CPU node, test queue); item 2 yes as the timed rule
(`N_delay = -1` becomes the default, candidates widened to n0 .. 4 n0); item 3: ask again after the SNG2 numbers.

Not measured: Kondo L=12/16 and tV L=16 on the full node; any MPI build; SNG2.
