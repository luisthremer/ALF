> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_14_REPORT.md from tag archive/backup/p2-14-cpu-submatrix-local-2026-12-04, commit 6b042ccc1c18cd31c2dc86170b63a183711edd75, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# P2.14 report: CPU local update for Kondo / tV (submatrix vs delayed, N_delay rule)

Branch `cm/dev/p2-14-cpu-submatrix`, based on `fork/Code-modularity` a21b2c01 (LESSONS L5: the CPU change goes to CM first).
Plan and the melmac baseline: [`P2_14_PLAN.md`](P2_14_PLAN.md). Owner decisions 2026-12-02 (in the session and relayed by the
manager): clean SNG2 measurement yes; default N_delay rule change yes (timed rule); submatrix block form for non-diagonal vertices
skipped unless SNG2 shows a much larger per-vertex share.

## 1. Outcome

- **The task's target is not reachable at useful cost, and was dropped by the owner's rule.** For Kondo and tV a submatrix-type scheme
  cannot beat the delayed scheme by more than ~1-2 % per sweep: no site repeats inside a block in ALF's vertex order, so the flush
  rank (Ndim^2 x rank, ~90 % of the local-update time) is the same as delayed's (identical 53614 / ~122000 per sweep, plan section 2).
  Upper bound measured with the guards switched off (experimental build, precision 3-10x worse): SNG2 full node Kondo L=24
  93.1 s vs best delayed 94.0 s per sweep (-1 %), tV L=24 21.7 vs 22.0 s (-1.5 %). Not built; `auto` keeps delayed for these models.
- **What was done instead: the timed automatic N_delay is the default** (`N_delay = -1`) and also tries 4 n0, so that each run
  picks the block size of its machine and load. Measured: on melmac (EPYC 9745, full node) the delayed flush is memory-bound and the
  timed rule picks 64 (85 of 92 copies): Kondo L=24 sweep 94.3 -> 91.2 s (-3.3 % over 5 sweeps incl. the 2 timing sweeps; with fixed
  N_delay 64 vs 32 in the earlier batch 110 -> 85 s, under different load from other tenants). On SNG2 (2x 8480L) N_delay hardly
  matters between 16 and 128; the timed rule keeps n0 (Kondo 112/112) and the sweep is unchanged (99.5 vs 99.0 s). **Sweep before/after:
  SNG2 99.0 / 99.5 s (no change), melmac 94.3 / 91.2 s.** Commit 8d84b0de (on CM).

## 2. SNG2 CPU node, clean (2x Xeon Platinum 8480L, test partition, exclusive; 112 single-thread copies, one per core)

ifx 2025.3 + MKL 2025.3, serial build with `-DALF_TIMERS` of 9ddd0b6d (CPU line; same lowrank code as CM for this purpose), jobs
570124/570125 (tV), 570164/570165 (Kondo; run directories node-local, see 5.). Beta 4, Ltau 0, Nwrap 10, inputs as in the plan.
Mean over 112 copies, s per sweep (spread min-max of the sweep column <= 10 %). Same acceptance in every row of a model.

| case | scheme (N_delay) | update | flush | update+flush | stab | meas | sweep |
|---|---|---|---|---|---|---|---|
| Kondo L=24 (Ndim 1152) | delayed (16) | 2.14 | 18.97 | 21.11 | 46.84 | 30.72 | 112.84 |
| | **delayed (32) = static rule** | 2.39 | 12.12 | 14.51 | 45.83 | 26.12 | **99.03** |
| | delayed (64) | 2.96 | 16.20 | 19.16 | 43.84 | 22.90 | 96.44 |
| | **delayed (128) = 4 n0** | 5.88 | 10.77 | 16.65 | 41.86 | 24.09 | **94.04** |
| | subnd (64), guards off | 0.49 | 18.31 | 18.80 | 44.05 | 23.35 | 96.66 |
| | subnd (128), guards off | 0.99 | 12.73 | 13.72 | 44.60 | 23.70 | 93.07 |
| tV L=24 (Ndim 576) | **delayed (16) = static rule** | 1.18 | 9.20 | 10.38 | 5.85 | 3.76 | **25.05** |
| | delayed (32) | 1.49 | 7.39 | 8.88 | 5.41 | 3.04 | 22.01 |
| | delayed (64) = 4 n0 | 2.23 | 8.35 | 10.58 | 4.31 | 2.60 | 22.06 |
| | delayed (128) | 4.30 | 5.50 | 9.80 | 5.02 | 2.79 | 23.05 |
| | subnd (64), guards off | 0.96 | 10.31 | 11.27 | 4.55 | 2.65 | 22.49 |
| | subnd (128), guards off | 2.03 | 7.74 | 9.77 | 4.82 | 2.78 | 21.69 |

Best fixed N_delay against the static rule in the sweep column: Kondo -5.0 % (99.0 -> 94.0), tV -12 % (25.05 -> 22.0); but the
update+flush column, the only part N_delay changes, is not better than the static value (Kondo 14.5 s at 32 is the lowest; tV 8.9 s at 32
vs 10.4 s at 16), and stab / meas differ by up to 15 % between the jobs: on SNG2 the sweep differences are mostly drift, not N_delay. On melmac (AMD EPYC 9745, shared, plan section 3) the same
change gave -23 % / -19 %. Kondo on a full node: stabilisation ~45 % and measurements ~25 % of the sweep; the local update ~15 %.

## 3. Timed rule on the full node (N_delay = -1, 3af1ae4c = same change on the CPU line, 112 copies, 5 bins of 1 sweep)

| machine | case | chosen N_delay (of 112 / 92 copies) | update+flush per sweep | sweep | fixed static n0 for comparison |
|---|---|---|---|---|---|
| SNG2 (job 570195) | tV L=24, n0 = 16 | 16: 79, 8: 33 | 9.7-10.6 s per bin (bins 1-5) | 24.4-28.3 per bin | delayed (16): update+flush 10.38, sweep 25.05 |
| SNG2 (job 570253) | Kondo L=24, n0 = 32 | 32: 112 | 16.16 (mean of 5 sweeps incl. 2 timed) | 99.52 | delayed (32): 14.51, 99.03 |
| melmac, 92 copies, other tenants load ~16 | Kondo L=24, n0 = 32 | 64: 85, 128: 3, 32: 3, 16: 1 | 26.92 (5 sweeps incl. 2 timed) | **91.22** | delayed (32), same session, 5 sweeps: 30.54, **94.34** (-3.3 % over 5 sweeps, the 2 timing sweeps included) |

Example decision line (melmac): `Auto N_delay: candidates 16 32 64 128: 5.995E-04 3.911E-04 2.703E-04 2.718E-04 s/proposal, chosen 64`.

Reading: the rule does what it should on both machines. On SNG2 (8480L) the update+flush time hardly depends on N_delay between 16 and 128
(the sweep differences of section 2 between N_delay values come mostly from stab and meas, which do not depend on N_delay: run-to-run
drift of ~5-10 % between jobs), so the timing keeps n0 and costs nothing measurable. On melmac (EPYC 9745) the flush is memory-bound on
a full node and the timing picks 64-128. Jobs 570124 (Kondo, first try) and 570195 (Kondo part) hit the 59 min limit (file writes, 6.).

## 4. Change (commit 8d84b0de on CM; 3af1ae4c is the same change on the CPU line, used for the timings)

- `QMC_runtime_var`: default `N_delay = -1` (was 0); `default_parameters_generic.py` the same. The Start templates of CM set no
  N_delay (on the CPU line 3af1ae4c also sets `N_delay = -1` in Start, Start_PP and Start_Tempering).
- `lowrank_update_mod`: candidates {n0/2, n0, 2 n0, 4 n0} (`TUNE_NCAND_MAX = 4`, was 3), each through the static clamp; arrays sized
  for 4 n0 (Kondo L=24: X, Y 1152 x 128 x 16 B each); header text.
- `Documentation/lowrank.tex`: default, four candidates, reason.
- Results: default `Sequential_scheme` stays "standard", so the default path is bitwise identical. Delayed/submatrix/auto without an
  explicit N_delay: same chain up to roundoff (N_delay changes only the summation order; the timing picks per run).

## 5. Tests

| what | where | result |
|---|---|---|
| GNU noMPI build + ctest -j8 | melmac, 8d84b0de (CM) | 57/57 pass (36-lowrank-unit, -pending, -capacity, lowrank-compare-schemes) |
| GNU MPI build + ctest -j8 | melmac, 8d84b0de | 57/57 pass |
| compare_schemes.py --quick --n-delay 0 3 -1 | melmac, 8d84b0de | 84 scenario/scheme runs, 0 failed (quick runs < 3 sweeps: no timing decision; the decision path is covered by test 36) |
| same on the CPU line | melmac, 3af1ae4c | noMPI 118/118, MPI 109/109, compare_schemes 84/84 |
| convention checks | melmac, 8d84b0de | USE ONLY pass, implicit SAVE pass; "no direct BLAS/LAPACK" fails on CM in 6 files this change does not touch (mymats_mod, cgr1, cgr2_2, udv_state, upgrade_mod): pre-existing on CM (the CPU line has the wrappers) |
| fork CI | cm/feat/p2-14-cpu-submatrix | run on the push of the feat branch (id in the manager message) |

Unit test 36 changes: four candidates in the round-robin and the decision line, capacity 4 n0.

## 6. Findings on the way

- **C (cosmetic/performance, not code of this task):** 112 serial runs writing the text `confout_0` (466 kB each) at the same time to
  `/hppfs` took > 50 min (job 570124 hit the time limit after a 4-minute bin). Node-local run directories avoid it. Affects only
  benchmark layouts with many serial processes; production uses the HDF5 build. Not added to KNOWN_ISSUES (not a code bug); the
  manager may want a line in LESSONS.
- The template value `ham_V = 4` with tV N_SUN = 1 stops with "Unstable matrix" at L = 16, beta 4 (Nwrap 10); benchmarks used V = -1.

## 7. Not done / not measured

- Submatrix block form for non-diagonal vertices (item 3): skipped by the owner's rule, numbers above.
- Kondo L=12/16, tV L=16/32 on SNG2; MPI layout (112 ranks of one MPI run) on SNG2; any GPU path (untouched).

## 8. Suggested LEVERAGES row (for the manager at merge)

| Timed automatic N_delay as default, candidates up to 4 n0 | full CPU node, Kondo L=24 s/sweep: melmac EPYC 9745 94.3 -> 91.2 (-3 %, timed rule picks 64); SNG2 2x8480L 99.0 -> 99.5 (no change, keeps n0). Fixed N_delay 16 -> 64 on melmac: 110 -> 85 | Kondo Bilayer_square, beta 4, 92/112 serial copies | P2.14, 8d84b0de | measured | yes, small: machines with a memory-bound flush on a full node |
