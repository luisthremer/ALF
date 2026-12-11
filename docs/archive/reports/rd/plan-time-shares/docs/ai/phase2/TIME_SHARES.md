> Archived copy (#200, 2026-12-11) of docs/ai/phase2/TIME_SHARES.md from tag archive/rd/plan-time-shares, commit 1d4f5b541c8a7d916d147c270c9cf574701752d2, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# Time shares per model on a SuperMUC-NG Phase 2 GPU node (plan step 2, 3 Dec 2026)

Question: where does the time go per sweep, per model, now that P2.18 (device measurements for all models) and exclusive core pinning
(P2.21) are in? The new Phase 2 plan is ranked by these measured shares, not by estimates.

## Setup

- Code: P2.18 fixes `9f24d671` (branch `cm/dev/p2-18-all-models`; its tip 39dde733 only adds docs), `PP GPU=intel HDF5` build, new
  cluster directory per task and commit (L8). Nothing existing touched.
- Node: 1 SuperMUC-NG Phase 2 GPU node (4x Max 1550 = 8 tiles), exclusive, test partition; layout w4t3 (32 ranks, 3 threads), exclusive core
  pinning (`pin.sh` default of P2.21, 06a32c58), beta 4, Dtau 0.1, NSweep 1, `Sequential_scheme=auto`, N_delay 64, one run per case.
- Cases: Hubbard (N_Phi = L^2/2, U = 5.25), Kondo (bilayer, J_K = 2), t-V (V = -1), Spin_Peierls (U = 1.5, lambda = 0.1), each L = 24 and 40,
  Ltau 0 and 1; projector (Hubbard, Theta 2) L = 24 Ltau 1. 4-6 timed bins at L = 24, 3-4 at L = 40, first bin dropped (JIT, set-up).
- Machine log: lines added (11:09-11:44 CET, exclusive nodes, no overlap with other timed jobs on the same nodes).

## Method and its limits (read before quoting)

The code has timers only for the update phase (`ALF_GPU_UPROF`, needs `ALF_GPU_DEBUG=1`); stabilisation, tau pass, measurements and I/O have none,
and this step may not change code. Two things were used instead:

1. **Plain runs, no timers, host stack sampling.** Every ~0.2 s `eu-stack` takes the call stack of the main thread of two ranks (tile 0 and
   tile 4). Each sample is classified by the call chain (script `shares.py`) and counted only inside the timed window (after bin 1). A share
   is the fraction of samples; error about +-sqrt(p(1-p)/n) (n in the last column; n < 100 means +-5 points or worse: Hubbard L24 Ltau 0 and 1).
   Sampling one rank slows it a little; the two sampled ranks are of 32, bin times agree with the runs of P2.21 (Hubbard L24 Ltau 0: 76291 vs
   78301 sweeps/h, L40: 8269 vs 8259).
2. **UPROF runs** (`ALF_GPU_DEBUG=1 ALF_GPU_UPROF=1`, no sampling): phase timers of the update path with device syncs. Bin times equal
   the plain runs within 1 % (Kondo, t-V, Spin_Peierls) so the syncs did not change the speed; per-sweep seconds are totals of rank 0 divided by the
   number of bins and include the warm-up bin (a few % too high).
3. **xpu-smi** EU Active / Stall / Idle, mean over the 4 cards (8 tiles) during the timed window.

**What the classes mean.** A share is host time spent in that phase, including the time the host waits for the device inside it (the device
is asynchronous; waiting is where the host sits when the device is the bottleneck). "sync wait" is the share of samples whose stack contains a
Level Zero / SYCL synchronise or spin-wait frame, in any phase. Mapping: update = site/vertex-block/low-rank updates; site wrap = wraps
inside the update path (`nd_wrap`, `site_wrap`, hopping kernels); flush = low-rank flush and observable flush; stab = stabilisation incl. the
stabilisation inside the tau pass; tau pass = time-displaced propagation (device `gpu_tau_pass`, or the host `tau_p_mod` pass); meas device =
equal-time and tau measurement kernels; meas host = Hamiltonian observable code on the host; MPI reduce + HDF5 = bin reduction (includes
waiting for the slowest rank) and file writes. **host MKL (unattributed)**: samples inside MKL BLAS kernels where the unwinder loses the
caller; from the other samples they are the host part of the device QR in stabilisation (`dev_zgeqrf` -> `zgemm`/`zgemv`), so read
"stab + host MKL" together for Hubbard and Kondo.

## 1. Time shares (% of host time per sweep)

Sweeps per node-hour = 32 x 3600 / (bin time + I/O per bin / 10), as production writes one bin per 10 sweeps.

| Case | s/sweep (bin) | sweeps/node-h | update | site wrap | flush | stab | tau pass | meas device | meas host | MPI reduce + HDF5 | host MKL (unattributed) | sync wait (of all) | EU active/stall/idle % | samples |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hubbard L24 Ltau 0 | 1.51 | 76291 | 9 | 0 | 0 | 41 | 0 | 15 | 0 | 0 | 35 | 24 | 15 / 12 / 72 | 34 |
| Hubbard L40 Ltau 0 | 13.93 | 8269 | 10 | 4 | 1 | 27 | 0 | 30 | 0 | 4 | 25 | 53 | 40 / 14 / 47 | 355 |
| Hubbard L24 Ltau 1 | 3.33 | 34563 | 3 | 5 | 1 | 44 | 5 | 15 | 0 | 0 | 27 | 44 | 15 / 12 / 73 | 75 |
| Hubbard L40 Ltau 1 | 29.27 | 3935 | 5 | 2 | 0 | 32 | 2 | 30 | 0 | 4 | 24 | 53 | 39 / 12 / 49 | 736 |
| Hubbard projector L24 Ltau 1 | 8.31 | 13858 | 4 | 2 | 0 | 4 | 81 | 2 | 0 | 0 | 5 | 8 | 4 / 4 / 91 | 386 |
| Kondo L24 Ltau 0 | 5.49 | 20984 | 43 | 5 | 0 | 24 | 0 | 13 | 0 | 0 | 15 | 67 | 21 / 13 / 66 | 129 |
| Kondo L40 Ltau 0 | 59.95 | 1922 | 45 | 2 | 0 | 16 | 0 | 23 | 0 | 4 | 10 | 79 | 47 / 18 / 35 | 1528 |
| Kondo L24 Ltau 1 | 9.38 | 12274 | 28 | 1 | 0 | 24 | 2 | 21 | 0 | 4 | 19 | 59 | 25 / 14 / 61 | 392 |
| Kondo L40 Ltau 1 | 103.20 | 1116 | 26 | 1 | 0 | 23 | 2 | 32 | 0 | 5 | 10 | 74 | 52 / 15 / 33 | 2610 |
| t-V L24 Ltau 0 | 5.49 | 20984 | 89 | 0 | 0 | 7 | 0 | 3 | 0 | 0 | 1 | 93 | 9 / 11 / 80 | 129 |
| t-V L40 Ltau 0 | 26.54 | 4340 | 79 | 1 | 0 | 8 | 0 | 5 | 0 | 1 | 6 | 85 | 28 / 15 / 57 | 702 |
| t-V L24 Ltau 1 | 6.53 | 17636 | 75 | 1 | 0 | 7 | 3 | 4 | 0 | 3 | 7 | 79 | 9 / 12 / 79 | 286 |
| t-V L40 Ltau 1 | 35.17 | 3275 | 60 | 1 | 0 | 14 | 3 | 11 | 0 | 2 | 9 | 79 | 31 / 16 / 53 | 902 |
| Spin_Peierls L24 Ltau 0 | 20.67 | 5573 | 13 | 78 | 0 | 2 | 0 | 3 | 2 | 1 | 2 | 50 | 9 / 17 / 74 | 476 |
| Spin_Peierls L40 Ltau 0 | 89.04 | 1294 | 25 | 62 | 0 | 2 | 0 | 3 | 5 | 1 | 2 | 63 | 23 / 23 / 54 | 2214 |
| Spin_Peierls L24 Ltau 1 | 24.64 | 4675 | 12 | 64 | 0 | 3 | 0 | 3 | 15 | 2 | 1 | 46 | 8 / 15 / 77 | 1030 |
| Spin_Peierls L40 Ltau 1 | 130.87 | 880 | 16 | 41 | 0 | 3 | 0 | 5 | 33 | 0 | 2 | 44 | 18 / 17 / 66 | 3429 |

I/O per bin (HDF5 write of one bin) is 0.00-0.24 s (Ltau 0: 0.00-0.03 s) at every case, 0.2 % of a bin or less; it is not a cost.

## 2. Update path in detail (UPROF runs, seconds per sweep, rank 0)

| Case (UPROF run) | s/sweep | seq. updates | hopping+place wraps | k_vertices | flush GEMMs | gather+scatter+host proposals+misc | sub blk_begin | sub blk_end | sub slice flush |
|---|---|---|---|---|---|---|---|---|---|
| L24 hub Ltau0 | 1.50 | 0.32 | 0.14 | 0.00 | 0.00 | 0.00 | 0.12 | 0.12 | 0.01 |
| L24 hub Ltau1 | 3.31 | 0.24 | 0.14 | 0.00 | 0.00 | 0.00 | 0.12 | 0.04 | 0.01 |
| L24 hubp Ltau1 | 8.17 | 0.44 | 0.26 | 0.00 | 0.00 | 0.00 | 0.23 | 0.07 | 0.02 |
| L24 kondo Ltau0 | 5.49 | 2.98 | 0.13 | 1.80 | 0.89 | 0.29 | 0.00 | 0.00 | 0.00 |
| L24 kondo Ltau1 | 9.36 | 2.96 | 0.12 | 1.79 | 0.89 | 0.29 | 0.00 | 0.00 | 0.00 |
| L24 sp Ltau0 | 20.87 | 19.10 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| L24 sp Ltau1 | 24.76 | 18.88 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| L24 tv Ltau0 | 5.47 | 5.12 | 0.06 | 3.50 | 1.14 | 0.48 | 0.00 | 0.00 | 0.00 |
| L24 tv Ltau1 | 6.52 | 5.08 | 0.06 | 3.49 | 1.09 | 0.49 | 0.00 | 0.00 | 0.00 |
| L40 hub Ltau0 | 13.80 | 1.75 | 0.84 | 0.00 | 0.00 | 0.00 | 1.30 | 0.17 | 0.10 |
| L40 hub Ltau1 | 29.12 | 1.73 | 0.83 | 0.00 | 0.00 | 0.00 | 1.28 | 0.18 | 0.10 |
| L40 kondo Ltau0 | 60.57 | 27.08 | 1.22 | 6.58 | 18.68 | 1.81 | 0.00 | 0.00 | 0.00 |
| L40 kondo Ltau1 | 103.93 | 27.26 | 1.21 | 6.63 | 18.78 | 1.83 | 0.00 | 0.00 | 0.00 |
| L40 sp Ltau0 | 89.78 | 80.39 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| L40 sp Ltau1 | 130.68 | 81.17 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| L40 tv Ltau0 | 26.47 | 20.89 | 0.29 | 9.86 | 9.05 | 1.97 | 0.00 | 0.00 | 0.00 |
| L40 tv Ltau1 | 35.22 | 20.65 | 0.30 | 9.71 | 8.99 | 1.95 | 0.00 | 0.00 | 0.00 |

("seq. updates" contains the vertex-block work: k_vertices + flush GEMMs + gather/scatter; hopping+place wraps is outside it. For Spin_Peierls
the vertex-block path shows no sub-timers: the whole update is one timed block.)

## 3. What the shares say (ranking material for the plan)

1. **Hubbard: stabilisation is the biggest item.** Stab 27-44 % plus host MKL 24-35 % (the host QR inside it): together about 60-75 % at L24
   and 50-55 % at L40; measurements on the device are the next block (15 % at L24, 30 % at L40); updates are only 3-10 %. The submatrix update
   work is small (UPROF: 0.3 s of 1.5 s at L24). So for Hubbard the gain is in the stabilisation (host QR / decompose) and in the
   measurement kernels, not in the updates.
2. **t-V: update is 60-89 %, and in the update the flush GEMMs are 22-43 % and k_vertices 47-68 %** (UPROF: L40 Ltau 0 20.9 s update of which
   k_vertices 9.9 s, flush GEMMs 9.1 s; L24: 3.5 / 1.1 s). The host sits in a sync wait for 79-93 % of the time at L24: the GPU is the
   bottleneck, but its EU activity is only 9 % (L24) to 31 % (L40): the kernels are latency/launch-bound, not throughput-bound.
3. **Kondo: update 26-45 % (flush GEMMs are 69 % of the update at L40: 18.7 of 27.1 s), stab 16-24 %, device measurements 13-32 %**, host
   MKL 10-19 % (QR). At Ltau 1 the tau pass costs 2 % propagate + 13 % stab + 13-18 % measure inside the tau pass (see table: in
   the table those are added to stab and meas device).
4. **Spin_Peierls: slowest model by 4-15x and almost all update + wrap: 75-91 % (site wraps alone 41-78 %), 1.3k sweeps/h at L40.** UPROF: the
   sequential updates are 19.1 of 20.9 s (L24) and 80.4 of 89.8 s (L40); UPROF shows no vertex-block sub-timers for it (it does not use that path; the reason was not checked). At Ltau 1 the Hamiltonian observable code on the host inside the tau pass is another 15-33 %.
5. **Projector (Hubbard, Theta 2, L24 Ltau 1): 81 % of the time is the host tau pass** (`tau_p_mod`), no device tau for projector; 13858
   sweeps/h at L24 against 34563 for the finite-T Ltau 1 case. This is a host fallback (L3) with a measured cost.
6. **Measurements on the device are a real cost wherever the model is fast:** 15-30 % (Hubbard), 13-32 % (Kondo), up to 11 % (t-V).
7. **MPI bin reduce is 4-5 % at L40 for Hubbard/Kondo** (it includes waiting for the slowest rank, so it is load imbalance as much as
   reduction). **I/O is not a cost.**
8. **Sync wait** (host blocked on the device) is 24-53 % for Hubbard, 59-79 % for Kondo, 79-93 % for t-V, 44-63 % for Spin_Peierls, 8 %
   for the projector: the earlier estimate of 20-30 % holds only for Hubbard L24; for t-V and Kondo it is 60-90 %, which is a statement that
   these models wait for the device (launch/latency-bound kernels), not that the host is idle by choice.
9. **GPU activity.** EU active is 8-21 % at L24 and 17-52 % at L40; EU idle 33-80 %. L40 uses the cards better than L24. Nothing is above 52 % active.

## 4. The shared 5.50 s bin (card P2.22), noted, not chased

Kondo and t-V at L24 Ltau 0 both take **5.49 s per sweep, in every bin (5.48-5.52)**, in the plain and UPROF runs and also in P2.21, although
their composition differs (t-V: 89 % update, Kondo: 43 % update + 24 % stab + 13 % measurements; UPROF update 5.12 s vs 2.98 s). It could be
coincidence of two sums, but a common floor would explain it. Other L24 cases show no such value (Hubbard 1.51, Spin_Peierls 20.7).
If it is a floor (e.g. a fixed per-sweep device or runtime cost), the t-V L24 Ltau 0 update numbers above would hide it. To test, run t-V and Kondo
at a smaller L (L = 12, 16) and check whether the bin time stays near 5.5 s.

## 5. Not covered / caveats

- One run per case; the stack shares carry sampling error (n column), the Hubbard L24 rows (n = 34, 75) only +-5-8 points.
- Two ranks sampled of 32, main thread only (the 3 OpenMP threads per rank are not sampled); work on the host threads while the main thread
  waits (e.g. host MKL on the team) shows up under whatever the main thread was doing.
- The Hubbard host MKL attribution to the QR is inferred from the other samples, not directly measured; a proper split needs timers in
  `gpu_stab_mod` (opt-in, off by default, L6 compatible), which is a plan item, not part of this step.
- Projector run uses Theta 2 with beta field 4 (as in the harness `mk.py`).
- Layout w4t3 only (the production layout); other layouts not repeated.

## Files

`docs/benchmarks/plan_time_shares/`: `ts_run.sh` (run harness, copy of the P2.21 `run_set.sh` with stack sampling), `sampler.sh`, `lists/`
(case lists A = plain, B = UPROF), `stk.py`, `shares.py`, `uprof.py` (analysis), `shares_plain.csv`, `uprof.csv` (all numbers). `pin.sh`,
`mk.py`, `watch.py`, `env_intel_pvc.sh` unchanged from P2.21 (`docs/benchmarks/p2_21/`). Cluster run directory: new, named
`P2TS_<commit>` under the scratch area; two jobs of the first submission failed on a script syntax error before any run
(logs kept in `failed_first_try`), the second submission is the data above.
