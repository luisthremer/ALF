# Findings and ideas, Phase 2 (one place)

Owner (2026-12-03): "Note down all important ideas/findings somewhere." This is that place. One entry per finding or idea:
date, what was found (with the number and where it was measured), where the evidence is, and what follows (card / rule).
The manager adds entries at every report; workers may append. Entries are not deleted; when one is overtaken, add a line below it.
Owner ideas from the chat also go to `manager_tools/IDEAS.md` (owner inbox).

Speeds are GPU node (4x Max 1550, SuperMUC-NG Phase 2) / CPU node (2x Xeon 8480), beta 4, unless said otherwise.

## A. Findings (measured)

| Date | Finding | Evidence | Follows |
|---|---|---|---|
| 2026-12-02 | Before P2.18 the device tau pass was switched off for every model without device tau observables (gate `gpu_obs_tau_active`): Kondo Ltau1 ran 86 % of its sweep in the host tau pass (0.54x CPU node). | P2_17_INVENTORY.md (cm/dev/p2-17-residency) | LESSONS L1; P2.18 |
| 2026-12-02 | P2.18 (device tau pass for all models + general device measurement layer) at L24: Kondo Ltau1 0.54 -> 4.18x, tV Ltau1 0.39 -> 1.22x, tV Ltau0 0.54 -> 0.89x, Kondo Ltau0 3.19x (unchanged), Spin_Peierls Ltau1 0.096 -> 0.15x. | P2_18_REPORT.md sec. 4 (cm/dev/p2-18-all-models), jobs 570024-28 / 570039-43 | cards G15-G19 |
| 2026-12-02 | The tau pass is one shared routine (`gpu_tau_pass`); what differs per model is only the observables (ALF design: model `ObserT` calling shared `Predefined_Obs_*`). P2.18 still needs a 19-36 line device description per model in `Alloc_obs`. | gpu_tau_mod / obs_dev_mod on cm/dev/p2-18-all-models | idea B3 |
| 2026-12-02 | P2.18 numerics review: formulas correct; one G14-class site (stale G H->D on nvfortran, `gpu_obs_mod.F90:479`) plus five unverified sites in update/langevin/stab/tau; evidence was from an older commit; NOOBS file-scale threshold loosened after a failing number (harmless in size, no negative control). Fixes 9f24d671. | NOTES.md 2026-12-02 ~23:30 | rule D6 |
| 2026-12-02 | t-V walker batching prototype (stand-alone): update 8.8/5.3/3.6/2.7x faster on Max 1550 at L16/24/32/40 with 64-128 walkers per tile, delayed block flush + K factors (L>=32), wrap matrices on the device; A30 17/7.5/4.3/2.9x. Correct to 9e-14. | TV_BATCH_PROTO.md sec. 7 (rd/tv-max-speed 7e42754b) | card G18b |
| 2026-12-02 | Spin_Peierls on the vertex-block kernel (G19a): GPU node 3.0-4.4x faster, still 0.45x CPU node at L24. Its L24 Ltau1 sweep is ~59 % tau pass, ~25 % update: the update alone caps it at ~0.6x. Hypothesis (not measured): the host phonon tau correlation `Obs_tau(2)`, O(N^2 nb^2 Ltrot) per slice. | P2_20_REPORT.md (cm/dev/p2-20-vertex-speed a0297cf3) | card G19b |
| 2026-12-02 | tV Ltau0 after P2.18 + G19a: 0.30/0.90/2.78/3.65x at L16/24/32/40: slower than a CPU node only at small L (one walker's update too small for a tile). Scatter change G18a: -2..-4 %, reverted. | P2_20_REPORT.md | card G18b |
| 2026-12-03 | Core pinning was a bottleneck: with W ranks per tile sharing the tile's 14 cores (default) they oversubscribe; one core slice per rank (`PINMODE=excl`) gives 1.35-2x for every model. L24: Kondo Ltau0 3.2 -> 5.2x, Ltau1 4.2 -> 7.2x; tV Ltau0 0.89 -> 1.21x, Ltau1 1.22 -> 1.80x; Hubbard L24 2.1 -> 4.3x, L32 5.1 -> 10.0x, L40 6.9 -> 8.8x. w4t3 best at all L. Now default in pin.sh. | P2_21_QUICK_TUNE.md (rd/p2-21-quick-tune 06a32c58) | card P2.21 |
| 2026-12-03 | With exclusive pinning, Kondo Ltau0 and tV Ltau0 both show exactly 5.50 s per bin (two runs each): a shared fixed cost? | P2_21_QUICK_TUNE.md note 5 | card P2.22 |
| 2026-12-03 | The proposal's Hubbard numbers (e.g. 130555 sweeps/h at L24, w8t1) are far above anything the P2.21 harness gives: different scripts or parameters. Not comparable until checked. | P2_21_QUICK_TUNE.md addendum | open |
| 2026-12-03 | CPU node, clean SNG2: timed N_delay default (candidates up to 4 n0) gives Kondo -5 %, tV -12 % per sweep (melmac had shown -19..-23 %, contaminated). Submatrix form for non-diagonal vertices cannot beat delayed by more than 1-2 % (no site repeats in a block). | P2_14_REPORT.md (worktree, commit 8d84b0de, not yet pushed) | P2.14 |
| 2026-12-03 | GPU switches: ~30 env variables. Tuned/scanned: layouts, streams, schemes, pinning; `ALFSH_*` (asynchronous, fused, prefetch) tuned for Hubbard only and act only in the Intel submatrix block path. Never scanned: `ALF_GPU_VXB_M/_NT` (refused without DEBUG), `ALF_GPU_TL/_TR/_VB/_HOPD` (A30 only). | gpu_state_mod env_allow; this file | idea B2 |

## B. Ideas (not yet measured)

| Date | Idea | Card |
|---|---|---|
| 2026-12-03 | **B1. The Intel block-path tricks as general rules** (owner): asynchronous submission (no host wait between device steps), fused kernels, prefetch, graphs. Today they exist only in the Intel submatrix update (`ALFSH_ASYNCBLK/BLKFUSE/BLKPF`). Make them one backend-level mechanism used by the update (all schemes), the stabilisation and the tau pass: one status buffer per stab point (G4), CUDA/SYCL graphs of a slice (G11), asynchronous queue by default. | G4 + G11, to be widened (new card k-p2-async) |
| 2026-12-03 | B2. One table of all GPU switches (meaning, default, where tested), then scan the untested ones for Kondo/tV; later run-time auto-tune (IDEAS 2026-11-27). | proposed |
| 2026-12-03 | B3. Device observables without per-model descriptions: each `Predefined_Obs_*` routine registers itself when a model calls it, so no model needs device code (P2.17 G1 in full). | proposed |
| 2026-12-02 | B4. Device random numbers by default where faster, plus a switch (debug, tests) that draws them on the CPU, so the byte-identical A/B against the CPU path stays (owner decision). | in G17/G18b/G19 briefs |
| 2026-12-02 | B5. Walker batching per launch in ALF (prototype levers). | G18b (owner go, Sonnet, no merge) |
