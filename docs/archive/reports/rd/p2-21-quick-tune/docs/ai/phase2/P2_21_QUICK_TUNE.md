> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_21_QUICK_TUNE.md from tag archive/rd/p2-21-quick-tune, commit 06a32c5882464b0d7f95094ea80e349a5d5cd3fb, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# P2.21 quick tune: Kondo and t-V on a SuperMUC-NG Phase 2 GPU node

Question (owner, 2 Dec): is the untuned layout/settings a bottleneck for Kondo and t-V? Answer: **yes, by 1.35-1.7x, and the cause is
core pinning, not the layout.** Giving every rank its own cores (`PIN=excl`, see below) on the default layout w4t3 raises node
throughput by 1.35x (t-V Ltau 0) to 1.73x (Kondo Ltau 1). No other setting tried helps.

Code and binary: P2.18 head 7cb70415 (`-pp`, GPU=intel, same binary as the P2.18 head numbers; no code change). Harness: the P2.18
sng2 harness (`docs/benchmarks/p2_21/run_set.sh`, a copy extended by a per-line setting list). 1 GPU node = 4x Max 1550 (8 tiles), L = 24,
beta 4, Dtau 0.1, Sequential_scheme auto, N_delay 64, the Hubbard-tuned `ALFSH_*` switches already on (they are the P2.18 default).
One run per setting, 5-10 timed bins (stage 2 default and best: 11), error of sweeps/h about 1-3 %. Test partition, other users' jobs on
other nodes. CPU node numbers: `docs/benchmarks/sng2/README.md` / P2.18 report section 4.

## Result (sweeps per node-hour, GPU node)

| Case | default w4t3 | w4t3 + exclusive pinning | gain | CPU node | GPU/CPU default | **GPU/CPU tuned** |
|---|---|---|---|---|---|---|
| Kondo Ltau 0 | 12917 | **20908** | 1.62x | 4020 | 3.21 | **5.20** |
| Kondo Ltau 1 | 7083 | **12256** | 1.73x | 1692 | 4.19 | **7.24** |
| t-V Ltau 0 | 15467 | **20958** | 1.35x | 17302 | 0.89 | **1.21** |
| t-V Ltau 1 | 11970 | **17631** | 1.47x | 9804 | 1.22 | **1.80** |

t-V Ltau 0 moves from the D5 exception (0.89x) to 1.21x. Default numbers reproduce P2.18 (12814 / 7079 / 15401 / 11989).

## What `PIN=excl` is

`pin.sh` (P2.13 harness) has a mode `PINMODE=excl`: with W ranks on one tile, each rank gets its own slice of the tile's 14 cores
(14/W cores, plus their hyperthreads) instead of all W ranks sharing the same 14 cores. The default (shared) mode oversubscribes the
cores (4 ranks x 3 threads + runtime helper threads on 14 cores). Exclusive slices are a launch/pinning change only.

## Everything tried (sweeps/h; stage 1 = `results_stage1.csv`, stage 2 = `results_stage2.csv`)

| Setting (L=24) | Kondo 0 | Kondo 1 | t-V 0 | t-V 1 |
|---|---|---|---|---|
| w4t3 default (shared cores) | 12917 | 7083 | 15467 | 11970 |
| **w4t3 `PIN=excl`** | **20908** | **12256** | **20958** | **17631** |
| w2t6 shared | 12706 | 7904 | 10704 | 9364 |
| w6t2 shared | 8852 | 5269 | 7591 | 6402 |
| w8t1 shared | 7425 | 4142 (timed out, 1 of 6 bins missing) | 7343 | 6005 |
| w2t6 excl | 14116 | 9037 | 11494 | 10088 |
| w6t2 excl | 14070 | 10031 | 8152 | 7493 |
| w7t2 excl | 14517 | 10359 | 8094 | 7417 |
| w8t1 excl | 14545 | 10202 | 8210 | 7501 |
| w4t3 excl, 2 compute streams per tile (`ZEX_NUMBER_OF_CCS=2`) | 10526 | 7791 | 6325 | 5804 |
| w4t3 shared, 1 compute stream per tile | 5788 | 4097 | 3646 | 3310 |
| `Sequential_scheme=delayed` (w4t3) | 2252 | 1989 | not finished in time | not finished |
| `Sequential_scheme=submatrix` (w4t3) | 3514 | 2892 | not finished in time | not finished |

Notes. (1) w4t3 is best among layouts, with and without exclusive pinning; more ranks per tile (w6, w7, w8) do not help even though
tile utilisation (xpu-smi) rises from 45 % to 80-90 %: the extra utilisation is oversubscription of the compute engines, not progress.
(2) Four compute streams per tile (the harness default) beat 1 and 2. (3) `delayed` and `submatrix` on the GPU are 4-6x slower than
`auto` (= standard with the device vertex-block kernel for Kondo/t-V), confirming the P2.13 design. (4) The `ALF_GPU_VXB_M` and
`ALF_GPU_VXB_NT` switches (vertex-block size and threads) are refused in production runs (need `ALF_GPU_DEBUG=1`), so they were not
scanned; the async/fused `ALFSH_*` switches only act in the submatrix block path and are already at the Hubbard-tuned values.
(5) With exclusive pinning the bin spacing was 5.50 s for both Kondo Ltau 0 and t-V Ltau 0 (6.53 s and 9.40 s for the Ltau 1 cases),
reproduced in two runs each; it agrees with the job wall clock. A common floor of 5.5 s per sweep for two different models is odd and
may point at a shared fixed cost (host side, per-bin synchronisation); worth a look in P2.21/P2.20, not analysed here.

## Not done

L = 32 (not run, budget); N_delay scan (irrelevant for `auto` = standard on the device for these models); several seeds / repeats
(single runs, but the default numbers match P2.18 within 1 %, and the best setting was run twice per case with the same result);
t-V `delayed`/`submatrix` (the timeout of 420 s ended them); correctness of the pinned runs (same chain as default: Precision Green
max values identical per case between default and `excl` runs in `results_stage2.csv`).

## Consequence for the proposal and for P2.21

Use `PINMODE=excl` in the Kondo and t-V production/benchmark layouts now (a pinning wrapper change, no code change). Check the same
pinning for Hubbard (its tuned layout used the shared mode?) before quoting Hubbard numbers: the grant harness `pin.sh` default is
shared. The full tuning card P2.21 should start from w4t3 + excl and look at the 5.5 s floor, L = 32 and L = 40.

## Files

`docs/benchmarks/p2_21/`: `run_set.sh`, `mk.py`, `pin.sh`, `watch.py`, `analyse.py`, `env_intel_pvc.sh`, `template_parameters_RUN_L24.txt`,
`lists/` (the setting lists T_* stage 1, S2_* stage 2), `results_stage1.csv`, `results_stage2.csv`. Cluster run directory: new
directory per task and commit (`P221_<commit>`, L8); nothing existing was touched. Machine log lines added.

## Addendum (3 Dec): exclusive pinning is now the default; Hubbard check

Owner decision: `PINMODE=excl` is the default in `docs/benchmarks/p2_21/pin.sh` (shared mode selectable with `PINMODE=shared`, in
`run_set.sh` lists as `PIN=shared`). The stage 1/2 lists above ran before the change: their "default"/"base" rows are shared mode.

Hubbard, same harness and binary (7cb70415), Max 1550 node, beta 4, Ltau 0, Hubbard grant set (N_Phi=L^2/2, U=5.25, N_delay 64),
one run each (4-7 timed bins). Sweeps per node-hour; CPU node from `docs/benchmarks/sng2/README.md`.

| L | layout | shared | **excl** | gain | CPU node | GPU/CPU shared -> excl |
|---|---|---|---|---|---|---|
| 24 | w4t3 | 39210 | **78301** | 2.00x | 18311 | 2.14 -> **4.28** |
| 24 | w8t1 | 20870 | 43680 | 2.09x | | 1.14 -> 2.39 |
| 32 | w4t3 | 12591 | **24598** | 1.95x | 2465 | 5.11 -> **9.98** |
| 32 | w8t1 | 7175 | 23487 | 3.27x | | 2.91 -> 9.53 |
| 40 | w4t3 | 4786 | **8259** | 1.73x | 942 | 5.08 -> **8.77** |
| 40 | w2t7 (earlier tuned layout) | 6473 | 7695 | 1.19x | | 6.87 -> 8.17 |

Exclusive pinning roughly doubles Hubbard on the GPU node too; w4t3 + excl is best at all three sizes (at L = 40 it replaces w2t7).
Raw: `results_hubbard.csv`, lists `lists/H_L*.txt`; run directory `P221h_<commit>` (new, L8).

Caveats. (1) The proposal's own Hubbard numbers (grant benchmark, w8t1, e.g. 130555 sweeps/h at L = 24) are far above any value here,
shared or excl; this harness/binary does not reproduce them (different parameter set or pinning in the grant harness?). Not
investigated; whoever quotes grant numbers should compare the grant `pin.sh` and `make_params.py` with this harness first.
(2) The best repeat was not run (one run per setting, as requested); the gains are 1.7-2x, far above the 1-3 % run-to-run noise seen
for the default numbers in P2.18. (3) Correctness of excl runs not compared for Hubbard (pinning does not change the chain; for
Kondo/t-V the Precision Green values were identical).
