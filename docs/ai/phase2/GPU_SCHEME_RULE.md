# Update scheme per model and machine (P2.6.2)

Data: campaign `rd/sim-campaign` 828c3cbd, [`campaign/bench/fastest_scheme.md`](../../archive/reports/cm/dev/p262-scheme/docs/ai/phase2/campaign/bench/fastest_scheme.md) (wall time per run in s; std = standard, dly16 = delayed N_delay 16, sub16 = submatrix N_delay 16).

| machine | model | L | std | dly16 | sub16 |
|---|---|---|---|---|---|
| H100 | Hubbard Mz | 8 / 16 | 0.305 / 1.603 | 0.288 / 0.902 | **0.163 / 0.326** |
| H100 | Kondo | 6 / 8 / 12 | 0.46 / 0.83 / 2.15 | 0.70 / 1.23 / 2.82 | 0.54 / 0.99 / 2.15 |
| H100 | Spin_Peierls | 8 / 12 / 16 | 0.56 / 1.35 / 2.74 | 0.89 / 2.00 / 3.86 | 0.59 / 1.39 / 2.67 |
| H100 | tV | 8 / 12 / 16 | 0.78 / 1.90 / 3.50 | 1.26 / 2.88 / 5.35 | 0.74 / 1.89 / 3.60 |
| MI210 | Hubbard Mz | 8 / 16 / 24 | 4.5 / 24.0 / 112.8 | 2.2 / 8.9 / 20.9 | **0.30 / 0.63 / 1.20** |
| MI210 | Kondo, Spin_Peierls, tV | 8 | **3.49, 1.78, 1.38** | 4.06, 3.40, 5.05 | 3.65, 2.64, 1.87 |

CPU (Helma, melmac): the three schemes lie within 0 to 15 % with no consistent winner, so the CPU rule of `lowrank_update_mod` (auto: submatrix, or delayed with non-diagonal vertices) is unchanged.

## Rule on the GPU path

`Sequential_scheme = "auto"` on the device resolves, once the GPU path is known to be active (`Setup_gpu`, `Lowrank_init(..., on_device = .true.)`):

- every eligible vertex of the sequential range is diagonal (Hubbard-like): **submatrix** (5x on H100, 100x on MI210 against standard);
- a non-diagonal vertex in the range (Kondo, tV, Spin_Peierls): **standard** (equal to submatrix within 5 % on H100, faster on MI210; delayed is the slowest of the three in every such cell).

The info file prints the choice: `Sequential scheme: AUTO -> SUBMATRIX (GPU rule)` or `AUTO -> STANDARD (GPU rule: ...)`. If the GPU path is inactive (refused or `ALF_GPU_DISABLE`), the CPU rule applies. Timed `N_delay = -1` with `auto` stays refused on the device. The N_delay is the usual automatic or fixed one.

Open: H100 Hubbard L24 sub16 is `n/a` in the campaign (unreliable cell); the rule rests on L8/L16 there and on MI210 L8 to L24. Test: `gpu_e2e.py` cases `mz-auto-N4` and `kondo-auto` (info line, `confout` and all other files byte-identical to `mz-submatrix-N4` and `kondo-standard`).
