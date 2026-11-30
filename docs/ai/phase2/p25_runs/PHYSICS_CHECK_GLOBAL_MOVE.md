# Physics check of the Hubbard `Global_move` for discrete fields (feature rf-intel2, commit a4abb9f4)

The p25 / p26 cases compare the GPU path with the CPU path of the same binary; they cannot catch a wrong move. This check uses a
**GPU=none (CPU) build** (melmac, GNU, commit d07f66d4 tree) and compares the move against runs without it and against ED.
Script: `physics_check_global_move.py <src> <work> [nbin]` (`ana.out` jackknife errors, z = |a - b| / sqrt(ea^2 + eb^2), the first bin is dropped by `ana.out`).
The move: pick a random site, flip every field of that site along the time direction, `f -> -f` (an involution, T0 ratio 1).

## Verdict: no disagreement. Largest z = 1.74 over all observables and pairs; the chain agrees with ED (0.29 sigma).

## (1) Global_moves off / on, same total sweeps (100 per bin), independent random streams, U = 4, beta = 4, dtau = 0.1
Columns: `Global_moves = .F.` | `.T.` with `N_Global = 1` | `.T.` with `N_Global = 4` (z against the off run). 400 bins unless stated.
`Pot` is the interaction energy, `Den(0)` the density correlation at R = 0 (it carries the double occupancy), `SpinZ(0,0)` = 1 - Den(0) here.


| observable | off | on N_Global=1 | z | on N_Global=4 | z |
|---|---|---|---|---|---|
| Ener | -12.86247 +- 0.00654 | -12.85617 +- 0.00617 | 0.70 | -12.86650 +- 0.00946 | 0.35 |
| Pot | 8.15387 +- 0.00643 | 8.16063 +- 0.00633 | 0.75 | 8.14201 +- 0.00926 | 1.05 |
| Den(0) | 0.25481 +- 0.00020 | 0.25502 +- 0.00020 | 0.75 | 0.25444 +- 0.00029 | 1.05 |
| SpinZ(0,0) | 0.74519 +- 0.00020 | 0.74497 +- 0.00020 | 0.78 | 0.74556 +- 0.00029 | 1.06 |
| SpinZ(1,0) | -0.19462 +- 0.00204 | -0.19223 +- 0.00189 | 0.86 | -0.19504 +- 0.00167 | 0.16 |
| S(pi,pi) | 2.57718 +- 0.03152 | 2.55238 +- 0.02892 | 0.58 | 2.60353 +- 0.02585 | 0.65 |

acceptance of the global move: N_Global=1: 0.2917, N_Global=4: 0.2912; largest z = 1.06 (OK, < 2)
### Hubbard 4x4, Mz = F (type-2 fields)

| observable | off | on N_Global=1 | z | on N_Global=4 | z |
|---|---|---|---|---|---|
| Ener | -12.79544 +- 0.03090 | -12.84454 +- 0.03021 | 1.14 | -12.82663 +- 0.02249 | 0.82 |
| Pot | 8.23619 +- 0.03183 | 8.17672 +- 0.03035 | 1.35 | 8.19012 +- 0.02308 | 1.17 |
| Den(0) | 0.25738 +- 0.00099 | 0.25552 +- 0.00095 | 1.35 | 0.25594 +- 0.00072 | 1.17 |
| SpinZ(0,0) | 0.74262 +- 0.00099 | 0.74448 +- 0.00095 | 1.35 | 0.74406 +- 0.00072 | 1.17 |
| SpinZ(1,0) | -0.19258 +- 0.00061 | -0.19374 +- 0.00055 | 1.42 | -0.19365 +- 0.00041 | 1.45 |
| S(pi,pi) | 2.55800 +- 0.00906 | 2.57747 +- 0.00777 | 1.63 | 2.57687 +- 0.00602 | 1.74 |

acceptance of the global move: N_Global=1: 0.4646, N_Global=4: 0.4663; largest z = 1.74 (OK, < 2)
Type-2 pair repeated with 1500 bins and other random streams (the first type-2 pair had z up to 1.74 on S(pi,pi), all in the same direction):


| observable | off | on N_Global=1 | z | on N_Global=4 | z |
|---|---|---|---|---|---|
| Ener | -12.83521 +- 0.01849 | -12.81565 +- 0.02135 | 0.69 | -12.86418 +- 0.03450 | 0.74 |
| Pot | 8.18562 +- 0.01884 | 8.19744 +- 0.02177 | 0.41 | 8.15194 +- 0.03466 | 0.85 |
| Den(0) | 0.25580 +- 0.00059 | 0.25617 +- 0.00068 | 0.41 | 0.25475 +- 0.00108 | 0.85 |
| SpinZ(0,0) | 0.74420 +- 0.00059 | 0.74383 +- 0.00068 | 0.41 | 0.74525 +- 0.00108 | 0.85 |
| SpinZ(1,0) | -0.19350 +- 0.00032 | -0.19357 +- 0.00036 | 0.16 | -0.19416 +- 0.00055 | 1.04 |
| S(pi,pi) | 2.57683 +- 0.00487 | 2.57578 +- 0.00519 | 0.15 | 2.58533 +- 0.00885 | 0.84 |

acceptance of the global move: N_Global=1: 0.4633, N_Global=4: 0.4652; largest z = 1.04 (OK, < 2)

## (2) Chain of `testsuite/test_vs_ed` (hubbard_finT_chain) with the move on
| dtau | Ener |
|---|---|
| 0.0500 | -1.47437 +- 0.00170 |
| 0.1000 | -1.47781 +- 0.00176 |
| 0.1429 | -1.48311 +- 0.00176 |
| 0.1818 | -1.48983 +- 0.00177 |
| 0.2000 | -1.49265 +- 0.00176 |

extrapolated E0 = -1.47303 +- 0.00141, ED = -1.47261997, delta = -0.00041 (0.29 sigma); criteria |delta| < 0.001, < 3 sigma: OK

Time-displaced pair (Ltau = 1, NSweep = 50):
| observable | off | on N_Global=1 | z | on N_Global=4 | z |
|---|---|---|---|---|---|
| Ener | -12.86952 +- 0.00921 | -12.85143 +- 0.00903 | 1.40 | -12.86549 +- 0.00802 | 0.33 |
| Pot | 8.15464 +- 0.00940 | 8.15750 +- 0.00864 | 0.22 | 8.15640 +- 0.00841 | 0.14 |
| Den(0) | 0.25483 +- 0.00029 | 0.25492 +- 0.00027 | 0.22 | 0.25489 +- 0.00026 | 0.14 |
| SpinZ(0,0) | 0.74516 +- 0.00029 | 0.74508 +- 0.00027 | 0.20 | 0.74511 +- 0.00026 | 0.11 |
| SpinZ(1,0) | -0.19477 +- 0.00293 | -0.19450 +- 0.00279 | 0.07 | -0.19637 +- 0.00229 | 0.43 |
| S(pi,pi) | 2.59728 +- 0.04516 | 2.58396 +- 0.04304 | 0.21 | 2.60873 +- 0.03690 | 0.20 |
| SpinZ_tau(pi,pi) | 7.60825 +- 0.18823 | 7.57469 +- 0.18076 | 0.13 | 7.69819 +- 0.15287 | 0.37 |

acceptance of the global move: N_Global=1: 0.2913, N_Global=4: 0.2911; largest z = 1.40 (OK, < 2). (The second fit column of `ana.out` for the tau observable is the imaginary part, 0 +- 0, and is not compared.)
## Reading
- The move is accepted 29 % (type 1) and 46 % (type 2) of the time; with N_Global = 1 and 4 the acceptance per move is the same, so the moves are
  independent proposals as they should be.
- Energy, double occupancy (Pot, Den, SpinZ(0,0)), SpinZ(1,0), S(pi,pi) and one tau observable (`SpinZ_tau` at k = (pi,pi)) agree with the runs
  without the move within 2 sigma; Pot, Den(0) and SpinZ(0,0) are one observable (the same z), so there are fewer independent checks than rows.
- The chain extrapolates to the ED energy (-0.00041 +- 0.00141) with the move on (criteria of `analysis.py`: |delta| < 0.001 and < 3 sigma).
