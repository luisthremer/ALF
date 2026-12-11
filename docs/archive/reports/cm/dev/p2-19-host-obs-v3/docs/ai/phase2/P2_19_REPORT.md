> Archived copy (#200, 2026-12-11) of docs/ai/phase2/P2_19_REPORT.md from tag archive/cm/dev/p2-19-host-obs-v3, commit f6d7c04c42c47dd0a0c0d10ef37d0d34c837ed66, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# P2.19 report: the host paths left after P2.18 (cards G15, G16, G17)

Branch `cm/dev/p2-19-host-obs-v3` / `cm/feat/p2-19-host-obs-v3` from `cm/feat/p2-18-all-models-v2` (owner go, 2 Dec 2026). One section per card.

## G15: Calc_Fl reconstruction, Plain_Vanilla, Z2_Matter onto the general device layer

Status: **partial** (Calc_Fl and Plain_Vanilla done; Z2_Matter: observables stay host by the manager's decision of 3 Dec, measurements below).

### Done (ce9c9b87 on cm/feat/p2-19-host-obs-v3, rebased onto cm/feat/p2-18-all-models-v2 032e5390; first commit there: b9630c88, the acceptance file `testsuite/gpu_reference/acceptance/218.json`, D6 rule 3)

- `obs_dev_recon`: a model states its `GR_reconstruction` / `GRT_reconstruction` in one of two forms, the copy
  `G_r = op(G_c)` or the particle-hole form `G_r(i,j) = delta_ij - s_i s_j op(G_c(j,i))` (tau: `G0T_r(i,j) = -s_i s_j op'(GT0_c(j,i))`,
  `GT0_r(i,j) = -s_i s_j op'(G0T_c(j,i))`), op / op' = conjg or not, per equal time and tau. `gpu_obs_mod` then measures Calc_Fl
  runs on the device: computed flavour (Symm or copy), then `k_recon_eq` / `k_recon_tau` into the other flavour, in the order of
  TAU_M (Symm first, reconstruction after; G00 only when it changed). Both stock rules fit: Plain_Vanilla (parity sign = product
  of sublattice signs, checked pair by pair at registration; copy for U < 0) and Spin_Peierls (orbital signs).
- Registration options `latt0 = .false.` (no background term) and `factor` (real output factor) for hand-coded correlations
  that differ from the predefined ones only in these points.
- Hubbard_Plain_Vanilla describes its `Obser` / `ObserT` (Green, SpinMz without background, Den; tau Green x N_FL; Kin, Pot,
  Part, Ener as Wick terms) and both reconstruction rules. Equal time and tau on the device, in both Calc_Fl modes.

Tests: GPU=host full `gpu_e2e.py` PASSED and ctest 179/179 (ae8b32b7 and 1e5b7107, the same change on earlier -v2 tips; CI 47087623833 and 47094521416, both 43/43); NOOBS (device vs host observables, same chain): pv-half 3.2e-14,
pv-negU 3.6e-14; `fault-obs-pv` seen; GPU=none bitwise identical (7 models). Not run yet: A30, Max 1550, CI, review.
Speed: not measured yet (D5 open for this card).

### Still on the host

| Case | Why | What it needs |
|---|---|---|
| Z2_Matter (N_FL 1, N_SUN 2) | `Obs_scal(4)`, `Obs_eq(1)`, `Obs_eq(5)` multiply G with the Z2 fields of the slice: site weights (Isigma; star_sigma_x x tau_x) and pair weights tau_x_c x star_sigma_x_c that do not factorise | host-computed weights uploaded per measurement (N or N^2 reals, field-only), a weighted Green and per-site weighted Wick terms, one pair kernel ((1-2g_ii)(1-2g_jj) + 4 g_ij gr_ij)^2 x W(I,J); Obser computes the weights before `obs_dev_obser` |
| Spin_Peierls without SU(2) (Calc_Fl, N_FL 2) | its SpinSUN and dimer kinds have device kernels for N_FL 1 only | N_FL 2 variants of the two kinds; the reconstruction rule itself fits `obs_dev_recon` |

### Z2_Matter measured before building (A30, binary 9f24d671)

L = 16, beta 2, Ltau = 1, 10 sweeps, 2 bins: GPU path 178 s, CPU path (`ALF_GPU_DISABLE=1`, same host) 60 s. The info file shows the
update path as the cost: per-vertex device updates with a host decision each (ratio-block D->H 820000 elements, field H->D 399447
scalars). The measurement side is 780 copies of G (0.8 GB) plus the host `Obser` (O(N^2) field weights per measurement, N = 256,
about 10 ms each): at most ~8 s of the 178 s (estimate; a control run without equal-time measurements, LOBS_ST > LOBS_EN, stopped at
start-up). A device port of the field-weighted observables cannot bring Z2 to D5; proposed to the manager: Z2 observables stay host
(this exception), plus a card "Z2_Matter update path on the device" for the update worker (P2.20).
