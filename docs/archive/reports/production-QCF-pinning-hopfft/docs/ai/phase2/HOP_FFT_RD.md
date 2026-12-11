> Archived copy (#200, 2026-12-11) of docs/ai/phase2/HOP_FFT_RD.md from tag archive/production-QCF-pinning-hopfft, commit dbc382162fbe5ff7a099aedfcdd5a81289cbd491, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# Exact hopping in the magnetic Bloch basis (R&D, `ALFRD_HOPFFT=1`)

Branch `production-QCF-pinning-hopfft` (from `production-QCF-pinning-RD` 59a71e84), commits 90ff03f8 (feature),
d7fe6a00 (cherry-pick of 06a8b3e8, parallel `Op_exp`, bit-identical, needed for a fair L = 56 start-up), b457ad83 (bench).
Model: jakob_params (Hubbard, π flux $N_\Phi = L^2/2$, $h_0 = 1$, `Mz = .F.`, `N_FL = 2`, $\Delta\tau = 0.1$).

## Result in one paragraph

The exact $e^{-\Delta\tau T}$ (and $e^{+\Delta\tau T}$, $e^{\mp\Delta\tau T/2}$) is applied as $F^\dagger D F$ with $D$
block diagonal (2 × 2 blocks). Same physics: configurations are **bitwise identical** to the dense path (Mac L = 8, 16, 12 sweeps;
Max 1550 L = 16, 28, 40, 56), observables agree to $\le 9.4\cdot10^{-13}$ relative, Precision Green is not worse.
Per hopping application on the Max 1550 the Bloch chain wins from **L ≈ 26** on (crossover between L = 24 and 28) and is
6.5× faster at L = 56. Per **sweep** the gain is only **1.15–1.3×** (L = 16–56), because the dense hopping is only ~15 % of
a sweep; the rest (updates, stabilisation, measurement) is unchanged. Off by default; the default path is unchanged.

## 1. Derivation from ALF's code

* Sites: `Make_lattice` fills `list(nc,:) = (i1, i2)` with `i1` outer, `i2` inner, $i_{1,2} \in \{-L/2+1,\dots,L/2\}$, so
  site $I-1 = a + L\,b$ with $a$ ($= i_2$, direction $a_2 = y$) fast and $b$ ($= i_1$, $x$) slow: a tensor-product layout.
* Phases (`Generic_hopping`, `Bulk = .T.`, `Phi_X = Phi_Y = 0`): $B = N_\Phi/L^2 = 1/2$,
  $Z = e^{-2\pi i B\,\Delta x\,(y_i+y_j)/2}\,e^{-i\chi}$, $\chi(L_p,X) = -2\pi B\,L_{p,2}X_1$. For $x$ bonds
  ($\Delta x = \pm1$, $\Delta y = 0$) $Z = e^{\mp i\pi y} = (-1)^y$; $y$ bonds have $Z = 1$; the boundary terms give
  $e^{i\pi L n x} = 1$ for even $L$. All phases are real $\pm1$.
* Hence $T$ commutes with translation by 1 along $x$ ($b$) and by 2 along $y$ ($a$): magnetic unit cell of 2 sites.
  With $F_d(k,i) = \delta_{s s'}\,e^{-2\pi i\,q m/(L/p_d)}/\sqrt{L/p_d}$, $k = s + p_d q$, $i = s' + p_d m$, and
  $F = F_b \otimes F_a$, $(p_a, p_b) = (2, 1)$:
  $$e^{-\Delta\tau T} = F^\dagger D F,\qquad D = \bigoplus_{q_a,q_b} D_{q_a q_b},\quad D_{q_a q_b}\in\mathbb{C}^{2\times 2}.$$
* The code does not hard-wire this: `hf_setup` tries $(p_a,p_b) = (1,1), (2,1), (1,2), (2,2)$ and takes the first whose
  off-block part of $D = F A F^\dagger$ is $< 10^{-12}\max|D|$. $D$ is computed from the **stored** dense matrices $A_k$
  ($k$ = mat, invmat, mat_1D2, invmat_1D2: exactly what the dense path applies), so no separate exponential is formed.

### Identity checks (info file of every run)

| L | off-block $\max|D_\text{off}|/\max|D|$, periods (1,1) | periods (2,1) | $\max|F^\dagger D F - A_k|$ (device chain on the identity, left and right) |
|---|---|---|---|
| 4 (Mac) | 0.163 | 4.5e-16 | ≤ 8.9e-16 |
| 8 (Mac) | 0.163 | 1.8e-15 | ≤ 1.6e-15 |
| 16 (Mac) | – | 2.7e-14 | 3.1e-15 |
| 28 (Max 1550) | 0.163 | 2.1e-14 | 1.3e-14 |

$\max|A| \approx 1.02$. A difference $> 10^{-10}$ stops the run.

## 2. Implementation

* `Prog/gpu_hopfft_mod.F90` (new). Left, $M \leftarrow A M$ ($M$ is $N\times n$, layout $(a,b,c)$):
  two GEMMs with transposes rotate the index being transformed to the end, $(a,b,c)\to((b,c),k_a)\to((c,k_a),k_b)$,
  one block kernel applies $D$ (2 × 2 per $(q_a,q_b)$, all columns), two GEMMs with $F^\dagger$ rotate back. Right,
  $M \leftarrow M A$: the same with $F^\dagger$ first. Cost $32 N^2 L$ flops instead of $8N^3$ (ratio $L/4$); scratch =
  the existing `scr_c(:,:,1:2)`. Left needs `ld = Ndim`, right `ld = nrow` (all callers today); other shapes fall back to the dense GEMM (one stdout line).
* Hook: `dense_left` / `dense_right` in `gpu_wrap_mod` (so every user: wraps, stabilisation slices, tau pass, Symm).
  `gpu_obs_mod` `symm_apply` used two dense GEMMs with the prebuilt $A$, $B$; with `ALFRD_HOPFFT=1` it now copies and
  applies the static Symm factors in place (`gpu_symm_static`). Jakob's time-dependent pin element is untouched.
* `ALFRD_HOPFFT_BENCH=1`: times one $N\times N$ application (dense GEMM as `dense_right` does it vs the chain) at setup.
* CPU path (`Hop_mod`) unchanged. Not done: an FFT library (oneMKL DFT). The DFT here is a GEMM with inner dimension $L$
  ($O(N^2 L)$, not $O(N^2\log N)$); at $L \le 64$ that is already library-GEMM speed and needs no new dependency.

## 3. Correctness (same seeds, dense = unset, FFT = `ALFRD_HOPFFT=1`)

| Where | L, β | sweeps | configurations | observables $\max|\Delta|/\max|x|$ (27 datasets) | Precision Green max dense / FFT |
|---|---|---|---|---|---|
| Mac GPU=host | 8, 8 | 12 | bitwise identical | 2.4e-14 | 2.8e-12 / 1.1e-12 |
| Mac GPU=host | 16, 16 | 12 | bitwise identical | 3.8e-13 (abs 1.4e-10 on Kin_scal ≈ 419) | 3.0e-11 / 6.3e-12 |
| Max 1550 | 16, 28 (β 4), 40 (β 4) | 3–4 | bitwise identical | 9.4e-13 (L = 40) | ≤ 1.9e-12 both |
| Max 1550 | 56, β 2 | 4 | bitwise identical | 9.1e-13 | 5.1e-12 / 2.2e-12 |

Acceptance identical in every pair. Absolute observable differences reach 1.4e-10 only on extensive sums (Kin_scal
≈ 419); relative they are ≤ 1e-12.

## 4. Speed on SuperMUC-NG Phase 2 (Intel Max 1550)

### Per hopping application (job 569152, one chain alone per tile, $N\times N$ from the right, 20 calls)

| L | N | dense ZGEMM [ms] | Bloch chain [ms] | dense / chain |
|---|---|---|---|---|
| 16 | 256 | 0.025 | 0.100 | 0.25 |
| 24 | 576 | 0.124 | 0.153 | 0.81 |
| 28 | 784 | 0.273 | 0.215 | 1.27 |
| 32 | 1024 | 0.451 | 0.248 | 1.82 |
| 40 | 1600 | 1.751 | 0.571 | 3.07 |
| 48 | 2304 | 5.488 | 1.092 | 5.02 |
| 56 | 3136 | 13.64 | 2.105 | 6.48 |
| 64 | 4096 | 29.56 | 4.770 | 6.20 |

**Crossover L ≈ 26** (between 24 and 28). The dense ZGEMM runs at ~18 TF/s at N = 3136 (the element is stored complex);
the chain at ~8 TF/s, so the measured gain is about half the flop ratio $L/4$.

### Per sweep (job 569133, one node per L, dense on tiles 0 1 4 5, FFT on 2 3 6 7, 16 chains each, bin-to-bin, start-up excluded)

Nwrap 10, N_delay 64, NSweep 1, equal-time observables on the device, β small (timing only, owner OK).

| L | β | chains/tile (CCS) | dense s/sweep/chain | FFT s/sweep/chain | gain |
|---|---|---|---|---|---|
| 16 | 4 | 4 | 2.49 | 2.08 | 1.20 |
| 28 | 4 | 4 | 4.90 | 4.22 | 1.16 |
| 40 | 4 | 4 | 28.4 | 21.8 | 1.30 |
| 56 | 2 | 2 | 47.3 | 39.6 | 1.19 |

(L = 16 gains although a single application is slower there: the obs Symm path no longer builds and multiplies two dense
matrices, and the per-sweep numbers at L = 16 scatter 1.9–3.8 s.) Rough count at L = 56: ~10 hopping applications per
slice (both flavours: wrap 2, stabilisation 1, Symm 2) × 20 slices × 13.6 ms ≈ 3 s per chain alone, ~6 s with 2 chains per
tile, i.e. ~15 % of the 47 s sweep; the chain saves ~8 s of it. **The hopping is not what makes L = 56 slow**; the rest of
the sweep is. The L = 56 start-up (13 min single-threaded `Op_exp` of the dense element) is fixed separately by 06a8b3e8.

## 5. Recommendation / open

* Worth switching on for production at L ≥ 28 (1.15–1.3× per sweep, same configurations); harmless at L = 16–24 per sweep
  but not faster per application.
* Not checked: Ltau = 1 (tau pass, uses the same hook), Projector, MPI/tempering builds, N_walkers > 1, other lattices
  (refused at setup unless the periods test passes), β = L production lengths (only short runs).
* Next big cost at L = 56 is outside the hopping (see the main session's profiling).
