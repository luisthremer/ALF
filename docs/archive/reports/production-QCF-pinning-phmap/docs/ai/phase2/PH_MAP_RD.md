> Archived copy (#200, 2026-12-11) of docs/ai/phase2/PH_MAP_RD.md from tag archive/production-QCF-pinning-phmap, commit 26f2c7cb3eb7bf3e35b92e74ae4093c84d605491, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# PH map of the space-time point defect onto the attractive Hubbard model (R&D)

Branch `production-QCF-pinning-phmap` (from `production-QCF-pinning-RD` 59a71e84). Code commit f833c9b2.
Everything below is **measured** unless marked *(derived)*.

## Verdict

The map is **exact**: U = 0 check to 4e-14; at U = 5.25 the energy and χ agree with the production reference; and
ALF's original model with `Mz = .T.` produces the **bit-identical Markov chain** to the mapped `N_FL = 1` run. So the
map is the Mz decoupling with one flavour removed. One flavour is 2.2x cheaper per sweep on the Mac CPU (L = 8, including the smaller Nwrap). On the Max 1550
(L = 28, β = 8) it is 1.9x at equal Nwrap but only 1.0-1.25x at a usable Nwrap. At L ≥ 16 its Precision Green max
stays above 1e-6 at every Nwrap ≥ 3 (§4b). But it **does not pay off for χ_m(π,π)**. The mapped
estimator has ~1150x (L = 4) / ~2800x (L = 8) the variance per sweep of the original one (per-sweep variance × 2τ_int).
The best improved estimator found (§5, flip partner) brings this down to ~110x / ~320x, and the gap grows with L.
Error bar at equal compute (L = 8, measured CPU cost): the original is ~36x better than the raw mapped estimator and
~15x better than the improved one. Even a real-arithmetic path (≤ 4x more) would leave the original ≥ 7x ahead.
Step 6 (real arithmetic) was therefore **not built**: owner decision forwarded by the starting session, "Bring down
the variance first, before you build anything", and the variance could not be brought down far enough.

## 1. Derivation *(derived; each step checked against the code)*

Original model (ALF `Hubbard`, `Mz = .F.`, `N_FL = 2`, `N_SUN = 2` → 1 colour per flavour, `Ham_chem = 0`):

$$H = -\sum_{\langle ij\rangle\sigma} \left(T_{ij}\, c^\dagger_{i\sigma} c_{j\sigma} + \text{h.c.}\right)
 + \frac{U}{2}\sum_i \left(n_{i\uparrow}+n_{i\downarrow}-1\right)^2 ,$$

`Predefined_Int_U_SUN` with `N_SUN = N_FL·N_SUN = 2`: $\frac{U}{N}\big[\sum_\sigma (n_{i\sigma}-\tfrac12)\big]^2$,
and $\frac U2 (n_i-1)^2 = U(n_{i\uparrow}-\tfrac12)(n_{i\downarrow}-\tfrac12) + \frac U4$.
Pin (`Op_T(2,nf)`, `g_t(1) = -1`, only slice 1): $e^{-1\cdot O}$ with $O_{00} = -h_0$ (flavour 1), $+h_0$ (flavour 2):

$$B_{\text{pin}} = e^{\,h_0 (n_{0\uparrow} - n_{0\downarrow})} \qquad (\text{flavour 1} \equiv \uparrow).$$

Map, bipartite square lattice, $\epsilon_i = (-1)^{x_i+y_i}$: $c_{i\downarrow} \to \epsilon_i\, d^\dagger_i$, so
$n_{i\downarrow} \to 1 - \tilde n_i$.

* Hopping: $c^\dagger_{i\downarrow}c_{j\downarrow} \to \epsilon_i\epsilon_j\, d_i d^\dagger_j = d^\dagger_j d_i$ for
  nearest neighbours ($\epsilon_i\epsilon_j=-1$), i.e. $T \to T^*$. ALF's π-flux Landau-gauge phases are ±1: max |Im T| =
  9.8e-16 (`hs_phase_L4/HS_PHASE_REPORT.md`); the code now stops if max |Im T| > 1e-10 in the mapped mode.
* Interaction: $(n_\uparrow-\tfrac12)(n_\downarrow-\tfrac12) \to -(n_\uparrow-\tfrac12)(\tilde n-\tfrac12)$, so
  $\frac U2(n_\uparrow+n_\downarrow-1)^2 = \frac{-U}{2}(n_\uparrow+\tilde n-1)^2 + \frac U2$: the ALF SU(2) Hubbard term
  with `ham_U = -U` (plus a constant). HS: `Op%g = sqrt(-Δτ·ham_U/2)` is real, weight $\det(1+B)^2 \ge 0$.
* Chemical potential: $\mu n_\downarrow \to \mu(1-\tilde n)$ would be a Zeeman field → requires `Ham_chem = 0` (checked).
* Pin: $e^{h_0(n_{0\uparrow}-n_{0\downarrow})} \to e^{-h_0}\,e^{h_0(n_{0\uparrow}+\tilde n_0)}$: the **same sign for both
  species**, equal to flavour 1 of the original (`O_00 = -h0`, `g_t(1) = -1`). So the existing `Op_T(2,1)` is the
  mapped pin; one flavour with `N_SUN = 2`.
* Observables (operator identities, so expectation values agree exactly; per-configuration estimators do not):
  - $n_{r\uparrow}-n_{r\downarrow} \to n_{r\uparrow}+\tilde n_r - 1$. ALF's `SpinZ_local(tau)` stores
    $n_\uparrow - n_\downarrow$ (no ½). Mapped: `GRC(i,i,1) - (1 - GRC(i,i,1))`, same file name `SpinZ_localtau`,
    same normalisation, so `ana_localtau_mod` and the paper analysis read it unchanged.
  - Kinetic energy: identical (real T). Potential: $U n_\uparrow n_\downarrow \to U n_\uparrow - U n_\uparrow\tilde n$; ALF's
    `Pot` of the mapped run is $(-U)\sum\langle n_\uparrow\tilde n\rangle$ and $\langle n_\uparrow\rangle = \langle\tilde n\rangle$, so
    $$E_{\text{orig}} = E^{\text{map}}_{\text{Ener}} + \frac U2\, N^{\text{map}}_{\text{Part}}$$
    (`Part` of the mapped run is $N + \sum_r \langle n_{r\uparrow}-n_{r\downarrow}\rangle \ne N$ because of the pin).
  - Equal-time `SpinZ_eq`, `Den_eq`, `Green_eq` of the mapped run are mapped-model quantities (not translated).

Usage: the jakob_params with `N_FL = 1`, `ham_U = -U`, and a smaller `Nwrap` (§4). Original path (`N_FL = 2`) unchanged.

## 2. Code (f833c9b2)

* `Hamiltonian_Hubbard_smod.F90`: `ham_h0 ≠ 0` with `N_FL = 1` was an error, is now the PH map (guards: N_SUN = 2,
  Ham_chem = 0, even square lattice, real hopping); pin `Op_T(2,1)` built for N_FL = 1; host `Obser` local observable
  uses $n_\downarrow = 1-$`GRC(i,i,1)` for N_FL = 1; info line `PH map`.
* `gpu_obs_mod.F90`: device local / localtau kernels the same (`zt = G(i,i,1)` for nfl = 1); the N_FL = 2 restriction
  for the local observable removed.

## 3. Checks

Builds: Mac GNU noMPI (CPU, legacy text output) and GNU noMPI `GPU=host` (device path + device observables on the host);
`OMP_NUM_THREADS=1`. Start dirs from `rd_tools/mkjakob.py` (jakob_params: h0 = 1, β = L, Δτ = 0.1, N_Phi = L²/2, Symm and
Checkerboard .T., submatrix N_delay 64, Ltau 0); mapped = same + `N_FL=1 ham_U=-U`.
Scripts: `docs/ai/phase2/ph_map/` (`ana.py`: χ in the ana_tau convention, 2Δτ trapezoid on [0, β/2] of
C(τ) = Σ_r ε_r m_r(τ); E mapped as above; `acf.py`: per-sweep std and τ_int).

**U = 0, exact** (no fields, one sweep; `SpinZ_localtau` per site and τ, values up to 0.48):

| L | CPU: max \|orig − map\| | GPU=host: max \|orig − map\| | Kin orig / map |
|---|---|---|---|
| 4 | 1.6e-14 | 2.2e-14 | −27.302673851521629 both |
| 8 | 3.8e-14 | 3.0e-14 | −121.13239778764394 both |

**U = 5.25, L = 4, β = 4** (20000 sweeps, 400 bins of 50, first 20 bins dropped, 20 blocks; orig Nwrap 10, mapped
Nwrap 5). CPU and GPU=host give the same numbers to all printed digits (same configurations).

| run | χ_m(π,π) | E | Part | sign |
|---|---|---|---|---|
| production reference (orig) | 6.57185 ± 0.00029 | −12.5759 ± 0.0005 | | |
| orig, CPU and GPU=host | 6.6166 ± 0.0254 (1.8σ) | −12.589 ± 0.036 (0.4σ) | 16.0000 | 1 |
| mapped, CPU and GPU=host | 7.38 ± 1.10 (0.7σ) | −12.5768 ± 0.0092 (0.1σ) | 16.074 | 1 |

All within 2σ. Note the energy error of the mapped run is 4x *smaller*; χ is 43x larger.

**U = 5.25, L = 8, β = 8** (2000 sweeps, 100 bins of 20, first 10 dropped): orig χ = 13.04 ± 0.32,
E = −55.76 ± 0.20; mapped χ = 37.9 ± 13.8 (1.8σ from orig; the error bar itself is unreliable, τ_int ≈ 21 sweeps against
bins of 20), E = −56.034 ± 0.029.

**Nwrap of the mapped model** (Precision Green max < 1e-8 wanted; Mac CPU, 40 sweeps, random start):

| L, β | Nwrap 3 | 4 | 5 | 6 | 8 | orig Nwrap 10 | orig 20 |
|---|---|---|---|---|---|---|---|
| 8, 8 | 1.4e-11 | 1.0e-10 | 2.8e-10 | 2.3e-9 | 2.6e-7 | 6.3e-12 | 2.6e-11 |

Longer runs at Nwrap 5: L = 4: 1.5e-8 (CPU) / 1.0e-8 (host) over 20000 sweeps; L = 8: 3.8e-9 (CPU) / 7.4e-8 (host) over
1500-2000 sweeps. So the mapped model needs Nwrap ≈ 4 for 1e-8 (the original runs at 10-30).
L = 16 and 28: see §4b (Max 1550): max < 1e-8 is **not reached at any Nwrap ≥ 3** for L ≥ 16.

## 4. Efficiency (what counts)

Variance per sweep of χ_m = (std per sweep)² × 2τ_int, from runs with one measurement bin per sweep
(`NSweep=1`; `acf.py`, first 150-200 sweeps dropped). Mac CPU, OMP_NUM_THREADS=1, same start dirs as §3.

| L = β | model | std/sweep | τ_int | var × 2τ | ratio to orig | CPU s/sweep (Nwrap) |
|---|---|---|---|---|---|---|
| 4 | original (Mz = F, N_FL = 2) | 3.15 | 0.7 | 13.9 | 1 | 0.0070 (10) |
| 4 | mapped (N_FL = 1), raw | 21.5 | 17.3 | 16000 | 1150 | 0.0044 (5) |
| 4 | original with Mz = T | 21.5 | 17.3 | identical chain to mapped | | |
| 8 | original | 8.90 | 0.7 | 111 | 1 | 0.228 (10) |
| 8 | mapped, raw | 86.2 | 20.8 | 309000 | 2800 | 0.103 (5) |

(CPU s/sweep at L = 8 from the 2000-sweep runs, 6 runs in parallel on 8 performance cores; L = 4 from the 20000-sweep runs.)
Same sweeps, binned errors: L = 4 σ_χ 0.025 (orig) vs 1.10 (mapped); L = 8 0.32 vs 13.8.

Error bar at equal compute ∝ sqrt(var × 2τ × cost per sweep): L = 8 raw mapped / original = sqrt(2800 / 2.2) ≈ 36.

### 4b. Nwrap need and L = 28 speed on the Max 1550

Job 569034 (bundle runner after the 224-cpu fix, 2 nodes, `ph_map/node_A.sh`, `node_B.sh`). Build: f833c9b2,
`SUPERMUCNG2 noMPI GPU=intel HDF5`, AOT pvc, `hdf5/1.14.5-intel25`. 4 processes per tile, `ZEX_NUMBER_OF_CCS=4`,
`OMP_NUM_THREADS=3`, numactl per tile, jakob_params, random start. CPU_MAX 0.30 h (A) and 0.33 h (B).
s/sweep/chain = mean spacing of data.h5 writes (NSweep = 1), first sweep dropped. Device observables active in all runs.

**Speed, L = 28, β = 8** (node A, 8 chains per setting on 2 tiles):

| setting | s/sweep/chain | Precision Green mean / max |
|---|---|---|
| original, Nwrap 10 | 6.23 | 5.7e-15 / 6.0e-11 |
| original, Nwrap 20 | 4.89 | 3.3e-14 / 7.6e-11 |
| mapped, Nwrap 5 | 4.99 | 9.8e-12 / **9.5e-7** |
| mapped, Nwrap 10 | 3.31 | 1.8e-8 / **8.5e-2** |

At equal Nwrap one flavour gives 1.9x (6.23 → 3.31), as expected. But the mapped model cannot use Nwrap 10. At usable
settings, mapped Nwrap 5 is no faster than original Nwrap 20 (4.99 vs 4.89) and 1.25x faster than original Nwrap 10.

**Nwrap need at β = L** (node B, 4 chains on 1 tile each):

| L = β | setting | s/sweep/chain | Precision Green mean / max |
|---|---|---|---|
| 28 | original, Nwrap 10 | 22.1 | 3.3e-14 / 2.2e-10 |
| 28 | mapped, Nwrap 3 | 25.9 | 2.1e-11 / 3.4e-6 |
| 28 | mapped, Nwrap 4 | 21.2 | 2.1e-10 / 1.8e-5 |
| 28 | mapped, Nwrap 5 | 17.7 | 1.7e-9 / 2.1e-4 |
| 16 | mapped, Nwrap 4 | 1.53 | 1.1e-11 / 2.4e-5 |
| 16 | mapped, Nwrap 6 | 1.53 | 1.4e-10 / 5.5e-5 |
| 16 | mapped, Nwrap 8 | 1.58 | 2.8e-9 / 3.7e-3 |
| 16 | mapped, Nwrap 10 | 1.57 | 1.5e-8 / 3.9e-3 |

(45-68 sweeps at L = 28, ~760 at L = 16.) The means scale with Nwrap as usual. The **max does not** go below ~1e-6
even at Nwrap 3, so it comes from rare spikes, not from the wraps. Not investigated. Likely candidates: near-zero
update ratios 1 + Δ(1 − G_ii) of the real attractive fields amplified by the submatrix scheme, or a few configurations
with large field values. The adaptive-Nwrap and CholeskyQR3 branches would not fix a spike of this kind.
On the Mac (L = 8, β = 8, CPU), Nwrap 4 reached max 1e-10.

## 5. Improved estimators (owner request: bring the variance down first)

The mapped density decoupling of the attractive model is, in the original variables,
$e^{\frac{\Delta\tau U}{2}(n_\uparrow-n_\downarrow)^2}$ = the Mz decoupling. Each configuration then breaks spin SU(2) and its
estimator of $\sum_{r,\tau}\epsilon_r m_r(\tau)$ is the full staggered moment of that configuration, $\pm M$ with
$M^2 \sim \beta\, S(\pi,\pi)$; the pin response χ (≈ 6.6 at L = 4) is a small bias on a bimodal distribution (bins from
−33 to +34 at L = 4). The original density decoupling is SU(2) symmetric per configuration, so only the response is
measured (std/sweep 3.2). Tunnelling between the ±M sectors also gives the long τ_int.

Tested in an exact Python DQMC of the mapped model (`ph_map/proto.py`). It uses ALF's 4-valued HS fields, Δτ = 0.1,
β = L, π flux, and the pin exp(h0 n_0) per species at the τ = 0 boundary. G is computed by stabilised UDV (QR on every
slice), checked against 60-digit arithmetic: G to 2e-13, log det(1+B) to 1e-13 at β = 4. Weight ratios are computed by
direct stabilised determinants, not by an identity. One sweep = 2 update passes, one measurement after each sweep.
Its raw estimator reproduces the ALF mapped statistics (std/sweep 20.6 vs 21.5, 86 vs 86; τ_int 14.5 vs 17, 22 vs 21).
So the raw → improved ratio transfers to ALF.

* (a) flip partner: $f_a = \frac{O(s) + R\,O(\bar s)}{1+R}$, $\bar s = -s$, $R = W(\bar s)/W(s)$ (exact for any R,
  since $f_a$ is symmetric under $s\leftrightarrow\bar s$). Without the pin $R = 1$ and $O(\bar s) = -O(s)$, so the ±M
  cancels. With h0 = 1 the pin is strong ($R$ ranges over ~$e^{\pm 2}$ and is correlated with the CDW sign at the pin
  site), so $f_a \approx |M|\tanh(\dots)$: the sign flips are gone, the spread of |M| stays. Cost: a second G pass
  for $\bar s$. Identity *(derived)*: $B(\bar s;h_0) = D\,B(s;-h_0)^{-T}D$, so $W(\bar s;h_0) = e^{2h_0}W(s;-h_0)$
  and $O(\bar s;h_0) = -O(s;-h_0)$. In ALF this means a pin-flip Dyson update from the time-displaced G of the pin
  slice (Ltau = 1 machinery), not a new sweep.
* (b) control variate: $f_b = O_h(s) - c\,\frac{W_0(s)}{W_h(s)}\,O_0(s)$; unbiased because $\sum_s W_0 O_0 = 0$.
  c = 1 is poor; the optimal c (fitted on the same data, so slightly optimistic) is as good as (a).
* (c) pseudospin SU(2) average: not applicable. The density decoupling of the attractive model keeps only U(1) around
  the CDW (z) axis, and the pin and the observable are both along z. Rotating into the pairing channels would need
  the pairing-channel decoupling, which has complex weights again.

| L = β | estimator | χ | std/sweep | τ_int | var × 2τ / orig |
|---|---|---|---|---|---|
| 4 | raw | 5.90 ± 1.23 | 20.6 | 14.5 | 880 |
| 4 | (a) flip partner | 5.97 ± 0.43 | 11.5 | 5.7 | 108 |
| 4 | (b) c = 1 | 5.88 ± 0.90 | 15.4 | 13.7 | 470 |
| 4 | (b) c optimal | 5.72 ± 0.45 | 11.9 | 5.8 | 118 |
| 8 | raw | 14.3 ± 7.8 | 86.0 | 22.4 | 2990 |
| 8 | (a) flip partner | 12.6 ± 2.6 | 47.5 | 7.9 | 320 |
| 8 | (b) c optimal | 12.4 ± 2.8 | 49.2 | 8.4 | 366 |

3 chains × 3000 (L = 4) / × 2000 (L = 8) sweeps, first 10 % dropped. χ here = Δτ Σ_t C(t), the full rectangle over
[0, β), not the ana_tau trapezoid, so compare with ALF only roughly. No bias between the estimators (same configurations).
At L = 8, (a) agrees with the original ALF value 13.04 ± 0.32.

Why it cannot work in this channel *(derived)*: χ is the linear response of the staggered moment to a space-time
point. In the SU(2)-symmetric (imaginary) density decoupling, the per-configuration estimator is the response alone.
In any real decoupling of this model (= Mz channel), each configuration carries a spontaneous moment of size
$\sqrt{\beta S(\pi,\pi)}$, which grows with L. The PH map changes the language, not the channel.

## 6. Step 6 (real arithmetic) — not built

Not built (see Verdict). For the record, what it would need: a compile-time kind switch (`-DALF_REAL`: working
kind `real(dp)` for G, B, UDV stacks, work arrays; `la_d*` wrappers in `linalg_mod` next to `la_z*`; real device
kernels in the GPU modules), restricted to N_FL = 1, Mz = F, ham_U < 0, real hopping, submatrix, Ltau = 0, no global
moves or Langevin, with everything else refused at start-up. Expected gain ≤ 4x on the GEMM parts. Even with it,
the L = 8 error bar at equal compute stays ≥ 7x worse than the original's (≥ 4x with the improved estimator at +50 %
measurement cost).
