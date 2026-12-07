# Heat current correlator of the Hubbard model

Written by an AI agent (Claude), 2026-12-07. Branch `heat-current` (from `master` 4c690b04). Not reviewed by a human.
Everything under "Verification" was run; everything under "Not verified" was not.

## 1. What is measured

Switch: `Heat_current = .T.` in `&VAR_Hubbard` (default `.F.`: nothing changes, no new files).

| File | Content |
|---|---|
| `HeatJ_scal` | $\langle J_x \rangle$, one number per bin (zero by symmetry; a check) |
| `HeatJJ_scal` | $\langle J_x(\tau) J_x(0) \rangle$ for $\tau = 0, \Delta\tau, \dots, \beta$: entry $k$ is $\tau = (k-1)\Delta\tau$, $k = 1 \dots$ `Ltrot+1`. Needs `Ltau = 1`. |

Both are sums over the whole lattice, **not divided by the volume** (as in SuperLattice). They are ordinary ALF scalar
observables (analysis with `ana.out` / `cov_scal.out`).

Second switch: `Heat_current_diag = .T.` adds the diagonal pairs (section 2.2). Default `.F.` = the operator of the
SuperLattice code.

Requirements, checked at start (the run stops otherwise): `Lattice_type = "Square"`, one orbital, two spin species
(`N_SUN = 2` with `Mz = .F.`, or `Mz = .T.`), `ham_h0 = 0`, non-zero hopping.

Files:

- `Prog/Hamiltonians/Heat_current_mod.F90`: the operator and its Wick decomposition. Knows no model and no lattice
  (input: hopping matrix, list of site pairs with weights, $U$).
- `Prog/Hamiltonians/Hamiltonian_Hubbard_smod.F90`: parameters, `Ham_Heat_current` (builds the hopping matrix and the
  pairs), the two observables in `Alloc_obs`, `Obser`, `ObserT`.
- `Prog/Makefile`: the new source file.
- `testsuite/Prog.tests/36-heat-current.F90` (+ `CMakeLists.txt`): unit test.
- `docs/ai/heat_current/`: check scripts, run scripts, result tables.

## 2. Operator

### 2.1 Definition (same as SuperLattice, `src/USER_DEFINED_ED_observables.cpp`, Hubbard branch)

Local energy density, with the hopping matrix $T$ ($H_T = \sum_\sigma c^\dagger_\sigma T c_\sigma$; with a flux the
elements are complex; a chemical potential sits on the diagonal):

$$ h_i = \frac{1}{2} \sum_{j,\sigma} \left( T_{ij}\, c^\dagger_{i\sigma} c_{j\sigma} + \mathrm{h.c.} \right)
       + U \left(n_{i\uparrow} - \tfrac12\right)\left(n_{i\downarrow} - \tfrac12\right), \qquad \sum_i h_i = H . $$

$$ J_x = i \sum_i \left( [h_{i+a_1}, h_i] + 2\, [h_{i+2a_1}, h_i] \right) . $$

In general $J = i \sum_p w_p [h_{a_p}, h_{b_p}]$ over a list of ordered site pairs $(a_p, b_p)$ with weights $w_p$
(the $x$ distance).

### 2.2 The pair list is complete on the pi-flux lattice, not on the plain square lattice

The full energy current is $J_x = \frac{i}{2}\sum_{a,b} (x_a - x_b)[h_a, h_b]$. $[h_a, h_b] \neq 0$ needs a common
neighbour or a bond. For $x_a - x_b = 1$ this leaves $b + a_1$ and $b + a_1 \pm a_2$. On the pi-flux lattice the two
paths to $b + a_1 \pm a_2$ cancel, $(T^2)_{ab} = 0$, and the SuperLattice list is complete. On the square lattice
without flux $(T^2)_{ab} = 2t^2$ and these pairs contribute.

Numerical check at $U = 0$ ($\beta = 2$): with the diagonal pairs $\langle J J \rangle$ equals the band formula
$2\sum_k (\epsilon_k v_k)^2 f_k (1-f_k)$; without them it does not:

| Lattice | SuperLattice pair list | with diagonal pairs = band formula |
|---|---|---|
| 4x4 | 0.5652 | 2.2608 |
| 6x6 | 5.1444 | 6.4439 |

So: `Heat_current_diag = .F.` reproduces SuperLattice on any lattice and is the full current on the pi-flux lattice;
on the square lattice without flux use `Heat_current_diag = .T.` for the full energy current.

### 2.3 Lattices

- ALF: `Lattice_type = "Square"`, `L1 x L2` sites, $t = 1$. Flux through `N_Phi`.
- **Pi-flux lattice of SuperLattice = ALF Square with `N_Phi = L1*L2/2`** (half a flux quantum per plaquette, Landau
  gauge: the $x$ hopping has the sign $(-1)^y$). The hopping matrices are identical element by element (checked: the
  $U = 0$ results agree to $10^{-13}$ with a script that builds the SuperLattice matrix).
- SuperLattice: two-site unit cell stacked in $y$ (`L1 x L2/2` cells). The plain square lattice is not available in the
  heat-current operator of SuperLattice (the sign of the second sublattice is hard-coded), so a test variant was made:
  SL worktree `alf-compare`, branch `luis/alf-compare`, commit db02c014 (patch:
  `docs/ai/heat_current/sl_square_lattice_variant.patch`). Two optional numbers in the `-QMC_ED_obs` file:
  `hopping_X_sublat1` (default -1 = pi-flux, +1 = square) and `flag_diagonal_pairs` (default 0).

## 3. Wick decomposition (written out by hand)

With $A^a = (P_a T + T P_a)/2$ ($P_a$ projector on site $a$), $h_a = \sum_\sigma c^\dagger_\sigma A^a c_\sigma + U(\dots)$.
The commutators give $J = J_2 + J_4$:

$$ J_2 = \sum_\sigma c^\dagger_\sigma M c_\sigma, \qquad
   M = \frac{i}{4} \sum_p w_p \left[ T_{ab} \left( |a\rangle\langle t_b| + |t_a\rangle\langle b| \right)
       + (T^2)_{ab} |a\rangle\langle b| - (a \leftrightarrow b) \right], \quad |t_a\rangle = T|a\rangle , $$

$$ J_4 = \sum_\sigma \sum_{p:\, T_{ab} \neq 0} B_{p\sigma} N_{p\bar\sigma}, \qquad
   B_{p\sigma} = g_p\, c^\dagger_{a\sigma} c_{b\sigma} + \bar g_p\, c^\dagger_{b\sigma} c_{a\sigma}, \quad
   g_p = \frac{i w_p U T_{ab}}{2}, \quad N_{p\sigma} = n_{a\sigma} + n_{b\sigma} - 1 . $$

The $[U\text{-term}, U\text{-term}]$ commutator vanishes. $M$ has $O(V)$ non-zero elements, there are $O(V)$ bonds.

For one HS configuration the Green functions are diagonal in the spin. With ALF's
$\mathrm{GT0}_{ij} = \langle c_i(\tau) c^\dagger_j(0) \rangle$, $\mathrm{G0T}_{ij} = -\langle c^\dagger_j(\tau) c_i(0) \rangle$,
two bilinears $X = c^\dagger x c$, $Y = c^\dagger y c$ of the same spin give

$$ \langle X(\tau) Y(0) \rangle = \langle X \rangle_\tau \langle Y \rangle_0 + c(X,Y), \qquad
   c(X,Y) = - \sum_{ijkl} x_{ij}\, y_{kl}\, \mathrm{G0T}_{li}\, \mathrm{GT0}_{jk} , $$

and operators of different spin factorise. Writing $s$ for a spin and $r$ for the other one, $O = c^\dagger M c$:

$$ \begin{aligned}
\langle J(\tau) J(0) \rangle ={}& \Big(\sum_s \langle O_s\rangle_\tau\Big)\Big(\sum_s \langle O_s\rangle_0\Big) + \sum_s c(O_s, O_s) \\
&+ \sum_{p,s} \Big[ \big(\langle O_s\rangle_\tau \langle B_s\rangle_0 + c(O_s,B_s)\big) \langle N_r\rangle_0
   + \langle B_s\rangle_0 \big(\langle O_r\rangle_\tau \langle N_r\rangle_0 + c(O_r,N_r)\big) \\
&\qquad\; + \big(\langle B_s\rangle_\tau \langle O_s\rangle_0 + c(B_s,O_s)\big) \langle N_r\rangle_\tau
   + \langle B_s\rangle_\tau \big(\langle N_r\rangle_\tau \langle O_r\rangle_0 + c(N_r,O_r)\big) \Big] \\
&+ \sum_{p,p',s} \Big[ \big(\langle B_s\rangle_\tau \langle B'_s\rangle_0 + c(B_s,B'_s)\big)\big(\langle N_r\rangle_\tau \langle N'_r\rangle_0 + c(N_r,N'_r)\big) \\
&\qquad\;\; + \big(\langle B_s\rangle_\tau \langle N'_s\rangle_0 + c(B_s,N'_s)\big)\big(\langle N_r\rangle_\tau \langle B'_r\rangle_0 + c(N_r,B'_r)\big) \Big]
\end{aligned} $$

($B, N$ belong to pair $p$ at time $\tau$; $B', N'$ to pair $p'$ at time 0.) `N_FL = 1, N_SUN = 2`: both spins use the
same Green function. `Mz = .T.` (`N_FL = 2`): one flavour per spin.

Cost per time slice: $W_1 = M\,\mathrm{GT0}$, $W_2 = M\,\mathrm{G0T}$ (sparse times dense, $O(V^2)$); $c(O,O) = -\mathrm{Tr}(W_1 W_2)$
($O(V^2)$); per bond the $2\times2$ blocks of $\mathrm{G0T}\,W_1$ and $\mathrm{GT0}\,W_2$ ($O(V)$ each); the double sum over
bonds with $2\times2$ algebra ($O(V^2)$). Total $O(V^2)$, no $V^3$ step.

## 4. Verification

Scripts in `docs/ai/heat_current/`. Python: `SL_WORKFOLDER/.venv/bin/python` (numpy).

### 4.1 Formula against exact many-body traces (`check_wick_ed.py`)

5 sites, random complex hermitian $T$, random pairs and weights, two non-commuting quadratic propagators (so that
GT0, G0T, G00, GTT are independent). The operator is built as a $4^5$-dimensional matrix from the commutators.

| Check | max. deviation |
|---|---|
| $J_2 + J_4$ (closed form) = $i\sum_p w_p [h_a, h_b]$ as matrices | $5\cdot10^{-16}$ |
| $\langle J(\tau) J(0)\rangle$, $\langle J \rangle$, Wick formula vs trace (shared Green function) | $\sim 10^{-15}$ |
| same, one Green function per spin (`N_FL = 2`) | $6\cdot10^{-15}$ |

### 4.2 Fortran against the Python formula on real ALF configurations

Green functions and operator tables dumped from ALF runs (4x4 $U=4$; 6x4 with diagonal pairs $U=6$; 6x6 pi-flux $U=5$,
also with checkerboard and `Symm`): $|\text{Fortran} - \text{Python}| \le 10^{-13}$ for every $\tau$. (The dump code was
temporary and is not in the commit.) The unit test `36-heat-current` holds reference numbers of the Python formula
(6x4, complex hoppings, all four kinds of pairs, `N_FL` = 1 and 2) and the free-fermion band formula. ctest: 40/40.

### 4.3 (a) $U = 0$: ALF vs exact vs SuperLattice

Exact: `free_fermion_exact.py L1 L2 beta Ntau [--piflux] [--diag]` (diagonalises $T$, same operator). At $U = 0$ the
result does not depend on $\tau$ and has no statistical error. ALF: `Checkerboard = .F.`, `Symm = .F.` (no Trotter
error of the hopping).

| Case ($\beta$) | exact | ALF: max over $\tau$ of $|\text{ALF} - \text{exact}|$ | SuperLattice ($U = 10^{-6}$, single precision output) |
|---|---|---|---|
| 4x4 square (2) | 0.565206598825 | $4.9\cdot10^{-15}$ | 0.565207 |
| 4x4 square, diagonal pairs (2) | 2.260826395301 | $2\cdot10^{-14}$ | 2.260826 |
| 6x6 square (2) | 5.144357163006 | $6.7\cdot10^{-14}$ | not run |
| 6x4 square, diagonal pairs (2) | 8.092304155986 | $1\cdot10^{-13}$ | 8.092304 |
| 8x8 pi-flux (1.6667) | 10.358625455251 | $1.4\cdot10^{-13}$ | 10.358624 |
| 8x8 pi-flux, diagonal pairs (1.6667) | 10.358625455251 | $1.4\cdot10^{-13}$ | not run |
| 6x4 diagonal pairs and 8x8 pi-flux with `Mz = .T.` | as above | $1\cdot10^{-13}$ | |

With `Checkerboard = .T.`, `Symm = .T.` ALF shows the Trotter error of the hopping, as expected (8x8 pi-flux,
$\Delta\tau = 0.104$: 10.3031 instead of 10.3586).

### 4.4 (b) Interacting: 4x4 square lattice, $\beta = 2$, SuperLattice pair list

Same Hamiltonian, same $\Delta\tau$ in both codes. ALF: `Checkerboard = .F.`, `Symm = .F.`, `Nwrap = 10`, 8 independent
runs of 50 bins of 2000 sweeps (first bin dropped). SuperLattice: 8 runs of 40 bins of 499 sweeps, discrete HS field
coupled to $S_z$, default (asymmetric) Trotter step. Errors: standard error over all bins. "max" is the largest
$|\text{ALF} - \text{SL}|/\sqrt{\sigma_{ALF}^2 + \sigma_{SL}^2}$ over $\tau$; $\chi^2$ once with independent errors and once
with the full covariance matrix of the bins. Tables for every $\tau$: `docs/ai/heat_current/results/`.

| $U$ | $\Delta\tau$ | ALF HS channel | max | $\chi^2$/dof (indep.) | $\chi^2$/dof (cov.) | rel. error ALF / SL |
|---|---|---|---|---|---|---|
| 4 | 0.125 | **`Mz = .T.`** | **1.63** | **16.3/16 = 1.02** | 12.8/16 = 0.80 | 0.11 % / 0.29 % |
| 2 | 0.125 | **`Mz = .T.`** (4 runs each) | **1.71** | **12.8/16 = 0.80** | 15.8/16 = 0.99 | 0.06 % / 0.16 % |
| 4 | 0.0625 | **`Mz = .T.`** (4 ALF runs of 30 bins) | 2.76 (1 of 32 points) | 23.7/32 = 0.74 | 32.2/32 = 1.00 | 0.20 % / 0.28 % |
| 4 | 0.125 | `Mz = .F.` (charge) | 2.47 | 29.6/16 = 1.85 | 28.5/16 = 1.78 | 2.2 % / 0.29 % |
| 4 | 0.0625 | `Mz = .F.` (charge) | 3.14 | 56.6/32 = 1.77 | 43.0/32 = 1.34 | 4.0 % / 0.28 % |
| 2 | 0.125 | `Mz = .F.` (charge, 4 runs each) | 2.14 | 22.9/16 = 1.43 | 19.9/16 = 1.25 | 0.42 % / 0.16 % |

$U = 4$, $\Delta\tau = 0.125$, a few $\tau$ (ALF `Mz = .T.` / SuperLattice):

| $\tau$ index | ALF | SL | difference / error |
|---|---|---|---|
| 0 | 10.7740(51) | 10.775(15) | -0.06 |
| 2 | 4.0615(36) | 4.0544(90) | 0.73 |
| 4 | 2.2266(24) | 2.2178(69) | 1.20 |
| 8 | 1.5081(21) | 1.5128(53) | -0.81 |
| 12 | 2.2273(24) | 2.2344(68) | -0.99 |
| 14 | 4.0570(34) | 4.0734(95) | -1.63 |

**Result: with `Mz = .T.` ALF and SuperLattice agree within errors for all $\tau$ at the 0.1–0.3 % level.**

**The charge channel (`Mz = .F.`, the channel asked for) is only marginally consistent, and its error bars cannot be
trusted.** Facts:

- Per configuration the charge-channel code is right: section 4.2 used charge-channel configurations.
- The bins (2000 sweeps each!) are far from Gaussian: kurtosis 15 ($\Delta\tau = 0.125$) and 47 ($\Delta\tau = 0.0625$)
  at $\tau = 0$ instead of 3, single bins 13 to 21 robust standard deviations below the median, median 11.29 vs mean
  10.98 (SuperLattice 10.775). With `Mz = .T.`: kurtosis 3.2, no outliers.
- ALF's own potential energy has the same disease in these runs: `Pot_scal` kurtosis 330, error 0.034 against 0.0013
  with `Mz = .T.` (means agree: 8.250(34) / 8.2503(13)). `Kin_scal` (one spin species) is Gaussian in both.
- The deviations from SuperLattice have the same sign in all three charge-channel data sets (ALF above SL at small
  $\tau$ by 1–2 $\sigma$).

Interpretation (a hypothesis, not proven here): in the charge channel at half filling the weight is the square of a
real determinant; an observable that contains both spin species behaves like $1/\det^2$ where the determinant changes
sign, so its variance is infinite (the known "infinite variance problem" of determinant QMC). The sample mean then
converges slowly and its error estimate is too small. **Recommendation: measure the heat current with `Mz = .T.`.**

Time step: the results depend visibly on $\Delta\tau$ ($\tau = 0$: SL 10.775(15) at 0.125, 11.168(13) at 0.0625; ALF `Mz = .T.` 10.7740(51) and 11.1809(88)).
ALF and SL agree at the same $\Delta\tau$, although ALF measures after the interaction step and SL after the hopping
step (see section 6).

### 4.5 (c) 8x8 pi-flux lattice, $U = 10$, $\beta = 1.6667$

ALF: `Mz = .T.`, `N_Phi = 32`, $\Delta\tau = 0.10416666666875$ (`Ltrot` = 16), `Nwrap = 4`, `Checkerboard = .F.`,
`Symm = .F.`, 8 runs of 40 bins of 500 sweeps. SuperLattice: pi-flux lattice (its own, unmodified operator), $N_t = 16$,
8 runs of 30 bins of 499 sweeps. First bin of each run dropped. Columns as in 4.4
(file `docs/ai/heat_current/results/8x8_U10_b1667_pi_alfMz_vs_sl.txt`):

```
# ALF: 312 bins from 8 runs, SL: 232 bins from 8 runs; max |Im|: ALF 2.6e-13, SL 9.4e-14
# tau_index   ALF  err   SL  err   (ALF-SL)/combined_err
  0     70.84098  0.20084     71.06402  0.26770   -0.67
  1     28.84475  0.10416     28.58540  0.16519    1.33
  2     13.33033  0.08957     13.30737  0.11065    0.16
  3      7.22615  0.06585      7.16254  0.07585    0.63
  4      4.69297  0.05830      4.69337  0.07942   -0.00
  5      3.60905  0.05658      3.57210  0.06536    0.43
  6      3.14940  0.06232      3.17546  0.09494   -0.23
  7      2.86570  0.06125      2.83364  0.06243    0.37
  8      2.85440  0.07731      2.70728  0.06956    1.41
  9      2.74607  0.06001      2.75059  0.06403   -0.05
 10      2.93210  0.17605      3.00094  0.06496   -0.37
 11      3.51175  0.07148      3.57374  0.07109   -0.61
 12      4.61642  0.05632      4.82620  0.08658   -2.03
 13      7.20318  0.06248      7.35756  0.08606   -1.45
 14     13.17692  0.08300     13.14198  0.10346    0.26
 15     28.43137  0.09921     28.43337  0.16215   -0.01
# max |ALF-SL|/combined error = 2.03 at tau index 12
# chi^2/dof (independent errors) = 11.82 / 16 = 0.74
# chi^2/dof (full covariance)    = 13.85 / 16 = 0.87
# mean relative error: ALF 0.0157, SL 0.0156
```

**Result: agreement within errors for all $\tau$** (max 2.0 $\sigma$, $\chi^2$/dof 0.74 with independent errors, 0.87
with the covariance matrix), at a precision of 0.3 % at $\tau = 0$ and 2 % in the middle. The comparison of the
partial data taken earlier (`..._partial.txt`) is superseded by this one.

Remarks: the ALF bins are less Gaussian here than at $U = 4$ (kurtosis 12 at $\tau = 0$ for bins of 500 sweeps; one
bin makes the error at $\tau$ index 10 three times larger than its neighbours), so longer bins are advisable at
$U = 10$. Precision Green of the ALF runs: mean $2.5\cdot10^{-12}$, max $8\cdot10^{-7}$.

## 5. Cost

Mac (Apple silicon), one thread, wall time of whole runs, with and without `Heat_current`:

| Case | `Ltau` | without | with | overhead |
|---|---|---|---|---|
| 4x4, $U=4$, `Ltrot` = 16, 4000 sweeps | 0 | 4.54 s | 4.56 s | < 1 % |
| 4x4 | 1 | 6.35 s | 7.25 s | 14 % |
| 8x8 pi-flux, $U=10$, `Ltrot` = 16, 600 sweeps | 0 | 7.53 s | 7.47 s | none measurable |
| 8x8 pi-flux | 1 | 14.05 s | 15.11 s | 8 % |
| 8x8 pi-flux, `Mz = .T.`, `Nwrap = 4` | 1 | 41.1 s | 43.1 s | 5 % |
| 16x16 pi-flux, 60 sweeps | 1 | 42.1 s | 44.9 s | 7 % |

Single runs, on a machine that was also doing other work: read them as "5–15 % of a run with `Ltau = 1`".
Script: `docs/ai/heat_current/timing.sh`.

### 5.1 Time per sweep for the model of the SuperLattice series

Pi-flux lattice (`N_Phi = L1*L2/2`), $U = 10$, $\beta = 1.6666666667$, `Ltrot` = 16, `Mz = .T.`, `Nwrap = 4`,
`Ltau = 1`, `Checkerboard = .F.`, `Symm = .F.`, one thread. A sweep here includes the equal-time and time-displaced
measurements of the Hubbard model. Raw numbers: `docs/ai/heat_current/results/timing_cpu_melmac.txt`,
`timing_a30.txt`; scripts `timecpu.sh`, `a30_timecase.sh`, `a30_timeseries.sh`.

**CPU, this branch (`heat-current`, from master), gfortran, melmac (AMD EPYC 9745), CPU time / sweeps, smaller of 2 runs
(the two agree to 0.5 %):**

| Lattice (sites) | sweeps | s/sweep, `Heat_current = .F.` | s/sweep, `.T.` | observable, s/sweep | overhead |
|---|---|---|---|---|---|
| 8x8 (64) | 100 | 0.1684 | 0.1732 | 0.0048 | 2.9 % |
| 16x8 (128) | 30 | 1.350 | 1.367 | 0.017 | 1.2 % |
| 16x16 (256) | 10 | 10.69 | 10.80 | 0.11 | 1.0 % |
| 32x16 (512) | 4 | 82.29 | 83.37 | 1.08 | 1.3 % |

**GPU, branch `Code-modularity-GPU-luis-heat-current` (commit 7ba89961), NVIDIA A30, nvhpc 26.11, `GPU=nvidia`, device
path with the heat-current kernel on the device.** Wall time; s/sweep = (long run - short run)/(difference of sweeps),
which removes the start-up (3 to 8 s). The GPU was shared with other jobs the whole time: of 3 to 6 repeats per run
roughly one in three took 2 to 5 times longer. The table uses the fastest repeat of each run; the clean repeats scatter
by about 3-5 %.

| Lattice (sites) | sweeps short / long | s/sweep, `.F.` | s/sweep, `.T.` | difference |
|---|---|---|---|---|
| 8x8 (64) | 10 / 50 | 0.238 | 0.246 | +3 % |
| 16x8 (128) | 5 / 25 | 0.439 | 0.462 | +5 % |
| 16x16 (256) | 4 / 16 | 0.795 | 0.799 | +1 % |
| 32x16 (512) | 2 / 8 | 1.71 | 1.77 | +4 % |

On the device the cost of the observable is not larger than the scatter of the runs (a few per cent).

**CPU, same GPU branch built with `GPU=none`, nvfortran, host of the A30 machine, wall time / sweeps, one run each
(start-up included):**

| Lattice (sites) | sweeps | s/sweep, `.F.` | s/sweep, `.T.` | overhead |
|---|---|---|---|---|
| 8x8 (64) | 50 | 0.078 | 0.085 | 8 % |
| 16x8 (128) | 25 | 0.452 | 0.480 | 6 % |
| 16x16 (256) | 16 | 2.94 | 3.08 | 4 % |
| 32x16 (512) | 8 | 21.9 | 22.5 | 3 % |

The gfortran build on melmac is 2 to 4 times slower per sweep than the nvfortran build on the other machine; the two
machines and their BLAS libraries differ, this was not investigated. A30 against the nvfortran CPU build on its own
host: slower at 64 sites, equal at 128, 3.7 times faster at 256 and 12 times faster at 512 sites.

**GPU=intel, SuperMUC-NG Phase 2 (Intel Max 1550, one tile per run), ifx 2025.3, `configure.sh SUPERMUCNG2 noMPI
GPU=intel` with `ALF_INTEL_AOT=pvc`; run with `OMP_TARGET_OFFLOAD=MANDATORY ZE_FLAT_DEVICE_HIERARCHY=FLAT
ZE_AFFINITY_MASK=<tile>`.** Source: commit 22910333 (code of 7ba89961). Same model, 2 bins. `dev` = device path, `cpu` =
the same source built without GPU, one core. All 16 runs at the same time on one node (Slurm job 573251). A device run
needs 47 s before the first sweep (measured with a run of 2 sweeps on 8x8); `dev` s/sweep = (wall - 47 s)/sweeps, so
approximate; `cpu` s/sweep = wall/sweeps.

| Lattice (sites) | sweeps | `dev` s/sweep, `.T.` / `.F.` | `cpu` s/sweep, `.T.` / `.F.` | wall `dev`, `.T.` / `.F.` |
|---|---|---|---|---|
| 8x8 (64) | 400 | 0.089 / 0.089 | 0.053 / 0.049 | 83.0 s / 83.0 s |
| 16x8 (128) | 200 | 0.17 / 0.17 | 0.283 / 0.262 | 81.7 s / 81.4 s |
| 16x16 (256) | 60 | 0.48 / 0.46 | 2.03 / 1.93 | 75.9 s / 75.2 s |
| 32x16 (512) | 16 | 1.7 / 1.7 | 15.3 / 15.0 | 74.6 s / 74.8 s |

The observable costs nothing measurable on the device. One tile against one core: slower at 64 sites, 1.7 times
faster at 128, about 9 times faster at 512 sites.

## 6. Not verified, guessed, or failed

- **Charge channel (`Mz = .F.`) against SuperLattice**: only marginal agreement ($\chi^2$/dof 1.3–1.9), see 4.4.
  The explanation given there is a hypothesis.
- **`Mz = .T.` was not asked for.** It was added because the charge channel is too noisy to verify anything; it is the
  channel in which the comparison succeeded.
- **Trotter error.** ALF (`Symm = .F.`) measures after the interaction step, SuperLattice after the hopping step. They
  agree at equal $\Delta\tau$ within 0.1–0.3 %. Whether the two discretisations give exactly the same $C(\tau)$ (a
  transposition argument suggests it for real $T$) was not proven and not tested to higher precision. `Symm = .T.`
  and `Checkerboard = .T.` were checked against the Python formula on single configurations (4.2) and at $U = 0$, not
  against SuperLattice at $U > 0$.
- **Chemical potential.** With `ham_chem /= 0` the term $-\mu n_i$ is part of $h_i$ (diagonal of $T$), so $J$ is the
  current of $H - \mu N$. Covered by the many-body check 4.1 (random diagonal), never run in ALF or compared with
  SuperLattice.
- **Projector code (`Projector = .T.`)**: not run. **MPI build of this branch, HDF5 output, tempering**: not built, not
  run (the observable is an ordinary scalar observable, so no special code is involved). The port on the GPU branch
  was built with MPI and passed its test suite (section 8 of the copy of this file there).
- **`Heat_current_diag = .T.` at $U > 0$**: per-configuration check (4.2) and $U = 0$ only; no QMC comparison.
- Other lattices, `ham_T2`, bilayers, `N_SUN > 2`: refused at start.
- The $U = 0$ SuperLattice numbers are from runs at $U = 10^{-6}$ with 6 printed digits.
- No analysis-side change: `HeatJJ_scal` is analysed as a vector of scalars; no Fourier transform or analytic
  continuation is provided.

## 7. How to reproduce

```bash
# build and unit test (repo root)
source configure.sh GNU noMPI NO-INTERACTIVE && make -j8 all     # after changing a #PARAMETERS block: /bin/rm -f Prog/.parse_parameters
mkdir -p testsuite/tests && cd testsuite/tests && cmake .. && make -j8 && ctest -R heat

# formula checks
python docs/ai/heat_current/check_wick_ed.py
python docs/ai/heat_current/free_fermion_exact.py 8 8 1.6666666667 16 --piflux

# production-like runs (melmac: ALF in ~/heatcur/ALF, SL variant in ~/heatcur/SL; at most 16 cores)
#   alfbatch.sh NAME NRUN L1 L2 BETA DTAU U NSWEEP NBIN NPHI DIAG     (env MZ=.T., NWRAP=n, SYMM, CHECKER, HEAT, LTAU)
#   slbatch.sh  NAME NRUN L1 L2 BETA NT U NBINS NSWEEPS pi|sq DIAG
MZ=.T. ./alfbatch.sh alf_4x4_U4_b2_dt0125_mz 8 4 4 2.0 0.125 4.0 2000 50 0 .F.
./slbatch.sh sl_4x4_U4_b2_nt16 8 4 4 2.0 16 4.0 40 500 sq 0
MZ=.T. NWRAP=4 ./alfbatch.sh alf_8x8_U10_b1667_pi_mz 8 8 8 1.6666666667 0.10416666666875 10.0 500 40 32 .F.
./slbatch.sh sl_8x8_U10_b1667_pi 8 8 8 1.6666666667 16 10.0 30 500 pi 0

# comparison (run directories r1, r2, ... of each code)
python docs/ai/heat_current/compare_alf_sl.py --alf alf_4x4_U4_b2_dt0125_mz/r* --sl sl_4x4_U4_b2_nt16/r*
```

Parameter lines for an ALF run (in `&VAR_Hubbard`): `Heat_current = .T.`, optionally `Heat_current_diag = .T.`; in
`&VAR_QMC`: `Ltau = 1`. Pi-flux: `N_Phi = L1*L2/2` in `&VAR_Model_Generic`.
At $U = 10$, $\Delta\tau = 0.104$, `Mz = .T.` the default `Nwrap = 10` is unstable (ALF stops with "unstable matrix");
`Nwrap = 4` works (Precision Green max $2\cdot10^{-7}$).

## 8. Branch `Code-modularity-GPU-luis-heat-current` (device path)

This file is the copy of `docs/ai/HEAT_CURRENT.md` of branch `heat-current` (sections 1-7; the scripts and result tables
of `docs/ai/heat_current/` are on that branch only) plus this section. Unit test here: `testsuite/Prog.tests/70-heat-current`
(not `36-heat-current`).

### 8.1 What was done

- Commit 1 (f686153e): port of the module and of the Hubbard changes; `Heat_current_eq` is a scalar helper of
  `Predefined_Obs_device` (records its Wick terms, so `<J_x>` is measured on the device by the existing engine).
- Commit 2: `<J_x(tau) J_x(0)>` on the device. New step kind `OBS_STEP_TSCAL` (time-displaced scalar, helper
  `Obs_dev_tscal`, kind `OBS_TSCAL_HEAT`) in `Prog/model/predefined_obs/Predefined_Obs_Device_mod.F90`;
  `Heat_current_tau` records the matrix M and the bonds as two tables of terms; kernel `k_heat` (with `heat_bond`,
  `heat_pair`) in `Prog/observables/gpu_measure_mod.F90`: the formula of section 3 as four OpenMP target reductions
  without work arrays, cost O(N_M^2 + N_B N_M + N_B^2) = O(V^2). `Obs_dev_install` got an optional fifth argument.
  Test `testsuite/GPU.tests/71-heat-kernel` (kernel against the host formula, N_FL = 1 and 2).

### 8.2 Verification (all run on 2026-12-07)

| Check | Result |
|---|---|
| Default path (`Heat_current` absent) vs `Code-modularity-GPU-luis` c3de717c, GNU noMPI, 4x4, `Mz` T and F, 2 bins | all output files and confout bitwise identical (after commit 1 and again after commit 2) |
| CPU build vs branch `heat-current`, same seeds | `Mz = .T.`: `HeatJ_scal`, `HeatJJ_scal` bitwise identical; `Mz = .F.`: 5e-15 (`Ener_scal` differs by the same amount) |
| `GPU=host` (device path on the host, gfortran, Mac) vs CPU, same seeds: 4x4 charge; 4x4 `Mz` with diagonal pairs; 6x6 pi-flux `Mz` with `Symm` and checkerboard | info: "GPU observables: DEVICE ... tau-resolved T", "GPU tau pass: ACTIVE"; `HeatJJ_scal` max difference 2.6e-14, 1.4e-13, 2.9e-12; `HeatJ_scal` <= 3.3e-14 |
| **NVIDIA A30** (`ssh nividia`, nvhpc 26.11, `configure.sh PGI noMPI GPU=nvidia`, `ALF_GPU_CC=cc80`, `OMP_TARGET_OFFLOAD=MANDATORY`) vs a `GPU=none` build of the same source with the same compiler, same seeds | confout identical in all four cases; `HeatJJ_scal` max difference: 4x4 charge 8.2e-14, 4x4 `Mz` diagonal pairs 6.1e-13, 6x6 pi-flux `Symm` 1.5e-12, 8x8 pi-flux U=10 7.9e-10 (values up to 85; `Ener_scal` 2e-11, Precision Green mean 2.8e-12); info lines as for `GPU=host` |
| **Intel Max 1550** (SuperMUC-NG Phase 2, `GPU=intel`, build and run as in section 5.1) vs the build without GPU of the same source, same seeds, pi-flux U=10 `Mz = .T.`, 2 bins | info line "GPU observables (step 1e): DEVICE (N_FL 2, Symm F, ..." in all runs; `HeatJJ_scal` max difference: 8x8 3.5e-10 (values up to 75), 16x8 5.6e-9 (150), 16x16 9.5e-9 (325), 32x16 5.4e-8 (625); `HeatJ_scal` <= 1.1e-10; `Ener_scal` <= 6.1e-10 |
| ctest GNU noMPI (Mac) | 156/156 (both commits) |
| ctest GNU MPI (Mac, MPICH) | 146/146 (commit 2), with `70-heat-current` |
| ctest GNU noMPI `GPU=host` (Mac) | 204/204, with `heat-kernel` and `70-heat-current` |
| structure checks of `testsuite/Build.tests` (six scripts) | exit 0 |
| `Ltau = 0` with `Heat_current`, `GPU=host` | runs, `HeatJ_scal` written, max difference to the CPU build 7.6e-15 |

A30: sources and builds in `~/heatcur-gpu/ALF` (GPU) and `~/heatcur-gpu/ALF-cpu`, runs in `~/heatcur-gpu/runs/a_*/{dev,ref}`,
script `~/heatcur-gpu/gpucase.sh NAME L BETA DTAU U NPHI MZ DIAG NSWEEP [SYMM CHECKER]` (run under
`flock ~/alf-gpu/gpu.lock`; the GPU was shared with two other jobs).

### 8.3 Not verified

- Tempering, PP, HDF5 and DEBUG builds: not built. MPI: built and unit-tested only, no MPI run with `Heat_current`.
- **Device timing**: section 5.1; the GPU was shared, so the numbers are the fastest of 3 to 6 repeats and good to a
  few per cent only.
- GPU=intel: built and compared with the CPU build on SuperMUC-NG Phase 2 (8.2); no ctest there, charge channel
  (`Mz = .F.`) not run there. GPU=amd: not built. The kernel is plain OpenMP target code (complex reductions, declare-target
  functions with small local arrays), which KNOWN_ISSUES R2 calls unreliable on GPU=amd.
- No case with `Heat_current` in `gpu_e2e.py`, in the replay test or in `sync_bytes.json`; the negative control
  `ALF_GPU_FAULT=obs` was not run for the new step (the factor is applied in `eng_tscal`).
- MPI on the device, more than one walker, Langevin/HMC (those measure on the host anyway).
- Everything of section 6.
