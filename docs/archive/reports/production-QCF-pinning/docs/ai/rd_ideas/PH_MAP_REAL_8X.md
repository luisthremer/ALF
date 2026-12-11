> Archived copy (#200, 2026-12-11) of docs/ai/rd_ideas/PH_MAP_REAL_8X.md from tag archive/production-QCF-pinning, commit 25da99f1fcf92e407a7f14eb8eb1d927d23e8ad6, commit date 2026-12-01. Read-only record; the code it describes is not in the tip unless stated.

# R&D idea: particle-hole map to the attractive model, real fields, one flavour (up to ~8x)

Status 2026-12-01: idea, being tried on branch `production-QCF-pinning-phmap` (worktree `../ALF-phmap`, session
"Particle-hole map: attractive U, real fields, 1 flavour"). Not for master.

## Idea

Jakob's model: half-filled repulsive Hubbard model on the square lattice with π flux ($N_\Phi = L^2/2$), space-time point
defect $h_0 S^z_0$ on one time slice, observable
$\chi_m(q=(\pi,\pi),\omega=0)=\sum_{r,\tau}e^{iqr}\langle m_r(\tau)\rangle_h$. Production runs `Mz = .F.`, `N_FL = 2`,
`N_SUN = 2`: the HS coupling is imaginary, $g=\sqrt{-\Delta\tau U/N_\mathrm{SUN}}$, so every B matrix is complex (measured:
`../hs_phase_L4/HS_PHASE_REPORT.md`).

Particle-hole transformation on the down spins, $c_{i\downarrow}\to(-1)^i c^\dagger_{i\downarrow}$ (bipartite lattice):

| repulsive model (production) | attractive model (mapped) |
|---|---|
| $U\,(n_{i\uparrow}-\tfrac12)(n_{i\downarrow}-\tfrac12)$ | $-U\,(n_{i\uparrow}-\tfrac12)(n_{i\downarrow}-\tfrac12)$ |
| real hopping (π flux: ±1 in ALF's gauge) | the same hopping |
| pin $h_0 S^z_0$ (−h0 / +h0 per flavour) | charge potential $\tfrac{h_0}{2}(n_0-1)$, same sign for both spins |
| AFM $S^z$ at $(\pi,\pi)$ | CDW at $(\pi,\pi)$ |
| AFM $S^{x,y}$ | uniform s-wave pairing |
| spin SU(2) | pseudospin SU(2) |
| $\chi_m(\pi,\pi)$ | CDW susceptibility at $(\pi,\pi)$ |

The map is an exact unitary transformation: same spectrum, same $U_c$, same exponents, same quantum critical fan (Dirac
semimetal to AFM / Gross-Neveu-Heisenberg). Conditions: half filling ($\mu=0$), bipartite lattice, real hopping (π flux;
even complex phases would give $-\pi$ flux, gauge-equivalent).

In ALF the mapped model is the Hubbard model with `ham_U = -U`, `N_FL = 1`, `N_SUN = 2`, `Mz = .F.`: the HS coupling
$g=\sqrt{-\Delta\tau(-U)/N_\mathrm{SUN}}$ is real and the weight is $\det(1+B)^{N_\mathrm{SUN}}=\det(1+B)^2\ge 0$ (sign-free).

## Where the speed comes from

1. One flavour instead of two: half the matrices and half the work (about 2x). Available with the existing complex code;
   only Jakob's pin and the mapped local observable must be added for `N_FL = 1`.
2. Real instead of complex arithmetic (DGEMM instead of ZGEMM: 4x fewer flops, half the memory): up to about 4x on the
   GEMM-heavy parts.

Together up to about 8x on the matrix work. At L = 28 on the Max 1550 the floor of the current code is about 17-18 s per
sweep per chain (wraps, local updates, measurement), so this attacks exactly that floor.

## Owner's implementation rule for the real path

- Do not convert ALF to real everywhere. Support only the production path and refuse every other feature at start-up with a
  clear error: mapped Hubbard (N_FL = 1, N_SUN = 2, attractive U, Mz = .F.), Jakob's pin and the mapped localtau
  observable, sequential submatrix updates, Ltau = 0, Symm and Checkerboard .T., no projector, no global moves, tempering,
  Langevin, HMC or MALA, the device path on Intel (plus GPU=host on the Mac for tests).
- Mechanism: a numbers/kinds module where the matrix element type is chosen at compile time, e.g. `-DALF_REAL` makes the
  working kind `real(dp)` instead of `complex(dp)` (G, B, UDV stacks, work arrays; BLAS/LAPACK through generic interfaces or
  macros: dgemm/zgemm, dgeqrf/zgeqrf, ...). One source gives a complex and a real binary.

## Costs and risks (to be measured)

- The real decoupling is the `Mz = .T.`-type decoupling of the repulsive model: each configuration breaks spin SU(2), the
  error bar of $\chi_m$ per sweep may be larger. Judge by error per GPU second, not by speed per sweep.
- Real fields of this type may need a smaller Nwrap (old A30 note for `Mz = .T.`: Nwrap 4-5) and bring the stabilisation
  back as the bottleneck.
- The constants of the map (factors 1/2, the $n-1$ shifts, the sign of the pin, the normalisation of the mapped observable)
  must be checked exactly: at U = 0 the mapped and the original local observable must agree to rounding.

## Checks planned in the session

1. U = 0, L = 4 and 8: mapped vs original `SpinZ_localtau` per τ and site, to rounding.
2. U = 5.25, L = 4, β = 4: energy and $\chi(\pi,\pi)$ against production ($\chi = 6.57185 \pm 0.00029$,
   $E = -12.5759 \pm 0.0005$), within 2σ.
3. L = 8: error bar of $\chi_m$ per sweep, mapped vs original; Nwrap needed for Precision Green max < 1e-8.
4. L = 28 on the Max 1550: s/sweep/chain, 1-flavour gain and real-vs-complex gain reported separately.
