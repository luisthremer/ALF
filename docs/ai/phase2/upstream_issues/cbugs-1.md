# Upstream issue drafts, cbugs-1 (not filed)

Checked 2026-11-30 on ALF-QMC/ALF master 224d0aa1; `gh issue list -R ALF-QMC/ALF --state all` (search "restart", "Langevin", "integer overflow"): no issue tracks L4 or the UDV MPI count. #664 (HMC/Langevin reuse stale determinant and forces after global moves or tempering) is a different problem (cached forces after other updates); #665 lists "integer overflow" for other sites. Fix on the fork: `cm/feat/cbugs-1`.

## L4: restart of a Langevin or HMC run with Ltau = 1 is not byte-identical

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** `Prog/Langevin_HMC_mod.F90` (L_Forces, Forces, Det_vec_old), `Prog/tau_m_mod.F90:145` (`Wrap_Forces`), `Fields_mod.F90` (confout holds only the seed and the fields).

With `Ltau = 1` the forces used by the next Langevin/HMC update are the ones wrapped by `Tau_m` during the time-displaced measurement, which differ in the last bits from a fresh computation. A run split into restarts (confout -> confin) recomputes them, so it differs from the uninterrupted run (about 2e-16 in the fields after 6 sweeps, Hubbard 4 sites, Langevin and HMC). Not run on master itself; the mechanism is the same code (same Wrap_Forces path, same L_Forces logic).

**Suggested fix:** store the cached forces (and for HMC Det_vec_old, Phase_Det_old) with the configuration. Fork version: block `#restart_cache` in the plain confout, dataset `restart_cache` in HDF5, test comparing a split with an unsplit run byte for byte.

## Z9: `MPI_Sendrecv_UDV_state` count overflows for ndim >= 46341

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master):** `Prog/udv_state_mod.F90:611` (`n = this%ndim * this%ndim`, used as MPI count).

`n` is a default integer, so it overflows for ndim >= 46341, and an MPI count must stay below 2**31 anyway. The routine is the `%MPI_Sendrecv` of the tempering exchange (Global_mod.F90). Not reachable at today's sizes (G alone needs 34 GB there). **Suggested fix:** send U and V in blocks of whole columns (fork: blocks of at most 2**30 elements). Run once with a small block size in a tempering build.

## U1: `MPI_Sendrecv_UDV_state` counts ignore `N_part` (projector + tempering)

This issue was written by an AI assistant (Claude) while reviewing changes on a fork. The account owner has not reviewed it.

**Where (master 224d0aa1):** `Prog/udv_state_mod.F90:611-620` (`n = this%ndim * this%ndim`; `this%D` with count `this%ndim`; `this%L` likewise with STABLOG), allocation at `:139-146`.

With `t_part` present (projector), U is `ndim x N_part`, V is not allocated, D and L have `N_part` elements. The exchange of the walker state in the tempering step sends `ndim*ndim` elements of U and V and `ndim` of D, so for `N_part < ndim` it reads and writes beyond the arrays. Found by code reading; projector + tempering was not run (not known whether it is supported).

**Suggested fix:** use the array sizes as counts and skip V when it is not allocated.
