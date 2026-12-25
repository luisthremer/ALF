# Prog/montecarlo/stabilisation/householder_qr

The Householder QR scheme (today's only scheme; `stab_scheme = householder_qr`, every STAB layout).

- `householder_qr_mod.F90`: The scheme's offer to the dispatcher and its host variant (the operations of the slot for one walker: reset, wrap, storage swap, CGR).
- `cgr1_mod.F90`: Equal-time Green function from a UDV pair (CGR) with the phase.
- `QDRP_decompose_mod.F90`: QR with column pivoting, and the pre-pivoted variant.
- `UDV_WRAP_mod.F90`: UDV decomposition of a product step by step (the wrap helpers).
- `householder_qr_device_mod.F90`: Device variant `openmp_offload` of the scheme (calls the kernels of gpu_stab_mod; GPU builds).
- `gpu_stab_mod.F90`: Decomposition and CGR kernels of the device variant on the device-resident UDV stacks.
- `gpu_stab_group_mod.F90`: Grouped Householder factorisation, application of Q and Green reconstruction on resident walkers.

## Experimental: QR without the vendor routine (`gpu_stab_bgs`, `gpu_stab_bgs_cgr`, `gpu_stab_bgs_nb`)

Settings of the acceleration file, off by default, need `allow_experimental = .true.`; device variant only, default stabilisation
(ignored in STABLOG / STAB3 builds and for the projector). `gpu_stab_bgs` replaces the vendor Householder QR of the decompose,
`gpu_stab_bgs_cgr` the one of the CGR matrix, by the same column-norm pre-pivot followed by block Gram-Schmidt (BCGS2) with
scaled CholeskyQR2 panels of width `gpu_stab_bgs_nb` (default 128); det(Q) by LU for the phase. The panel Cholesky runs on the
host (ZPOTRF): the device coverage lists each kind as a host-assisted entry `la_zpotrf (decompose)` / `la_zpotrf (CGR)` with
its setting. A failed Cholesky, a non-finite value or `||Q^H Q - I||_max > 1e-12` restores the input and runs the Householder
path (Householder retry, counted in the info file). Measured (2026-12-06, issue #55): faster on the Intel Max 1550
for N >= 576, slower on the A30 (stays off there). Tests: `52-gpu-stab` mode bgs, `gpu_e2e.py` cases `*bgs*` (forced retry:
`*-retry`, debug `gpu_fault_stab = "reject"`), `accel_startup.py` cases `coverage-qr-bgs-*`.
