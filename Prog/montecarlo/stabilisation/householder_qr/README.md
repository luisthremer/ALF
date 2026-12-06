# Prog/montecarlo/stabilisation/householder_qr

The Householder QR scheme (today's only scheme; `stab_scheme = householder_qr`, every STAB layout).

- `householder_qr_mod.F90`: The scheme's offer to the dispatcher and its host variant (wrap, storage swap, CGR).
- `cgr1_mod.F90`: Equal-time Green function from a UDV pair (CGR) with the phase.
- `QDRP_decompose_mod.F90`: QR with column pivoting, and the pre-pivoted variant.
- `UDV_WRAP_mod.F90`: UDV decomposition of a product step by step (the wrap helpers).
- `householder_qr_device_mod.F90`: Device variant `openmp_offload` of the scheme (calls the kernels of gpu_stab_mod; GPU builds).
- `gpu_stab_mod.F90`: Decomposition and CGR kernels of the device variant on the device-resident UDV stacks.
