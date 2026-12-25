# Prog/montecarlo/stabilisation/householder_qr

The Householder QR scheme (today's only scheme; `stab_scheme = householder_qr`, every STAB layout).

- `householder_qr_mod.F90`: The scheme's offer to the dispatcher and its host variant (the operations of the slot for one walker: reset, wrap, storage swap, CGR).
- `cgr1_mod.F90`: Equal-time Green function from a UDV pair (CGR) with the phase.
- `QDRP_decompose_mod.F90`: QR with column pivoting, and the pre-pivoted variant.
- `UDV_WRAP_mod.F90`: UDV decomposition of a product step by step (the wrap helpers).
