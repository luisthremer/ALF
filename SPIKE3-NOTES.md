# Spike 3: general, equal on CPU and GPU, fast (same branch, from d4f6b3b3, 2026-12-25)

Request (Luis), short: (1) one algorithm for all models, features, widths, nothing in sweep/backend knows a model; (2) every step has a
CPU and a generic GPU version for Intel, NVIDIA, AMD; (3) a group stays on the card for a bin, card never waits, close to the hardware
limit, limit from flops and bytes per stage, gap shown: first Max 1550 + MI210, then A30, L40S, B580; (4) at least pinfast-gpu on its
case: L=44, 220 slices 5,817 walker-sweeps/h per Max 1550 node, 1,550 per MI210; L=32, 160 slices 45,000 per node; no model slower than
M4; (5) CPU default bit for bit; (6) known bugs gone, `[results change]` in the subject where results change. End report: what works where,
what was never run, distance of each card from its limit and from pinfast-gpu. Push nothing, nothing to GitHub. PF read only.

## Design
- Update, any vertex type: visits of a slice in panels, S = union of their sites (<= 64). Tile T = G(S,S). Visit v on sites P, Delta = B_new
  B_old^-1 - 1: K = 1+(1-T_PP)Delta, ratio det K, C = Delta K^-1. Pending G = G0 - U W with U = G0(:,S) A, W = B (E_S - G0(S,:));
  A_new = x - sum A_k (w_k x), B_new = y + sum (y u_k) B_k, x = X^-1(:,P) C, y = X(P,:), X = product of the wraps inside the panel.
  X = 1 if the vertices of the slice are diagonal or have disjoint sites: then all wraps go in one pass with the hopping.
  Panels are grouped; one flush G -= U W per group (rank = accepted sites).
- Two places for the chain of decisions, one source (dev_tile.inc): on the device if the bare action of a visit does not see the fields
  decided in the same slice and the flavour reconstruction is declared; else on the host with the tile (any S0, any reconstruction, MALA).
- Hopping: dense matrix -> stages of disjoint small factors, found from the numbers: Kronecker product (2 passes) or invariance under a
  cyclic shift of one index (modes, blocks, modes: 3 passes). Else library product. Checkerboard: chain of bonds in one pass.
- Flavours: B_2 = S (B_1^+)^-1 S or B_2 = B_1 found from the matrices -> the device computes one flavour.
- Orthogonalisation: block Gram-Schmidt twice with Cholesky panels (only matrix products); small pivot -> Householder. det phase analytic.
- Vendor library (oneMKL, cuBLAS, rocBLAS) only as a variant of the matrix product and triangular solve below the generic code.
- Pinned Hubbard as pinfast: new opt-in parameter of the Hubbard model (pin on one time slice as a second, time-dependent Op_T).
