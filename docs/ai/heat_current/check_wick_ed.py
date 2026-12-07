"""Checks heat_wick.py against exact many-body matrices on a tiny cluster:
(1) operator identity J = J2 + J4 (closed form) vs brute-force commutators,
(2) Wick formula for <J(tau)J(0)>, <J> vs many-body traces for a Gaussian (free, 'time dependent') state."""
import sys, os
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from heat_wick import heat_setup, heat_eq, heat_tau, heat_eq_fl, heat_tau_fl

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
V = 5; nm = 2 * V; dim = 2 ** nm; U = 3.7

# Jordan-Wigner
sz = np.diag([1.0, -1.0]); sm = np.array([[0, 1.0], [0, 0]]); id2 = np.eye(2)
def kron_list(l):
    r = np.array([[1.0]])
    for m in l: r = np.kron(r, m)
    return r
c = [kron_list([sz] * m + [sm] + [id2] * (nm - m - 1)) for m in range(nm)]   # annihilators
cd = [x.T.copy() for x in c]
idx = lambda i, s: i + V * s
def bil(A):   # sum_s c^+_s A c_s
    R = np.zeros((dim, dim), complex)
    for s in range(2):
        for i in range(V):
            for j in range(V):
                if A[i, j] != 0: R += A[i, j] * cd[idx(i, s)] @ c[idx(j, s)]
    return R
num = lambda i, s: cd[idx(i, s)] @ c[idx(i, s)]
I = np.eye(dim)

def rh():
    X = rng.normal(size=(V, V)) + 1j * rng.normal(size=(V, V))
    return (X + X.conj().T) / 2
T = rh()
pairs = [(0, 1, 1.0), (1, 2, 1.0), (2, 0, 2.0), (3, 4, 1.0), (4, 3, 0.5), (2, 4, 2.0), (0, 3, 1.0)]

# brute force
h = []
for a in range(V):
    Pa = np.zeros((V, V)); Pa[a, a] = 1
    Aa = 0.5 * (Pa @ T + T @ Pa)
    h.append(bil(Aa) + U * (num(a, 0) - 0.5 * I) @ (num(a, 1) - 0.5 * I))
Jbf = np.zeros((dim, dim), complex)
for a, b, w in pairs:
    Jbf += 1j * w * (h[a] @ h[b] - h[b] @ h[a])
print("J hermitian (brute force):", np.abs(Jbf - Jbf.conj().T).max())

# closed form
M, bonds = heat_setup(T, pairs, U)
Jcf = bil(M)
for a, b, g in bonds:
    for s in range(2):
        B = g * cd[idx(a, s)] @ c[idx(b, s)] + np.conj(g) * cd[idx(b, s)] @ c[idx(a, s)]
        Jcf += B @ (num(a, 1 - s) + num(b, 1 - s) - I)
print("operator identity |J_closed - J_bruteforce|_max =", np.abs(Jcf - Jbf).max(), " |J|_max =", np.abs(Jbf).max())

# Gaussian state with non-commuting pieces: Z = Tr[B2 B1], B1 propagates 0 -> tau, B2 tau -> beta
h1, h2, h3 = 0.6 * rh(), 0.5 * rh(), 0.7 * rh()
mb = lambda hh: sla.expm(-bil(hh))
B1 = mb(h1) @ mb(h2)        # later factor to the left
B2 = mb(h3) @ mb(h2)
Z = np.trace(B2 @ B1)
ev = lambda X, Y: np.trace(B2 @ X @ B1 @ Y) / Z     # <X(tau) Y(0)>
G00 = np.zeros((V, V), complex); GTT = G00.copy(); GT0 = G00.copy(); G0T = G00.copy()
for i in range(V):
    for j in range(V):
        G00[i, j] = ev(I, c[i] @ cd[j])
        GTT[i, j] = ev(c[i] @ cd[j], I)
        GT0[i, j] = ev(c[i], cd[j])
        G0T[i, j] = -ev(cd[j], c[i])
# cross-check with the single-particle formulas
b1 = sla.expm(-h1) @ sla.expm(-h2); b2 = sla.expm(-h3) @ sla.expm(-h2)
G00s = np.linalg.inv(np.eye(V) + b2 @ b1)
print("G00 vs (1+B)^-1:", np.abs(G00 - G00s).max(), " GT0 vs B1 G00:", np.abs(GT0 - b1 @ G00s).max(),
      " G0T vs -(1-G00) B1^-1:", np.abs(G0T + (np.eye(V) - G00s) @ np.linalg.inv(b1)).max())

Cex = ev(Jbf, Jbf); Cw = heat_tau(M, bonds, G00, GTT, GT0, G0T)
print("<J(tau)J(0)> exact =", Cex, "\n             Wick  =", Cw, "\n   diff =", abs(Cex - Cw))
Jex0 = ev(I, Jbf); Jw0 = heat_eq(M, bonds, G00)
print("<J(0)> exact =", Jex0, " Wick =", Jw0, " diff =", abs(Jex0 - Jw0))
JexT = ev(Jbf, I); JwT = heat_eq(M, bonds, GTT)
print("<J(tau)> exact =", JexT, " Wick =", JwT, " diff =", abs(JexT - JwT))
# tau = 0 limit: GT0 = G00, G0T = G00 - 1
Cex0 = np.trace(B2 @ B1 @ Jbf @ Jbf) / Z
Cw0 = heat_tau(M, bonds, G00, G00, G00, G00 - np.eye(V))
print("<J J> equal time exact =", Cex0, " Wick =", Cw0, " diff =", abs(Cex0 - Cw0))

# ---- flavour dependent Green functions (N_FL = 2, HS field coupled to S_z): different propagators for up and down
def bil_s(A, s):
    R = np.zeros((dim, dim), complex)
    for i in range(V):
        for j in range(V):
            R += A[i, j] * cd[idx(i, s)] @ c[idx(j, s)]
    return R
hs = [[0.6 * rh(), 0.5 * rh(), 0.7 * rh()] for s in range(2)]
mbs = lambda k: sla.expm(-bil_s(hs[0][k], 0) - bil_s(hs[1][k], 1))
B1 = mbs(0) @ mbs(1); B2 = mbs(2) @ mbs(1)
Z = np.trace(B2 @ B1)
ev = lambda X, Y: np.trace(B2 @ X @ B1 @ Y) / Z
G00, GTT, GT0, G0T = [[np.zeros((V, V), complex) for s in range(2)] for k in range(4)]
for s in range(2):
    for i in range(V):
        for j in range(V):
            ci, cdj = c[idx(i, s)], cd[idx(j, s)]
            G00[s][i, j] = ev(I, ci @ cdj); GTT[s][i, j] = ev(ci @ cdj, I)
            GT0[s][i, j] = ev(ci, cdj);     G0T[s][i, j] = -ev(cdj, ci)
Cex = ev(Jbf, Jbf); Cw = heat_tau_fl(M, bonds, G00, GTT, GT0, G0T)
print("N_FL=2: <J(tau)J(0)> exact =", Cex, " Wick =", Cw, " diff =", abs(Cex - Cw))
Jex = ev(I, Jbf); Jw = heat_eq_fl(M, bonds, G00)
print("N_FL=2: <J> exact =", Jex, " Wick =", Jw, " diff =", abs(Jex - Jw))
print("N_FL=2 formula with equal flavours vs N_FL=1 formula:",
      abs(heat_tau_fl(M, bonds, [G00[0]] * 2, [GTT[0]] * 2, [GT0[0]] * 2, [G0T[0]] * 2) - heat_tau(M, bonds, G00[0], GTT[0], GT0[0], G0T[0])))
