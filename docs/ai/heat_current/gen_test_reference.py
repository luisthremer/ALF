"""Reference numbers for testsuite/Prog.tests/36-heat-current.F90, from the reference formulas in heat_wick.py
(which are checked against many-body exact diagonalisation by check_wick_ed.py)."""
import numpy as np
from heat_wick import heat_setup, heat_eq, heat_tau
L1, L2, U = 6, 4, 3.0
V = L1 * L2
idx = lambda x, y: (x % L1) + L1 * (y % L2)
T = np.zeros((V, V), complex)
pairs = []
for x in range(L1):
    for y in range(L2):
        i = idx(x, y)
        tx = -np.exp(0.3j) * (1 + 0.1 * y); ty = -np.exp(-0.2j)
        T[i, idx(x + 1, y)] += tx; T[idx(x + 1, y), i] += np.conj(tx)
        T[i, idx(x, y + 1)] += ty; T[idx(x, y + 1), i] += np.conj(ty)
        T[i, i] += 0.05 * x
        pairs += [(idx(x + 1, y), i, 1.0), (idx(x + 2, y), i, 2.0), (idx(x + 1, y + 1), i, 1.0), (idx(x + 1, y - 1), i, 1.0)]
i, j = np.meshgrid(np.arange(1, V + 1), np.arange(1, V + 1), indexing="ij")
def pg(a, b, c, d):
    G = 0.05 * np.cos(a * i + b * j) + 0.05j * np.sin(c * i - d * j)
    return G + 0.5 * np.eye(V)
G00 = pg(1.1, 0.7, 0.4, 0.9); GTT = pg(0.3, 1.3, 0.8, 0.2); GT0 = pg(0.6, 0.5, 1.2, 0.35) - 0.2 * np.eye(V); G0T = pg(0.9, 0.25, 0.15, 1.05) - 0.8 * np.eye(V)
M, bonds = heat_setup(T, pairs, U)
print("N_M =", np.sum(np.abs(M) > 1e-12), " N_B =", len(bonds))
ct = heat_tau(M, bonds, G00, GTT, GT0, G0T); ce = heat_eq(M, bonds, G00)
print("tau: (%.15e, %.15e)" % (ct.real, ct.imag)); print("eq : (%.15e, %.15e)" % (ce.real, ce.imag))
# N_FL = 2: second flavour with other pseudo Green functions
from heat_wick import heat_eq_fl, heat_tau_fl
G00b = pg(0.2, 0.45, 1.4, 0.1); GTTb = pg(1.7, 0.15, 0.55, 0.65); GT0b = pg(0.35, 0.95, 0.25, 1.15) - 0.2 * np.eye(V); G0Tb = pg(1.25, 0.05, 0.75, 0.3) - 0.8 * np.eye(V)
ct = heat_tau_fl(M, bonds, [G00, G00b], [GTT, GTTb], [GT0, GT0b], [G0T, G0Tb]); ce = heat_eq_fl(M, bonds, [G00, G00b])
print("N_FL=2 tau: (%.15e, %.15e)" % (ct.real, ct.imag)); print("N_FL=2 eq : (%.15e, %.15e)" % (ce.real, ce.imag))
