"""Exact U = 0 heat-current correlator <J_x(tau) J_x(0)> (not divided by volume) on the L1 x L2 square lattice.
J_x = i sum_i ( [h_{i+x}, h_i] + 2 [h_{i+2x}, h_i] )  (+ [h_{i+x+y}, h_i] + [h_{i+x-y}, h_i] with --diag),
h_i = (1/2) sum_{j,s} (T_ij c^+_is c_js + h.c.).  The single-particle matrix of J_x is built by brute force from
dense commutators, independently of the closed form used in ALF.
usage: free_fermion_exact.py L1 L2 beta Ntau [--piflux] [--diag]
"""
import sys
import numpy as np

def lattice_T(L1, L2, piflux, t=1.0):
    V = L1 * L2
    idx = lambda x, y: (x % L1) + L1 * (y % L2)
    T = np.zeros((V, V))
    for x in range(L1):
        for y in range(L2):
            tx = -t * ((-1) ** y if piflux else 1)
            T[idx(x, y), idx(x + 1, y)] += tx; T[idx(x + 1, y), idx(x, y)] += tx
            T[idx(x, y), idx(x, y + 1)] += -t; T[idx(x, y + 1), idx(x, y)] += -t
    return T, idx

def current_matrix(L1, L2, piflux, diag):
    T, idx = lattice_T(L1, L2, piflux)
    V = L1 * L2
    A = []
    for a in range(V):
        P = np.zeros((V, V)); P[a, a] = 1
        A.append(0.5 * (P @ T + T @ P))
    com = lambda a, b: A[a] @ A[b] - A[b] @ A[a]
    M = np.zeros((V, V), complex)
    for x in range(L1):
        for y in range(L2):
            i = idx(x, y)
            M += 1j * com(idx(x + 1, y), i) + 2j * com(idx(x + 2, y), i)
            if diag:
                M += 1j * com(idx(x + 1, y + 1), i) + 1j * com(idx(x + 1, y - 1), i)
    return T, M

def correlator(T, M, beta, taus):
    e, Uv = np.linalg.eigh(T)
    Mt = Uv.conj().T @ M @ Uv
    f = 1.0 / (np.exp(beta * e) + 1.0)
    J = 2 * np.sum(np.diag(Mt) * f)
    C = []
    for tau in taus:
        w = (f * np.exp(tau * e))[:, None] * ((1 - f) * np.exp(-tau * e))[None, :]
        C.append(2 * np.sum(Mt * Mt.T * w) + J * J)
    return J, np.array(C)

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    L1, L2, beta, ntau = int(args[0]), int(args[1]), float(args[2]), int(args[3])
    T, M = current_matrix(L1, L2, "--piflux" in sys.argv, "--diag" in sys.argv)
    assert np.abs(M - M.conj().T).max() < 1e-13
    J, C = correlator(T, M, beta, np.arange(ntau + 1) * beta / ntau)
    print("# <J_x> = %.12e %.12e ; nonzero elements of M: %d" % (J.real, J.imag, np.sum(np.abs(M) > 1e-12)))
    for n, c in enumerate(C):
        print("%3d %.14e %.3e" % (n, c.real, c.imag))
