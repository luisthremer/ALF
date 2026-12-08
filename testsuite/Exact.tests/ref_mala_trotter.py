#!/usr/bin/env python3
"""Independent reference for the MALA test (mala_vs_ed.py): exact diagonalisation in Fock space of the Hubbard model with CONTINUOUS
Hubbard-Stratonovich fields, at the dtau of the QMC run and at dtau -> 0 (stdlib only, no ALF code).

Model (Hamiltonian_Hubbard_smod.F90, Mz = .T., Continuous = .T.: N_FL = 2, N_SUN = 1):  H = K + H_V on a ring of n sites, K = sum_s sum_ij c^+_is T_ij c_js,
T_ii = -mu, T_ij = -t on the bonds of the ring,  H_V = -(U/2) sum_i (n_up,i - n_dn,i)^2  (= U sum_i n_up n_dn - (U/2) N; at mu = 0 this is the
half-filled Hubbard model U (n_up - 1/2)(n_dn - 1/2) + const).
Continuous HS (Predefined_Int_U_MZ_continuous_HS, S0 of the model): per site and slice a real field phi with weight exp(-phi^2/2) and the vertices
exp(g phi (n_up - 1/2)) exp(-g phi (n_dn - 1/2)), g = sqrt(dtau U).  The Gaussian integral is EXACT:
    int dphi exp(-phi^2/2) exp(g phi A) / sqrt(2 pi) = exp(dtau U A^2 / 2),   A = n_up - n_dn,
so (unlike the discrete type-2 HS of ref_hubbard_enum.py) the only approximation of the QMC is the Trotter step.  With Symm = .F. a slice is
B(t) = exp(V(t)) exp(-dtau T); integrated over the fields this is W = exp(-dtau H_V) exp(-dtau K), and an equal-time observable measured between
two slices has the expectation
    <O>_dtau = Tr[W^L O] / Tr[W^L],   L = beta / dtau          (cyclic: the same for every slice the QMC measures on).
This is what every correct MALA (sequential, global tau, global) must converge to; <O>_0 = Tr[exp(-beta H) O] / Tr[exp(-beta H)] is the plain ED
value (dtau -> 0); the Trotter values approach it as dtau^2 (dtau = 0.2, 0.1, 0.05: E - E_ED = -0.0510, -0.0130, -0.0032).  As a check of
this code the ED energy of hubbard_finT_chain (U = 4) is printed: it reproduces ed_energy of testsuite/test_vs_ed/test_specs.yaml (-1.47261997).
Observables as in Obser: Kin = <K>, Pot = U sum_i <n_up,i n_dn,i>, Part = <N>, Ener = Kin + Pot.
usage: ref_mala_trotter.py  -> prints the numbers that are hard-coded in mala_vs_ed.py
"""
import math

def mm(A, B):
    n, m, p = len(A), len(B), len(B[0])
    Bt = list(zip(*B))
    return [[sum(A[i][k] * Bt[j][k] for k in range(m)) for j in range(p)] for i in range(n)]

def expm(M, x):
    """exp(x M), scaling and squaring of the Taylor series (dense, small)."""
    n = len(M); k = 0
    nrm = max([sum(abs(v) for v in row) for row in M] + [0.0]) * abs(x)
    while nrm / 2 ** k > 0.1:
        k += 1
    A = [[x * M[i][j] / 2 ** k for j in range(n)] for i in range(n)]
    R = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]; P = [row[:] for row in R]
    for m in range(1, 25):
        P = [[v / m for v in row] for row in mm(P, A)]
        R = [[R[i][j] + P[i][j] for j in range(n)] for i in range(n)]
    for _ in range(k):
        R = mm(R, R)
    return R

def sector_ops(n, t, mu, U, nup, ndn):
    """Basis of the sector (N_up, N_dn) (bit i: up at site i, bit n+i: dn at site i) and the matrices K, Pot, A^2 (diagonal ones as lists)."""
    modes = 2 * n
    basis = [s for s in range(1 << modes) if bin(s & ((1 << n) - 1)).count("1") == nup and bin(s >> n).count("1") == ndn]
    index = {s: k for k, s in enumerate(basis)}
    T = [[(-mu if i == j else (-t if (i - j) % n in (1, n - 1) else 0.0)) for j in range(n)] for i in range(n)]
    D = len(basis)
    K = [[0.0] * D for _ in range(D)]
    for k, s in enumerate(basis):
        for sp in (0, 1):
            for i in range(n):
                for j in range(n):
                    if T[i][j] == 0.0:
                        continue
                    a, b = sp * n + i, sp * n + j          # c^+_a c_b
                    if not (s >> b) & 1:
                        continue
                    s1 = s & ~(1 << b)
                    sign = (-1) ** bin(s1 & ((1 << b) - 1)).count("1")
                    if (s1 >> a) & 1:
                        continue
                    sign *= (-1) ** bin(s1 & ((1 << a) - 1)).count("1")
                    K[index[s1 | (1 << a)]][k] += sign * T[i][j]
    nupdn = [sum(((s >> i) & 1) * ((s >> (n + i)) & 1) for i in range(n)) for s in basis]
    A2 = [sum((((s >> i) & 1) - ((s >> (n + i)) & 1)) ** 2 for i in range(n)) for s in basis]
    return K, [U * x for x in nupdn], A2, nup + ndn

def thermal(n, t, mu, U, beta, L=None):
    """{Kin, Pot, Part, Ener}: Trotter (W = exp(-dtau H_V) exp(-dtau K), L slices) or, with L = None, exact exp(-beta H)."""
    Z = 0.0; acc = {"Kin": 0.0, "Pot": 0.0, "Part": 0.0}
    for nup in range(n + 1):
        for ndn in range(n + 1):
            K, pot, A2, N = sector_ops(n, t, mu, U, nup, ndn)
            D = len(K)
            if L is None:
                H = [[K[i][j] + (-(U / 2.0) * A2[i] if i == j else 0.0) for j in range(D)] for i in range(D)]
                R = expm(H, -beta)
            else:
                dtau = beta / L
                eK = expm(K, -dtau)
                W = [[math.exp(dtau * U / 2.0 * A2[i]) * eK[i][j] for j in range(D)] for i in range(D)]
                R = [[1.0 if i == j else 0.0 for j in range(D)] for i in range(D)]
                for _ in range(L):
                    R = mm(W, R)
            Z += sum(R[i][i] for i in range(D))
            RK = mm(R, K)
            acc["Kin"] += sum(RK[i][i] for i in range(D))
            acc["Pot"] += sum(R[i][i] * pot[i] for i in range(D))
            acc["Part"] += N * sum(R[i][i] for i in range(D))
    out = {k: v / Z for k, v in acc.items()}
    out["Ener"] = out["Kin"] + out["Pot"]
    return out

# the cases of mala_vs_ed.py (label: n sites, t, mu, U, beta, L)
CASES = {"ring4_U2_beta2_dtau0.2": (4, 1.0, 0.0, 2.0, 2.0, 10)}

if __name__ == "__main__":
    for k, (n, t, mu, U, beta, L) in CASES.items():
        print(k, "Trotter dtau = %g:" % (beta / L), {a: float("%.12g" % b) for a, b in thermal(n, t, mu, U, beta, L).items()})
        print(k, "ED dtau -> 0:     ", {a: float("%.12g" % b) for a, b in thermal(n, t, mu, U, beta).items()})
    # check of this code against an ED value computed elsewhere: ed_energy of hubbard_finT_chain in testsuite/test_vs_ed/test_specs.yaml
    print("test_vs_ed hubbard_finT_chain (U = 4, beta = 2): ED %.8f (test_specs.yaml: -1.47261997)" % thermal(4, 1.0, 0.0, 4.0, 2.0)["Ener"])
