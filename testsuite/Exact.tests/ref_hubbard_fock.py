#!/usr/bin/env python3
"""Independent reference of the Hubbard model of ALF at FINITE dtau for the CONTINUOUS HS field (stdlib only, no ALF code).

For a continuous field the HS sum cannot be enumerated; instead the Trotter product is evaluated in Fock space, where the field is integrated
out exactly.  Model (Hamiltonian_Hubbard_smod.F90, Mz = .T.: N_FL = 2, N_SUN = 1; Predefined_Int_U_MZ_continuous_HS): per time slice and site
    int dphi exp(-phi^2/2)/sqrt(2 pi) exp(g phi (n_up - n_dn)) = exp(dtau U m^2 / 2),   g = sqrt(dtau U),   m = n_up - n_dn
(the alpha = -1/2 shifts of the two flavours cancel; S0 = phi^2/2 in Ham_Langevin_HMC_S0 / S0), so the QMC samples exactly
    Z = Tr[(D exp(-dtau H_T))^L],   D = prod_i w(m_i),  w(m) = exp(dtau U m^2 / 2),   H_T = sum_{s,ij} T_ij c^+_{is} c_{js},  T_ii = -mu,
the same Trotter order as ref_hubbard_enum.py (B(t) = exp(V(t)) exp(-dtau T), no checkerboard, no symmetrisation), and the equal-time
observables at the slice boundary are <O> = Tr[(D exp(-dtau H_T))^L O] / Z with Kin = <H_T>, Pot = U sum_i <n_up,i n_dn,i>, Part = <N>,
Ener = Kin + Pot (what Obser measures).  N_up and N_dn are conserved, so the trace runs over the (N_up, N_dn) blocks.
Check of the Fock-space code: with the discrete type-2 weights w(m) = sum_eta gamma_eta exp(sqrt(dtau U / 2) phi_eta m) instead of the Gaussian
it reproduces the exact enumeration of ref_hubbard_enum.py (RING_U4, RING_U2 of hubbard_enum_vs_qmc.py) to 1e-11 (`--check`).
usage: ref_hubbard_fock.py [--check]  -> prints the numbers hard-coded in hmc_vs_exact.py
"""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_hubbard_enum import expm, mm, PHI, GAM

def one_spin_hopping(T):
    """Many-body matrix of sum_ij T_ij c^+_i c_j on the 2^n states of one spin (bit i = site i occupied; Jordan-Wigner order of the sites)."""
    n = len(T); N = 2 ** n
    H = [[0.0] * N for _ in range(N)]
    for b in range(N):
        for j in range(n):
            if not b >> j & 1:
                continue
            b1 = b ^ (1 << j); s1 = (-1) ** bin(b1 & ((1 << j) - 1)).count("1")       # c_j
            for i in range(n):
                if b1 >> i & 1:
                    continue
                a = b1 | (1 << i); s2 = (-1) ** bin(b1 & ((1 << i) - 1)).count("1")  # c^+_i
                H[a][b] += T[i][j] * s1 * s2
    return H

def fock_hubbard(T, U, beta, L, w):
    """w(m): interaction weight per site and slice for m = n_up - n_dn in {-1, 0, 1}.  Returns Kin, Pot, Part, Ener."""
    n = len(T); N = 2 ** n; dtau = beta / L
    H1 = one_spin_hopping(T)
    E1 = expm(H1, -dtau)                                  # exp(-dtau H_T) of one spin; H_T = H1 (x) 1 + 1 (x) H1, both spins commute
    pop = [bin(b).count("1") for b in range(N)]
    Z = 0.0; acc = {"Kin": 0.0, "Pot": 0.0, "Part": 0.0}
    for nu in range(n + 1):
        for nd in range(n + 1):
            bu = [b for b in range(N) if pop[b] == nu]; bd = [b for b in range(N) if pop[b] == nd]
            basis = [(u, d) for u in bu for d in bd]
            dvec = [math.prod(w(((u >> i) & 1) - ((d >> i) & 1)) for i in range(n)) for u, d in basis]
            M = [[dvec[a] * E1[ua][ub] * E1[da][db] for (ub, db) in basis] for a, (ua, da) in enumerate(basis)]
            R = [[1.0 if i == j else 0.0 for j in range(len(basis))] for i in range(len(basis))]
            P, k = M, L                                   # R = M^L by repeated squaring
            while k:
                if k & 1:
                    R = mm(R, P)
                k >>= 1
                if k:
                    P = mm(P, P)
            Z += sum(R[a][a] for a in range(len(basis)))
            # <H_T>: Tr[R H_T] = sum_ab R_ab (H_T)_ba
            for a, (ua, da) in enumerate(basis):
                for b, (ub, db) in enumerate(basis):
                    h = (H1[ub][ua] if db == da else 0.0) + (H1[db][da] if ub == ua else 0.0)
                    if h:
                        acc["Kin"] += R[a][b] * h
                acc["Pot"] += R[a][a] * U * sum(((ua >> i) & 1) * ((da >> i) & 1) for i in range(n))
                acc["Part"] += R[a][a] * (nu + nd)
    out = {k: v / Z for k, v in acc.items()}
    out["Ener"] = out["Kin"] + out["Pot"]
    return out

def ring(n, t, mu):
    T = [[0.0] * n for _ in range(n)]
    for i in range(n):
        T[i][i] = -mu
        T[i][(i + 1) % n] = T[(i + 1) % n][i] = -t
    return T

def gauss(dtau, U):
    return lambda m: math.exp(dtau * U * m * m / 2.0)

def type2(dtau, U):
    g0 = math.sqrt(dtau * U / 2.0)
    return lambda m: sum(GAM[e] * math.exp(g0 * PHI[e] * m) for e in PHI)

# label: (T, U, beta, L) of the continuous-field cases of hmc_vs_exact.py
CASES = {"ring4_U4_beta1": (ring(4, 1.0, 0.0), 4.0, 1.0, 10),
         "ring4_U4_mu03_beta1": (ring(4, 1.0, 0.3), 4.0, 1.0, 10),
         "ring4_U4_beta5": (ring(4, 1.0, 0.0), 4.0, 5.0, 50)}

if __name__ == "__main__":
    if "--check" in sys.argv:
        # the two ring cases of hubbard_enum_vs_qmc.py (discrete type-2 field, enumerated there)
        ref = {"RING_U4": ((ring(4, 1.0, 0.3), 4.0, 1.0, 2), {"Kin": -3.96086766489, "Pot": 1.70382855613, "Part": 4.15054502602, "Ener": -2.25703910876}),
               "RING_U2": ((ring(4, 1.0, 0.0), 2.0, 1.0, 2), {"Kin": -2.94179024544, "Pot": 1.27217728103, "Part": 4.0, "Ener": -1.66961296441})}
        worst = 0.0
        for lab, ((T, U, beta, L), r) in ref.items():
            o = fock_hubbard(T, U, beta, L, type2(beta / L, U))
            for k in r:
                worst = max(worst, abs(o[k] - r[k])); print("%s %-5s fock %.11f  enum %.11f" % (lab, k, o[k], r[k]))
        print("largest difference %.1e: %s" % (worst, "OK" if worst < 1e-9 else "MISMATCH")); sys.exit(0 if worst < 1e-9 else 1)
    for lab, (T, U, beta, L) in CASES.items():
        o = fock_hubbard(T, U, beta, L, gauss(beta / L, U))
        print(lab, {k + "_scal": round(v, 11) for k, v in o.items()})
