#!/usr/bin/env python3
"""Independent reference of the Hubbard model of ALF at FINITE dtau: exact enumeration of all HS configurations (stdlib only, no ALF code).

Model (Hamiltonian_Hubbard_smod.F90, Mz = .T.: N_FL = 2 flavours, N_SUN = 1):   H = sum_{ij} c^+_i T_ij c_j + H_int,  T_ii = -mu, T_ij = -t_ij (3-site ring: t = 1 on every bond),
H_int = -(U/2) sum_i (n_up,i - n_dn,i)^2  (the constant U/4 per site is dropped; it is exactly what the type-2 HS decouples).
Trotter / HS (ALF): per time slice t = 1..L (dtau = beta / L) and per flavour s = up (+1), dn (-1)
    B_s(t) = exp(V_s(t)) exp(-dtau T),   V_s(t) = diag( phi(f_i,t) g_s ),   g_up = +sqrt(dtau U / 2),  g_dn = -g_up,
    phi(+-1) = +-sqrt(2 (3 - sqrt 6)),  phi(+-2) = +-sqrt(2 (3 + sqrt 6)),  gamma(+-1) = 1 + sqrt6/3,  gamma(+-2) = 1 - sqrt6/3  (Fields_mod, type 2),
    the scalar exp(phi g alpha), alpha = -1/2, cancels between the two flavours.
Weight of a configuration f:   w(f) = prod_{i,t} gamma(f_it) * det(1 + B_up(L)...B_up(1)) * det(1 + B_dn(L)...B_dn(1)).
Equal-time Green function at tau = 0 (no checkerboard, no symmetrisation): <c_i c^+_j> = [(1 + B(L)...B(1))^-1]_ij, so GRC_ij = <c^+_i c_j> = delta_ij - G_ji.
Observables as in Obser: Kin = sum_s sum_ij T_ij GRC_s,ij, Pot = U sum_i GRC_up,ii GRC_dn,ii, Part = sum_s sum_i GRC_s,ii, Ener = Kin + Pot;
expectation <O> = sum_f w(f) O(f) / sum_f w(f)  (this is what the sign-weighted QMC estimator converges to).
usage: ref_hubbard_enum.py  -> prints the numbers that are hard-coded in hubbard_enum_vs_qmc.py and tempering_vs_enum.py
"""
import cmath, itertools, math, sys

S6 = math.sqrt(6.0)
PHI = {-2: -math.sqrt(2 * (3 + S6)), -1: -math.sqrt(2 * (3 - S6)), 1: math.sqrt(2 * (3 - S6)), 2: math.sqrt(2 * (3 + S6))}
GAM = {-2: 1 - S6 / 3, -1: 1 + S6 / 3, 1: 1 + S6 / 3, 2: 1 - S6 / 3}

def mm(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

def expm(T, x):
    """exp(x T) by scaling and squaring of the Taylor series (small dense matrices, round-off ~1e-16)."""
    n = len(T); k = 0
    nrm = max(sum(abs(T[i][j]) for j in range(n)) for i in range(n)) * abs(x)
    while nrm / 2 ** k > 0.1:
        k += 1
    A = [[x * T[i][j] / 2 ** k for j in range(n)] for i in range(n)]
    R = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]; P = [row[:] for row in R]
    for m in range(1, 25):
        P = [[v / m for v in row] for row in mm(P, A)]
        R = [[R[i][j] + P[i][j] for j in range(n)] for i in range(n)]
    for _ in range(k):
        R = mm(R, R)
    return R

def det_inv(M):
    """determinant and inverse by Gauss-Jordan with partial pivoting."""
    n = len(M); A = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(M)]; d = 1.0
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        if p != c:
            A[c], A[p] = A[p], A[c]; d = -d
        d *= A[c][c]; piv = A[c][c]; A[c] = [v / piv for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0.0:
                f = A[r][c]; A[r] = [vr - f * vc for vr, vc in zip(A[r], A[c])]
    return d, [row[n:] for row in A]

def enumerate_hubbard(T, U, beta, L):
    """T: symmetric single-particle matrix (diagonal -mu, off-diagonal -t_ij); returns the exact expectation values."""
    n = len(T); dtau = beta / L; g0 = math.sqrt(dtau * U / 2.0)
    E = expm(T, -dtau)
    Z = 0.0; acc = {"Kin": 0.0, "Pot": 0.0, "Part": 0.0, "Ener": 0.0, "Zabs": 0.0}
    for f in itertools.product((-2, -1, 1, 2), repeat=n * L):
        w = 1.0; mats = {}
        for sg in (+1, -1):
            B = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
            for t in range(L):
                v = [math.exp(PHI[f[t * n + i]] * sg * g0) for i in range(n)]
                B = mm([[v[i] * E[i][j] for j in range(n)] for i in range(n)], B)     # B(t) = exp(V) exp(-dtau T), later slices to the left
            M = [[B[i][j] + (1.0 if i == j else 0.0) for j in range(n)] for i in range(n)]
            dt, G = det_inv(M); w *= dt; mats[sg] = G
        for x in f:
            w *= GAM[x]
        GRC = {sg: [[(1.0 if i == j else 0.0) - mats[sg][j][i] for j in range(n)] for i in range(n)] for sg in (1, -1)}
        kin = sum(T[i][j] * GRC[sg][i][j] for sg in (1, -1) for i in range(n) for j in range(n))
        pot = U * sum(GRC[1][i][i] * GRC[-1][i][i] for i in range(n))
        part = sum(GRC[sg][i][i] for sg in (1, -1) for i in range(n))
        Z += w; acc["Kin"] += w * kin; acc["Pot"] += w * pot; acc["Part"] += w * part; acc["Ener"] += w * (kin + pot); acc["Zabs"] += abs(w)
    out = {k: acc[k] / Z for k in ("Kin", "Pot", "Part", "Ener")}
    out["avg_sign"] = Z / acc["Zabs"]
    return out

def enumerate_density(T, U, beta, L, N=2):
    """The density decoupling (Mz = .F., N_FL = 1, N colours): H_int = (U/N) sum_i (n_i - N/2)^2, one flavour with
    B(t) = exp(diag(phi(f_i,t) g)) exp(-dtau T), g = sqrt(-dtau U / N), complex weight
    w(f) = prod gamma(f_it) [prod exp(-g phi(f_it) / 2) det(1 + B(L)...B(1))]^N.  Pot = U (N-1) sum_i GRC_ii^2 (two-body part)."""
    n = len(T); dtau = beta / L; g = cmath.sqrt(-dtau * U / N)
    E = expm(T, -dtau)
    slices = []
    for f in itertools.product((-2, -1, 1, 2), repeat=n):
        a = 1.0; x = 0.0
        for y in f:
            a *= GAM[y]; x += PHI[y]
        slices.append((a * cmath.exp(-0.5 * g * x * N), [[cmath.exp(PHI[f[i]] * g) * E[i][j] for j in range(n)] for i in range(n)]))
    acc = dict.fromkeys(("Kin", "Pot", "Part", "Ener"), 0.0); Z = 0.0; Zre = 0.0
    for conf in itertools.product(slices, repeat=L):
        w, B = conf[0]
        for a, B1 in conf[1:]:
            w *= a; B = mm(B1, B)
        dt, G = det_inv([[B[i][j] + (1.0 if i == j else 0.0) for j in range(n)] for i in range(n)])
        w *= dt ** N
        C = [[(1.0 if i == j else 0.0) - G[j][i] for j in range(n)] for i in range(n)]
        kin = N * sum(T[i][j] * C[i][j] for i in range(n) for j in range(n))
        pot = U * (N - 1) * sum(C[i][i] ** 2 for i in range(n))
        part = N * sum(C[i][i] for i in range(n))
        Z += w; Zre += abs(w.real)
        for k, v in (("Kin", kin), ("Pot", pot), ("Part", part), ("Ener", kin + pot)):
            acc[k] += w * v
    out = {k: (v / Z).real for k, v in acc.items()}
    out["avg_sign"] = Z.real / Zre
    return out

# the reference cases of the tests (label: (T matrix, U, beta, L)).  The 4-site ring has four distinct bonds T_ij = -t = -1 (ALF's chain with L1 = 2 has
# the bond twice and its Kin observable counts it twice: KNOWN_ISSUES T15-1; odd rings are not available in the ladder code, so it is not used).
RING4 = lambda mu: [[-mu if i == j else (-1.0 if (i - j) % 4 in (1, 3) else 0.0) for j in range(4)] for i in range(4)]
CASES = {
    "ring4_U4_mu03": (RING4(0.3), 4.0, 1.0, 2),
    "ring4_U2_mu0": (RING4(0.0), 2.0, 1.0, 2),
    "atom_U4_mu05": ([[-0.5]], 4.0, 1.0, 8),          # one site; the t = 0 test has two independent sites: all values x 2
}

DENSITY_CASES = {    # tempering_vs_enum.py
    "ring4_density_U4_mu03": (RING4(0.3), 4.0, 1.0, 2),
    "ring4_density_U4_mu10": (RING4(1.0), 4.0, 1.0, 2),
}

if __name__ == "__main__":
    for k, (T, U, beta, L) in DENSITY_CASES.items():
        print(k, {a: float("%.12g" % b) for a, b in enumerate_density(T, U, beta, L).items()})
    for k, (T, U, beta, L) in CASES.items():
        r = enumerate_hubbard(T, U, beta, L)
        print(k, {a: float("%.12g" % b) for a, b in r.items()})
