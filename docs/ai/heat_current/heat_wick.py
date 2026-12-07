"""Reference implementation (prototype of the Fortran code) of the heat current
J = i sum_p w_p [h_{a_p}, h_{b_p}],  h_a = sum_s c^+_s A^a c_s + U (n_{a,up}-1/2)(n_{a,dn}-1/2),
A^a = (P_a T + T P_a)/2, and of its Wick decomposition for flavour-symmetric Green functions.
ALF conventions:
  G00(i,j) = <c_i(0) c^+_j(0)>, GTT(i,j) = <c_i(t) c^+_j(t)>,
  GT0(i,j) = <c_i(t) c^+_j(0)>, G0T(i,j) = -<c^+_j(t) c_i(0)>.
"""
import numpy as np


def heat_setup(T, pairs, U):
    """T: hermitian hopping matrix (H_K = sum_s c^+ T c); pairs: list of (a, b, w), a != b.
    Returns M (dense, J2 = sum_s c^+_s M c_s) and bonds [(a, b, g)] with
    J4 = sum_s sum_bonds (g c^+_a c_b + conj(g) c^+_b c_a)_s (n_a + n_b - 1)_{-s}."""
    V = T.shape[0]
    T2 = T @ T
    M = np.zeros((V, V), complex)
    bonds = []
    for a, b, w in pairs:
        assert a != b
        C = np.zeros((V, V), complex)          # [A^a, A^b]
        C[a, :] += 0.25 * T[a, b] * T[b, :]    # T_ab |a><t_b|
        C[:, b] += 0.25 * T[a, b] * T[:, a]    # T_ab |t_a><b|
        C[a, b] += 0.25 * T2[a, b]
        C[b, :] -= 0.25 * T[b, a] * T[a, :]
        C[:, a] -= 0.25 * T[b, a] * T[:, b]
        C[b, a] -= 0.25 * T2[b, a]
        M += 1j * w * C
        if abs(T[a, b]) > 1e-12:
            bonds.append((a, b, 0.5j * w * U * T[a, b]))
    return M, bonds


def heat_eq(M, bonds, G00, nsun=2):
    """<J> for one configuration (both colours share G00)."""
    V = M.shape[0]
    Gc = np.eye(V) - G00.T                    # Gc(i,j) = <c^+_i c_j>
    res = nsun * np.sum(M * Gc)
    for a, b, g in bonds:
        bb = g * Gc[a, b] + np.conj(g) * Gc[b, a]
        nn = Gc[a, a] + Gc[b, b] - 1.0
        res += 2 * bb * nn
    return res


def heat_tau(M, bonds, G00, GTT, GT0, G0T):
    """<J(tau) J(0)> for one configuration, N_SUN = 2, flavour symmetric."""
    V = M.shape[0]
    G00c = np.eye(V) - G00.T
    GTTc = np.eye(V) - GTT.T
    o0 = np.sum(M * G00c)
    ot = np.sum(M * GTTc)
    W1 = M @ GT0
    W2 = M @ G0T
    cOO = -np.sum(W1 * W2.T)                  # -Tr(M GT0 M G0T)
    res = 4 * ot * o0 + 2 * cOO
    nb = len(bonds)
    b0 = np.zeros(nb, complex); n0 = np.zeros(nb, complex)
    bt = np.zeros(nb, complex); nt = np.zeros(nb, complex)
    cOB = np.zeros(nb, complex); cON = np.zeros(nb, complex)
    cBO = np.zeros(nb, complex); cNO = np.zeros(nb, complex)
    for p, (a, b, g) in enumerate(bonds):
        s = [a, b]
        x = np.array([[0, g], [np.conj(g), 0]])
        b0[p] = g * G00c[a, b] + np.conj(g) * G00c[b, a]
        bt[p] = g * GTTc[a, b] + np.conj(g) * GTTc[b, a]
        n0[p] = G00c[a, a] + G00c[b, b] - 1
        nt[p] = GTTc[a, a] + GTTc[b, b] - 1
        R = G0T[s, :] @ W1[:, s]              # (G0T M GT0)(l,k)
        S = GT0[s, :] @ W2[:, s]              # (GT0 M G0T)(j,i)
        cOB[p] = -np.sum(x * R.T)             # -sum_kl y_kl R(l,k)
        cON[p] = -np.trace(R)
        cBO[p] = -np.sum(x * S.T)
        cNO[p] = -np.trace(S)
    # <J2(t) J4(0)> + <J4(t) J2(0)>
    res += 2 * np.sum((ot * b0 + cOB) * n0 + b0 * (ot * n0 + cON))
    res += 2 * np.sum((bt * o0 + cBO) * nt + bt * (nt * o0 + cNO))
    # <J4(t) J4(0)>
    for p, (a, b, g) in enumerate(bonds):
        s = [a, b]
        x = np.array([[0, g], [np.conj(g), 0]])
        for q, (a2, b2, g2) in enumerate(bonds):
            s2 = [a2, b2]
            y = np.array([[0, g2], [np.conj(g2), 0]])
            P = G0T[np.ix_(s2, s)]
            Q = GT0[np.ix_(s, s2)]
            QP = Q @ P
            cNN = -np.trace(QP)
            cBN = -np.trace(x @ QP)
            QyP = Q @ y @ P
            cNB = -np.trace(QyP)
            cBB = -np.trace(x @ QyP)
            res += 2 * ((bt[p] * b0[q] + cBB) * (nt[p] * n0[q] + cNN)
                        + (bt[p] * n0[q] + cBN) * (nt[p] * b0[q] + cNB))
    return res


def heat_eq_fl(M, bonds, G00):
    """<J> for one configuration with flavour-dependent Green functions: G00 = [G_up, G_dn] (spin-diagonal)."""
    V = M.shape[0]
    Gc = [np.eye(V) - g.T for g in G00]
    res = sum(np.sum(M * gc) for gc in Gc)
    for a, b, g in bonds:
        bb = [g * gc[a, b] + np.conj(g) * gc[b, a] for gc in Gc]
        nn = [gc[a, a] + gc[b, b] - 1.0 for gc in Gc]
        res += bb[0] * nn[1] + bb[1] * nn[0]
    return res


def heat_tau_fl(M, bonds, G00, GTT, GT0, G0T):
    """<J(tau) J(0)> for one configuration with spin-diagonal, flavour-dependent Green functions
    (each argument is a list [up, dn]). Reduces to heat_tau for identical flavours."""
    V = M.shape[0]; nb = len(bonds)
    o0 = [0, 0]; ot = [0, 0]; cOO = [0, 0]
    X = np.zeros((2, 8, nb), complex)      # b0, n0, bt, nt, cOB, cON, cBO, cNO
    for s in range(2):
        G00c = np.eye(V) - G00[s].T; GTTc = np.eye(V) - GTT[s].T
        o0[s] = np.sum(M * G00c); ot[s] = np.sum(M * GTTc)
        W1 = M @ GT0[s]; W2 = M @ G0T[s]
        cOO[s] = -np.sum(W1 * W2.T)
        for p, (a, b, g) in enumerate(bonds):
            sl = [a, b]; x = np.array([[0, g], [np.conj(g), 0]])
            R = G0T[s][sl, :] @ W1[:, sl]; S = GT0[s][sl, :] @ W2[:, sl]
            X[s, :, p] = [g * G00c[a, b] + np.conj(g) * G00c[b, a], G00c[a, a] + G00c[b, b] - 1,
                          g * GTTc[a, b] + np.conj(g) * GTTc[b, a], GTTc[a, a] + GTTc[b, b] - 1,
                          -np.sum(x * R.T), -np.trace(R), -np.sum(x * S.T), -np.trace(S)]
    res = (ot[0] + ot[1]) * (o0[0] + o0[1]) + cOO[0] + cOO[1]
    for s in range(2):
        r = 1 - s
        b0, n0, bt, nt, cOB, cON, cBO, cNO = X[s]
        b0r, n0r, btr, ntr, cOBr, cONr, cBOr, cNOr = X[r]
        res += np.sum((ot[s] * b0 + cOB) * n0r + b0 * (ot[r] * n0r + cONr))
        res += np.sum((bt * o0[s] + cBO) * ntr + bt * (ntr * o0[r] + cNOr))
    for p, (a, b, g) in enumerate(bonds):
        sl = [a, b]; x = np.array([[0, g], [np.conj(g), 0]])
        for q, (a2, b2, g2) in enumerate(bonds):
            s2 = [a2, b2]; y = np.array([[0, g2], [np.conj(g2), 0]])
            c = []
            for s in range(2):
                P = G0T[s][np.ix_(s2, sl)]; Q = GT0[s][np.ix_(sl, s2)]
                QP = Q @ P; QyP = Q @ y @ P
                c.append((-np.trace(x @ QyP), -np.trace(QP), -np.trace(x @ QP), -np.trace(QyP)))   # cBB, cNN, cBN, cNB
            for s in range(2):
                r = 1 - s
                res += ((X[s, 2, p] * X[s, 0, q] + c[s][0]) * (X[r, 3, p] * X[r, 1, q] + c[r][1])
                        + (X[s, 2, p] * X[s, 1, q] + c[s][2]) * (X[r, 3, p] * X[r, 0, q] + c[r][3]))
    return res
