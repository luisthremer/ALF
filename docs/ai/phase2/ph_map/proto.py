#!/usr/bin/env python3
"""Exact DQMC prototype of the PH-mapped point defect (attractive Hubbard, one species matrix, weight det(1+B)^2),
to measure improved estimators of chi_m(pi,pi) before building anything in ALF.

Model (mapped): K = exp(-dtau T), pi flux (t_x = 1, t_y(x) = (-1)^x), V_t = diag exp(g Phi(eta_{i,t})),
g = sqrt(dtau |U| / 2), ALF type-2 fields (eta = +-1, +-2, gamma, Phi), scalar factor gamma(eta) exp(-g Phi(eta)) per
site and slice (alpha = -1/2, two species). Pin exp(h0 n_0) per species at the tau = 0 boundary:
B_t = V_t K (t >= 2), B_1 = V_1 K^1/2 P K^1/2.
Estimators per configuration s (measured after each sweep, sweep = 2 sequential passes over all slices):
  raw : O(s)   = dtau sum_t sum_r eps_r (2 n_r(t) - 1),  n_r(t) = 1 - G_t[r,r]
  (a) : f_a    = (O(s) + R_a O(sbar)) / (1 + R_a),  sbar = -s, R_a = W(sbar)/W(s)                (exact)
  (b) : f_b    = O_h(s) - R_b O_0(s),  R_b = W_0(s)/W_h(s)  (pin off; sum_s W_0 O_0 = 0 by symmetry) (exact)
usage: proto.py L beta U h0 nsweep seed out.npz
"""
import sys, numpy as np

L, beta, U, h0, nsw, seed, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), \
    int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
dtau = 0.1; Lt = int(round(beta / dtau)); N = L * L
rng = np.random.default_rng(seed)
xy = np.array([(i % L, i // L) for i in range(N)]); eps = (-1.0) ** (xy[:, 0] + xy[:, 1])
T = np.zeros((N, N))
for i, (x, y) in enumerate(xy):
    j = (x + 1) % L + y * L; T[i, j] = T[j, i] = -1.0
    j = x + ((y + 1) % L) * L; T[i, j] = T[j, i] = -(-1.0) ** x
w, v = np.linalg.eigh(T)
K = (v * np.exp(-dtau * w)) @ v.T; Kh = (v * np.exp(-0.5 * dtau * w)) @ v.T
s6 = np.sqrt(6.0)
PHI = {1: np.sqrt(2 * (3 - s6)), 2: np.sqrt(2 * (3 + s6))}
GAM = {1: 1 + s6 / 3, 2: 1 - s6 / 3}
vals = np.array([-2, -1, 1, 2])
phi = np.array([-PHI[2], -PHI[1], PHI[1], PHI[2]]); gam = np.array([GAM[2], GAM[1], GAM[1], GAM[2]])
g = np.sqrt(dtau * abs(U) / 2)
assert U < 0
idx = rng.integers(0, 4, size=(Lt, N))          # field index into vals


def Bmat(t, ix, hp):
    V = np.exp(g * phi[ix[t]])
    if t == 0:
        P = np.ones(N); P[0] = np.exp(hp)
        return V[:, None] * (Kh @ (P[:, None] * Kh))
    return V[:, None] * K


def lmul(Bk, udv):
    U_, D, V = udv
    Q, R = np.linalg.qr((Bk @ U_) * D)
    d = np.abs(np.diag(R)); d[d == 0] = 1e-300
    return Q, d, (R / d[:, None]) @ V


ID = (np.eye(N), np.ones(N), np.eye(N))


def right_stacks(ix, hp):
    """Rs[t] = UDV of B(beta,t)^T, t = 0..Lt (B(beta,Lt) = 1)."""
    Rs = [None] * (Lt + 1); Rs[Lt] = ID
    for t in range(Lt - 1, -1, -1):          # B(beta,t)^T = B_{t+1}^T B(beta,t+1)^T, slice t+1 has array index t
        Rs[t] = lmul(Bmat(t, ix, hp).T, Rs[t + 1])
    return Rs


def green(left, right):
    """G = (1 + B(t,0) B(beta,t))^{-1}, left = UDV of B(t,0), right = UDV of B(beta,t)^T; returns G, log|det(1+A)|."""
    Ul, Dl, Vl = left; Q, Dr, Rr = right       # B(beta,t) = Rr^T Dr Q^T
    M = Vl @ Rr.T
    Dlb, Dls = np.maximum(Dl, 1), np.minimum(Dl, 1); Drb, Drs = np.maximum(Dr, 1), np.minimum(Dr, 1)
    X = (Ul.T @ Q) / Dlb[:, None] / Drb[None, :] + (Dls[:, None] * M) * Drs[None, :]
    Xi = np.linalg.inv(X)
    G = (Q / Drb[None, :]) @ Xi @ (Ul.T / Dlb[:, None])
    sgn, ld = np.linalg.slogdet(X)
    return G, ld + np.log(Dlb).sum() + np.log(Drb).sum()


def measure(ix, hp):
    """O = dtau sum_t sum_r eps_r (2 n_r(t) - 1) and log|det(1+B)| for config ix and pin hp."""
    Rs = right_stacks(ix, hp); lf = ID; O = 0.0
    for t in range(Lt):
        lf = lmul(Bmat(t, ix, hp), lf)
        G, ld = green(lf, Rs[t + 1])
        O += dtau * (eps * (2 * (1 - np.diag(G)) - 1)).sum()
    return O, ld


def sweep(ix):
    Rs = right_stacks(ix, h0); lf = ID; acc = 0
    for t in range(Lt):
        lf_prev = lf
        lf = lmul(Bmat(t, ix, h0), lf_prev)
        G, _ = green(lf, Rs[t + 1])
        for i in range(N):
            new = (ix[t, i] + rng.integers(1, 4)) % 4
            dl = np.exp(g * (phi[new] - phi[ix[t, i]])) - 1
            r1 = 1 + dl * (1 - G[i, i])
            ratio = r1 * r1 * gam[new] / gam[ix[t, i]] * np.exp(-g * (phi[new] - phi[ix[t, i]]))
            if rng.random() < ratio:
                acc += 1
                G = G - (dl / r1) * np.outer(G[:, i], (np.eye(N)[i] - G[i, :]))
                ix[t, i] = new
        lf = lmul(Bmat(t, ix, h0), lf_prev)
    return acc / (Lt * N)


rows = []
for n in range(nsw):
    a = sweep(idx); a = sweep(idx)
    Oh, ldh = measure(idx, h0)
    sbar = 3 - idx                                   # eta -> -eta
    Ob, ldb = measure(sbar, h0)
    O0, ld0 = measure(idx, 0.0)
    logRa = 2 * (ldb - ldh) + 2 * g * phi[idx].sum()  # gamma symmetric; exp(-g Phi(-eta))/exp(-g Phi(eta)) = exp(2 g Phi)
    Ra = np.exp(logRa); Rb = np.exp(2 * (ld0 - ldh))
    rows.append((Oh, Ob, O0, logRa, np.log(Rb), a))
    if n % 50 == 0:
        print(n, 'acc %.3f' % a, 'O %.3f' % Oh, flush=True)
    if n % 100 == 0 or n == nsw - 1:
        np.savez(out, rows=np.array(rows), L=L, beta=beta, U=U, h0=h0)
