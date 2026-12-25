#!/usr/bin/env python3
"""Exact references of the test model Bond_Phonon for L = 2 (one bond), independent of ALF (needs numpy).

(a) transfer matrix, all couplings, at the finite dtau of the run.  One slice of the simulation, from the state |s, Q> to |s', Q'>, is
      T(Q', Q) = exp(-M (Q' - Q)^2 / (2 dtau)) exp(-dtau K Q'^2 / 2) exp(-dtau lambda Q' B) V_2 V_1 exp(dtau t B)
    on the 16 fermion states (2 sites, 2 colours) times a grid of N_Q points in Q, V_i = sum_{l=+-1,+-2} gamma_l exp(sqrt(-dtau U/2) eta_l (n_i - 1))/4
    (the four values of the discrete field, summed exactly; so its error of order dtau^4 is in the reference as it is in the run).
    Z = Tr T^Ltrot.  Q is an integration variable of a Gaussian kernel: the sum over the grid (trapezoidal rule) converges faster than any
    power of the spacing.  The error is measured by a second grid that is finer and wider.
(b) lambda = 0:       D(k) = <Q(k) Q(0)> of the free periodic chain of Ltrot coupled oscillators, a Fourier sum.
(c) U = 0:            B commutes with the hopping, so Z = sum_b m_b exp(beta t b + beta lambda^2 b^2 / (2 K)), b = -2..2, m = 1,4,6,4,1;
                      <Q> = -lambda <b>/K, <Q B> = -lambda <b^2>/K, D(k) = D_free(k) + lambda^2 <b^2>/K^2.
Names as in the bin files of the model: Kin = -t <B>, Pot = U/2 <sum_i (n_i-1)^2>, Part = <N>, Q, Q2 = <Q^2>, QB = <Q B>, QQ[k] = D(k),
Ener = Kin + Pot + lambda QB + K/2 Q2 + 1/(2 dtau) - M/(2 dtau^2) <(Q(tau+1)-Q(tau))^2>.
usage: ref_bond_phonon.py [--check]     prints the references of the test (dictionary for bond_phonon_vs_exact.py)
  --check: (a) against (b) and (c), the grid error, and the numbers stored in bond_phonon_vs_exact.py; exit 1 if one is off.
"""
import sys
import numpy as np

BASE = dict(t=1.0, lam=0.7, M=1.0, K=1.0, U=-2.0, beta=2.0, dtau=0.1)
GRID, FINE = (8.0, 0.16), (9.0, 0.12)          # (range, spacing) of the reference and of the convergence check
TOL_GRID, TOL_CLOSED = 1e-8, 1e-8              # absolute; the runs resolve about 1e-2 to 1e-3

def fermions():
    """c_(i,colour) as real 16 x 16 matrices (Jordan-Wigner), then B and n_1, n_2."""
    a, z, one = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.]), np.eye(2)
    c = []
    for m in range(4):
        op = np.eye(1)
        for k in range(4):
            op = np.kron(op, z if k < m else a if k == m else one)
        c.append(op)
    B, n = np.zeros((16, 16)), [np.zeros((16, 16)), np.zeros((16, 16))]
    for s in range(2):
        c1, c2 = c[2 * s], c[2 * s + 1]
        B += c1.T @ c2 + c2.T @ c1
        n[0] += c1.T @ c1
        n[1] += c2.T @ c2
    return B, n

def transfer(p, grid):
    B, n = fermions()
    L, dtau = int(round(p["beta"] / p["dtau"])), p["dtau"]
    half = int(round(grid[0] / grid[1]))
    Q = grid[1] * np.arange(-half, half + 1)
    e, W = np.linalg.eigh(B)
    expB = lambda x: (W * np.exp(x * e)) @ W.T
    s6 = np.sqrt(6.0)
    V = np.eye(16)
    for ni in n:                                # n_i is diagonal in this basis
        d = np.diag(ni) - 1.0
        V = np.diag(sum(g * np.cosh(np.sqrt(-dtau * p["U"] / 2) * eta * d) / 2 for g, eta in
                        ((1 + s6 / 3, np.sqrt(2 * (3 - s6))), (1 - s6 / 3, np.sqrt(2 * (3 + s6)))))) @ V
    A = np.array([np.exp(-dtau * p["K"] * q * q / 2) * expB(-dtau * p["lam"] * q) @ V @ expB(dtau * p["t"]) for q in Q])
    kern = np.exp(-p["M"] * (Q[:, None] - Q[None, :]) ** 2 / (2 * dtau))
    N = len(Q)
    T = np.einsum("xy,xab->xayb", kern, A).reshape(16 * N, 16 * N)
    T /= np.linalg.norm(T, 2)
    powers = [np.eye(16 * N)]
    for k in range(L):
        powers.append(powers[-1] @ T)
    # the slice operator ends with exp(-dtau lambda Q B): the simulation measures at this point of the product
    TL = powers[L].reshape(N, 16, N, 16)
    rho = np.einsum("xaxb->xab", TL)            # diagonal blocks in Q
    Z = np.einsum("xaa->", rho)
    mean = lambda O, f: np.einsum("x,xab,ba->", f, rho, O) / Z
    one, I = np.ones(N), np.eye(16)
    I2 = [(ni - I) @ (ni - I) for ni in n]
    QQ = []
    qs = np.repeat(Q, 16)
    for k in range(L // 2 + 1):
        QQ.append(np.einsum("i,ij,j,ji->", qs, powers[k], qs, powers[L - k]) / Z)
    r = dict(Kin=-p["t"] * mean(B, one), Pot=p["U"] / 2 * mean(I2[0] + I2[1], one), Part=mean(n[0] + n[1], one),
             Q=mean(I, Q), Q2=mean(I, Q * Q), QB=mean(B, Q), QQ=[float(x) for x in QQ])
    return energy(r, p)

def energy(r, p):
    r["Ener"] = (r["Kin"] + r["Pot"] + p["lam"] * r["QB"] + p["K"] / 2 * r["Q2"] + 1 / (2 * p["dtau"])
                 - p["M"] / (2 * p["dtau"] ** 2) * 2 * (r["QQ"][0] - r["QQ"][1]))
    return {k: (v if k == "QQ" else float(v)) for k, v in r.items()}

def closed_form(p):
    """(b) and (c) together: needs U = 0 (then any lambda)."""
    L, dtau = int(round(p["beta"] / p["dtau"])), p["dtau"]
    w = 2 * np.pi * np.arange(L) / L
    prop = 1 / (dtau * p["K"] + 2 * p["M"] / dtau * (1 - np.cos(w)))
    b, m = np.arange(-2, 3), np.array([1., 4., 6., 4., 1.])
    weight = m * np.exp(p["beta"] * p["t"] * b + p["beta"] * p["lam"] ** 2 * b ** 2 / (2 * p["K"]))
    b1, b2 = (weight * b).sum() / weight.sum(), (weight * b * b).sum() / weight.sum()
    x = p["lam"] / p["K"]
    D = [float((prop * np.cos(w * k)).sum() / L + x * x * b2) for k in range(L // 2 + 1)]
    return energy(dict(Kin=-p["t"] * b1, Pot=0.0, Part=2.0, Q=-x * b1, Q2=D[0], QB=-x * b2, QQ=D), p)

def distance(a, b, keys=None):
    keys = keys or a.keys()
    return max(np.max(np.abs(np.subtract(a[k], b[k]))) for k in keys)

CASES = {"U-2": dict(BASE), "U0": dict(BASE, U=0.0)}

def main():
    refs = {name: transfer(p, GRID) for name, p in CASES.items()}
    if "--check" not in sys.argv:
        for name, r in refs.items():
            print('"%s": {%s},' % (name, ", ".join('"%s": %s' % (k, "[%s]" % ", ".join("%.10f" % x for x in v) if k == "QQ"
                                                                    else "%.10f" % v) for k, v in r.items())))
        return
    ok = True
    def report(text, d, tol):
        nonlocal ok
        ok = ok and d < tol
        print("%-78s %.1e  (limit %.0e) %s" % (text, d, tol, "ok" if d < tol else "FAIL"))
    for name, p in CASES.items():
        report("grid error, %s: range, spacing %s against %s" % (name, GRID, FINE), distance(refs[name], transfer(p, FINE)), TOL_GRID)
    free = dict(BASE, lam=0.0)
    report("(b) lambda = 0, U = -2: Q, Q2, QQ against the free chain",
           distance(transfer(free, GRID), closed_form(dict(free, U=0.0)), ("Q", "Q2", "QQ")), TOL_CLOSED)
    report("(c) U = 0, lambda = 0.7: everything against the closed form", distance(refs["U0"], closed_form(CASES["U0"])), TOL_CLOSED)
    # The checks above must be able to fail: the closed form at another lambda is far away.
    report("control: 1/distance to the closed form at lambda = 0.71", 1e-4 / distance(refs["U0"], closed_form(dict(CASES["U0"], lam=0.71))), 1.0)
    from bond_phonon_vs_exact import REF
    for name in CASES:
        report("numbers stored in bond_phonon_vs_exact.py, %s" % name, distance(refs[name], REF[name]), 1e-9)
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
