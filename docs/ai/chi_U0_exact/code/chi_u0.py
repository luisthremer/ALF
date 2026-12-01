"""Exact U = 0 response of the half-filled pi-flux square lattice to ALF's space-time point defect.

Reproduces ALF branch production-QCF-pinning, Hamiltonian_Hubbard_smod.F90 with ham_h0 /= 0, N_FL = 2,
Symm = .T. (Checkerboard is ignored by ALF in the pinning branch: Op_T(1,nf) is the dense hopping matrix).

ALF conventions reproduced (see README.md):
  H   = exp(-Dtau T)                         dense hopping, T = Op_T(1)%O = -t * Generic_hopping phases
  P_t = exp(g_eff(t) O_pin), g_eff(t) = (g_t(t) + g_t(t-1))/2   (Symm), g_t(1) = -1, else 0
        -> half pin P = exp(+-h0/2) at pin site on slices t = 1 and t = 2 (flavour 1: +, flavour 2: -)
  B_t = H P_t,  G(n) = (1 + B_n..B_1 B_L..B_{n+1})^{-1}
  measured: G~(n) = H^{1/2} Q_n G(n) Q_n^{-1} H^{-1/2}, Q_1 = exp(-g_t(1)/2 O_pin) = P, Q_n = 1 otherwise
  => G~(n) = (1 + H^{n-1/2} P H P H^{L-n-1/2})^{-1}       n = 1..Ltrot  (n = 0 is the same as n = Ltrot)
  SpinZ_localtau(r, n) = Grc_1(r,r) - Grc_2(r,r) = G~_2(r,r) - G~_1(r,r)

Fast method: P = 1 + c|p><p| makes the word a rank-2 update of H^Ltrot, so Woodbury gives G~(n) from the free
Green function; with a gauge of 2x1 magnetic unit cell everything is a sum over the magnetic Brillouin zone.
"""
import numpy as np


# ----------------------------------------------------------------------------------------------
# ALF lattice and hopping (dense, ALF gauge) -- used for validation only
# ----------------------------------------------------------------------------------------------
def alf_lattice(L):
    """Latt%list in ALF order: i1 outer, i2 inner, coordinates in (-L/2, L/2]."""
    lst = []
    for i1 in range(-L, L + 1):
        for i2 in range(-L, L + 1):
            if -L / 2 < i1 <= L / 2 and -L / 2 < i2 <= L / 2:
                lst.append((i1, i2))
    lst = np.array(lst)
    inv = {tuple(v): n for n, v in enumerate(lst)}
    return lst, inv


def _npbc_RB(x, L):
    """npbc_R_B for L1=(L,0), L2=(0,L): x = xr + N1*L1 + N2*L2."""
    x = np.array(x, dtype=float)
    N1 = N2 = 0
    eps = 1e-10
    for (d1, d2) in [(0, 1), (1, 0), (-1, 1), (1, 1)]:
        xp = np.array([d1 * L, d2 * L], dtype=float)
        X = x @ xp / (xp @ xp)
        if X >= 0.5 + eps:
            x -= xp; N1 += d1; N2 += d2
        if X <= -0.5 + eps:
            x += xp; N1 -= d1; N2 -= d2
    return x, N1, N2


def alf_hopping(L, t=1.0, N_Phi=None):
    """Op_T(1,nf)%O of the pinning branch (square lattice, Phi_X = Phi_Y = 0, Bulk irrelevant)."""
    if N_Phi is None:
        N_Phi = L * L // 2
    lst, inv = alf_lattice(L)
    N = L * L
    T = np.zeros((N, N), complex)
    B = N_Phi / float(L * L)
    for i in range(N):
        xi = lst[i].astype(float)
        for (d1, d2) in [(0, 1), (1, 0)]:          # bond list of Set_Default_hopping_parameters_square
            xj = xi + np.array([d1, d2], float)
            xjp, N1, N2 = _npbc_RB(xj, L)
            dx = xj - xi
            Z = np.exp(-1j * 2 * np.pi * B * dx[0] * (xj[1] + xi[1]) / 2.0)
            chi = -2 * np.pi * B * (N2 * L) * (xjp[0] + N1 * L)     # Chi(N2*L2_p, xjp + N1*L1_p, B)
            Z *= np.exp(-1j * chi)                                   # second Chi term vanishes (x_p(2) = 0)
            j = inv[(int(round(xjp[0])), int(round(xjp[1])))]
            T[i, j] = -t * Z
            T[j, i] = np.conj(-t * Z)
    return T, lst


def alf_pin_index(L):
    """pin_site = Latt%N/2 - L/2 (1-based) -> 0-based index."""
    return L * L // 2 - L // 2 - 1


def dense_localtau(L, beta, dtau=0.1, h0=1.0, t=1.0):
    """Brute force (products of B matrices, ALF gauge). Returns m[n, site] for n = 0..Ltrot, ALF site order."""
    Lt = int(round(beta / dtau))
    T, lst = alf_hopping(L, t)
    p = alf_pin_index(L)
    w, U = np.linalg.eigh(T)
    H = (U * np.exp(-dtau * w)) @ U.conj().T
    Hh = (U * np.exp(-dtau * w / 2)) @ U.conj().T
    Hhi = (U * np.exp(+dtau * w / 2)) @ U.conj().T
    N = L * L
    gt = np.zeros(Lt + 1); gt[1] = -1.0           # g_t(1..Lt), index 0 unused
    m = np.zeros((Lt + 1, N))
    diags = []
    for sgn in (+1, -1):                           # flavour 1: O_pin = -h0, flavour 2: +h0
        Opin = np.zeros(N); Opin[p] = -sgn * h0
        def Pmat(g):
            return np.diag(np.exp(g * Opin))
        Bs = []
        for tt in range(1, Lt + 1):
            tm1 = tt - 1 if tt > 1 else Lt
            geff = 0.5 * (gt[tt] + gt[tm1])
            Bs.append(H @ Pmat(geff))
        d = np.zeros((Lt + 1, N))
        for n in range(0, Lt + 1):
            M = np.eye(N, dtype=complex)
            for tt in list(range(n + 1, Lt + 1)) + list(range(1, n + 1)):   # B_n..B_1 B_L..B_{n+1}
                M = Bs[tt - 1] @ M
            G = np.linalg.inv(np.eye(N) + M)
            nt = n if n > 0 else Lt
            Q = Pmat(0.5 * gt[nt]); Qi = Pmat(-0.5 * gt[nt])
            Gs = Hh @ Q @ G @ Qi @ Hhi
            d[n] = np.real(np.diag(Gs))
        diags.append(d)
    m = diags[1] - diags[0]                        # Grc_1 - Grc_2 = G_2 - G_1
    return m, lst


# ----------------------------------------------------------------------------------------------
# Fast exact method (momentum space, 2x1 magnetic cell gauge)
# ----------------------------------------------------------------------------------------------
def _fermi_weight(x, beta, e):
    """e^{-x e} / (1 + e^{-beta e}), stable for -dtau <= x <= beta + dtau."""
    out = np.empty(np.broadcast(x, e).shape)
    x = np.broadcast_to(x, out.shape); e = np.broadcast_to(e, out.shape)
    pos = e >= 0
    out[pos] = np.exp(-x[pos] * e[pos]) / (1.0 + np.exp(-beta * e[pos]))
    neg = ~pos
    out[neg] = np.exp((beta - x[neg]) * e[neg]) / (1.0 + np.exp(beta * e[neg]))
    return out


class PiFlux:
    """Bloch bands of T = -t sum (c+c), x-bonds -t, y-bonds -t(-1)^x. Site r=(x,y), orbital x mod 2.
    Pin at origin (orbital 0). S = (-1)^{x+y} maps (kx,ky) -> (kx, ky+pi) with sigma_z on orbitals."""

    def __init__(self, L, t=1.0):
        assert L % 2 == 0
        self.L = L
        kx = 2 * np.pi * np.arange(L // 2) / L
        ky = 2 * np.pi * np.arange(L) / L
        KX, KY = np.meshgrid(kx, ky, indexing="ij")           # shape (L/2, L)
        h = np.zeros(KX.shape + (2, 2))
        h[..., 0, 0] = -2 * t * np.cos(KY)
        h[..., 1, 1] = +2 * t * np.cos(KY)
        h[..., 0, 1] = h[..., 1, 0] = -2 * t * np.cos(KX)
        self.e, self.u = np.linalg.eigh(h)                     # e (L/2,L,2), u (L/2,L,2orb,2band)
        self.Nc = KX.size
        self.shiftQ = (np.arange(L) + L // 2) % L              # ky -> ky + pi

    def col(self, fvals):
        """2-vector  sum_s u_ks f(e_ks) conj(u_ks[0])  per k; fvals shape (L/2, L, 2)."""
        return np.einsum("xyas,xys,xys->xya", self.u, fvals, self.u[:, :, 0, :])

    def local(self, fvals):
        """<p|f(T)|p>."""
        return np.sum(self.u[:, :, 0, :] ** 2 * fvals) / self.Nc

    def stag(self, cu, cv):
        """<p| f_u(T) S f_v(T) |p> from col(f_u), col(f_v) (real f)."""
        cuq = cu[:, self.shiftQ, :]
        return np.sum(cuq[..., 0] * cv[..., 0] - cuq[..., 1] * cv[..., 1]) / self.Nc


def stag_response(L, beta, dtau=0.1, h0=1.0, t=1.0, model=None, symmetric_shortcut=False):
    """C(n) = sum_r (-1)^{x+y} SpinZ_localtau(r, n), n = 0..Ltrot. Exact (Woodbury), O(L^2 * Ltrot)."""
    Lt = int(round(beta / dtau))
    beta = Lt * dtau
    m = model if model is not None else PiFlux(L, t)
    e = m.e
    F = lambda x: _fermi_weight(x, beta, e)
    hpp = m.local(np.exp(-dtau * e))
    rho = lambda k: m.local(F(k * dtau))
    a_plus_b = Lt - 1
    C = np.zeros(Lt + 1)
    for flav, sgn in ((1, +1.0), (2, -1.0)):
        c = np.exp(sgn * h0 / 2) - 1.0
        K = np.array([[1 + c * rho(a_plus_b + 1) + c * c * hpp * rho(a_plus_b),
                       c * rho(a_plus_b + 2) + c * c * hpp * rho(a_plus_b + 1)],
                      [c * rho(a_plus_b), 1 + c * rho(a_plus_b + 1)]])      # K[j, i] = delta + Y_j G0 X_i
        Ki = np.linalg.inv(K)                                              # Ki[i, j]
        lr = np.zeros(Lt + 1)
        nmax = Lt if symmetric_shortcut is False else Lt // 2
        for n in sorted(set(range(1, nmax + 1)) | {Lt}):
            a = n - 0.5
            b = Lt - n - 0.5
            ca, ca1 = m.col(F(a * dtau)), m.col(F((a + 1) * dtau))
            cb, cb1 = m.col(F(b * dtau)), m.col(F((b + 1) * dtau))
            # <gamma_1| = c<p|F_{b+1} + c^2 hpp <p|F_b ,  <gamma_2| = c<p|F_b ; |g_1> = F_a|p>, |g_2> = F_{a+1}|p>
            s_b_a, s_b_a1 = m.stag(cb, ca), m.stag(cb, ca1)
            s_b1_a, s_b1_a1 = m.stag(cb1, ca), m.stag(cb1, ca1)
            gS = np.array([[c * s_b1_a + c * c * hpp * s_b_a, c * s_b1_a1 + c * c * hpp * s_b_a1],
                           [c * s_b_a, c * s_b_a1]])                        # gS[j, i] = <gamma_j|S|g_i>
            lr[n] = np.sum(Ki.T * gS)                                       # sum_ij Ki[i,j] gS[j,i]
        if nmax < Lt:                    # C(n) = C(Ltrot - n) exactly (transpose + gauge argument, README)
            lr[Lt - nmax:Lt] = lr[1:nmax + 1][::-1]
        lr[0] = lr[Lt]
        # G~_sigma stag-diag sum = const - lr_sigma ;  m = G_2 - G_1  ->  C = lr_1 - lr_2
        C += lr if flav == 1 else -lr
    return C


def chis(C, dtau):
    """chi_a: plain sum over r and the Ltrot distinct slices (n = 0..Ltrot-1), no dtau.
    chi_b: ALF ana_tau 'PH' susceptibility: 2*dtau * trapezoid over n = 0..Ltrot/2 (bins_raw, not symmetrised)."""
    Lt = len(C) - 1
    chi_a = np.sum(C[:Lt])
    h = Lt // 2
    chi_b = 2 * dtau * np.sum(0.5 * (C[:h] + C[1:h + 1]))
    return chi_a, chi_b
