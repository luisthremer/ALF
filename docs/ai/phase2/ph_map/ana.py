"""usage: ana.py RUN [nskip] [U_orig]. chi_m(pi,pi): ana_tau convention (2 dtau trapezoid on [0,beta/2]) of
C(tau) = sum_r (-1)^(x+y) m_r(tau) from SpinZ_localtau; E: Ener_scal (+ U/2 Part_scal if the run is PH-mapped, N_FL = 1).
Errors: standard error over 20 blocks of bins (ratio with the sign per block)."""
import sys, re, numpy as np
run = sys.argv[1]; nskip = int(sys.argv[2]) if len(sys.argv) > 2 else 0
par = open(run + '/parameters').read()
nfl = int(re.search(r'(?mi)^\s*N_FL\s*=\s*(\d+)', par).group(1))
U = abs(float(re.search(r'(?mi)^\s*ham_U\s*=\s*([-0-9.eEdD+]+)', par).group(1).replace('d', 'e').replace('D', 'e')))
def scal(f):
    a = []
    for l in open(f'{run}/{f}_scal'):
        m = re.findall(r'[-+0-9.Ee]+', l); a.append((float(m[1]), float(m[-1])))
    return np.array(a)
def loc():
    L = open(run + '/SpinZ_localtau').read().split('\n'); i = 0; out = []
    while i < len(L) and L[i].strip():
        h = L[i].split(); i += 1; s, N, Nt, dt = float(h[0]), int(h[2]), int(h[3]), float(h[4]); C = np.zeros(Nt)
        for _ in range(N):
            x, y = (float(v) for v in L[i].split()); i += 1
            C += (-1) ** (round(x) + round(y)) * np.array([float(re.findall(r'[-+0-9.Ee]+', l)[0]) for l in L[i:i + Nt]]); i += Nt
        Lt = Nt - 1; h2 = Lt // 2
        out.append((2 * dt * 0.5 * (C[:h2] + C[1:h2 + 1]).sum(), s))
    return np.array(out)
def me(x, s, nb=20):
    x, s = x[nskip:], s[nskip:]; n = len(x) // nb * nb
    xb = x[:n].reshape(nb, -1).mean(1); sb = s[:n].reshape(nb, -1).mean(1); r = xb / sb
    return xb.sum() / sb.sum(), r.std(ddof=1) / np.sqrt(nb), len(x)
ch = loc(); En = scal('Ener'); Pa = scal('Part')
E = En[:, 0] + (U / 2 * Pa[:, 0] if nfl == 1 else 0)
c = me(ch[:, 0], ch[:, 1]); e = me(E, En[:, 1]); p = me(Pa[:, 0], Pa[:, 1]); sg = me(En[:, 1], np.ones(len(En)))
print(f'{run:28s} N_FL={nfl} bins={c[2]:4d}  chi={c[0]:.5f} +- {c[1]:.5f}   E={e[0]:.4f} +- {e[1]:.4f}   Part={p[0]:.4f}   sign={sg[0]:.6f}')
