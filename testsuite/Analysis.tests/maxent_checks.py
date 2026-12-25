#!/usr/bin/env python3
"""End-to-end checks of Max_SAC.out on synthetic data (a Gaussian spectrum at omega = 2, beta = 4).

Usage: maxent_checks.py <Max_SAC.out> <case> [<work folder>]

green       #295: the real-frequency Green function of the PH channel is the sum over the poles of the written spectrum,
            with S(-w) = exp(-beta w) S(w).
grid        #296: the spectrum the classic method writes, put into the kernel at the written frequencies, is the fit.
restart     #296: two runs of 4 bins, the second from the dump of the first, give what one run of 8 bins gives.
covariance  #296: fewer bins than time slices stop the program with a message, no NaN is written.
"""
import math
import os
import random
import shutil
import subprocess
import sys

BETA, SLICES, PI = 4.0, 40, math.pi


def kernel(channel, tau, w):
    k = math.exp(-tau*w)
    if channel == 'PH':
        k += math.exp(-(BETA-tau)*w)
    return k/(PI*(1 + math.exp(-BETA*w)))


def folder(root, name, channel, stochastic, bins, n_cov=0, nbins=100, err=1e-2):
    """Write g_dat and parameters."""
    d = os.path.join(root, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    rnd = random.Random(3)
    lo = 0.0 if channel == 'PH' else -6.0
    dw = (6.0-lo)/2000
    ws = [lo + (i+0.5)*dw for i in range(2000)]
    a = [math.exp(-(w-2.0)**2/(2*0.3**2)) for w in ws]
    norm = sum(a)*dw
    nt = SLICES//2 + 1 if channel == 'PH' else SLICES + 1
    dtau = BETA/SLICES
    g = [sum(x*kernel(channel, i*dtau, w) for x, w in zip(a, ws))*dw/norm for i in range(nt)]
    e = [err*x for x in g]
    with open(os.path.join(d, 'g_dat'), 'w') as f:
        f.write('%d %d %g 1 %s\n' % (nt, nbins, BETA, channel))
        for i in range(nt):
            f.write('%.14e %.17e %.17e\n' % (i*dtau, g[i] + rnd.gauss(0, e[i]), e[i]))
        if n_cov:
            data = [[rnd.gauss(0, 1)*e[i]*math.sqrt(nbins) for i in range(nt)] for _ in range(nbins)]
            mean = [sum(r[i] for r in data)/nbins for i in range(nt)]
            for i in range(nt):
                for j in range(nt):
                    c = sum((r[i]-mean[i])*(r[j]-mean[j]) for r in data)
                    f.write('%.17e\n' % (c/nbins/(nbins-1)))
    with open(os.path.join(d, 'parameters'), 'w') as f:
        f.write('&VAR_errors\nN_skip=0, N_rebin=1, N_Cov=%d, N_Back=0, N_auto=0\n/\n' % n_cov)
        f.write('&VAR_Max_Stoch\nNgamma=50, Om_st=%g, Om_en=6.0, NDis=120, NBins=%d, NSweeps=20, Nwarm=0, N_alpha=12,\n'
                'alpha_st=1.0, R=1.2, Checkpoint=.true., Tolerance=0.1, Stochastic=.%s.\n/\n'
                % (lo, bins, 'true' if stochastic else 'false'))
    return d


def run(exe, d):
    return subprocess.run([exe], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=250)


def table(d, name, first=0):
    """The numbers of a file as finite floats; column "X" of the Green files is skipped with first = 1."""
    with open(os.path.join(d, name)) as f:
        rows = [[float(x) for x in line.split()[first:]] for line in f]
    if not rows or not all(math.isfinite(x) for r in rows for x in r):
        sys.exit('FAIL: %s is empty or holds a number that is not finite' % name)
    return rows


def solve(m):
    """Gauss elimination with pivoting of the n x (n+1) system m."""
    n = len(m)
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(m[k][i]))
        m[i], m[p] = m[p], m[i]
        for k in range(i+1, n):
            f = m[k][i]/m[i][i]
            m[k] = [x - f*y for x, y in zip(m[k], m[i])]
    x = [0.0]*n
    for i in reversed(range(n)):
        x[i] = (m[i][n] - sum(m[i][j]*x[j] for j in range(i+1, n)))/m[i][i]
    return x


def case_green(exe, root):
    d = folder(root, 'green', 'PH', True, 4)
    if run(exe, d).returncode:
        sys.exit('FAIL: Max_SAC stopped')
    green = table(d, 'Green', 1)
    a = table(d, 'Aom_ps_2')
    h = a[1][0] - a[0][0]
    poles = [(r[0], r[1]) for r in a] + [(-r[0], math.exp(-BETA*r[0])*r[1]) for r in a if r[0] > 1e-5]
    worst = max(abs(complex(re, im) + h/PI*sum(w/(x-p+1j*h) for p, w in poles)) for x, re, im in green)
    scale = max(abs(complex(r[1], r[2])) for r in green)
    return worst < 1e-10*scale, 'largest deviation from the sum over poles %.1e of %.1e' % (worst, scale)


def case_grid(exe, root):
    d = folder(root, 'grid', 'P', False, 4)
    if run(exe, d).returncode:
        sys.exit('FAIL: Max_SAC stopped')
    green = table(d, 'Green_cl', 1)
    x = [r[0] for r in green]
    h = x[1] - x[0]
    a = solve([[h/PI*h/((y-z)**2 + h*h) for z in x] + [r[2]] for y, r in zip(x, green)])
    worst = 0.0
    for tau, _, _, fit in table(d, 'Data_out_cl'):
        worst = max(worst, abs(h*sum(b*kernel('P', tau, w) for b, w in zip(a, x))/fit - 1))
    return worst < 1e-9, 'largest relative deviation of the fit %.1e' % worst


def case_restart(exe, root):
    one = folder(root, 'one', 'P', True, 8)
    two = folder(root, 'two', 'P', True, 4)
    for d in (one, two, two):
        if run(exe, d).returncode:
            sys.exit('FAIL: Max_SAC stopped')
    names = ['Aom_%d' % i for i in range(1, 13)] + ['Green', 'dump_conf', 'dump_Aom', 'energies']
    bad = [n for n in names if table(one, n, n == 'Green') != table(two, n, n == 'Green')]
    return not bad, 'files that differ: %s' % (' '.join(bad) or 'none')


def case_covariance(exe, root):
    for stochastic in (True, False):
        r = run(exe, folder(root, 'cov%d' % stochastic, 'P', stochastic, 3, n_cov=1, nbins=20))
        if r.returncode == 0 or 'covariance matrix' not in r.stdout:
            return False, 'stochastic=%s: status %d, no message' % (stochastic, r.returncode)
    d = folder(root, 'cov_ok', 'P', True, 3, n_cov=1, nbins=200)
    r = run(exe, d)
    return r.returncode == 0 and bool(table(d, 'energies')), '200 bins: status %d' % r.returncode


def main():
    exe, case = os.path.abspath(sys.argv[1]), sys.argv[2]
    root = sys.argv[3] if len(sys.argv) > 3 else 'maxent_checks.run'
    ok, text = globals()['case_' + case](exe, os.path.abspath(root))
    print('%s: maxent %s: %s' % ('PASS' if ok else 'FAIL', case, text))
    sys.exit(not ok)


if __name__ == '__main__':
    main()
