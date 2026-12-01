#!/usr/bin/env python3
"""Drift of observables of mixed-precision runs against the FP64 run (same seed, text output of a non-HDF5 build).
usage: drift_l8.py SKIP REF_DIR DIR ...
Per run: energy (Ener_scal, sign-weighted bin means) mean +- error over bins after SKIP; SpinZ_localtau (all cells x tau): chi^2/dof
of the difference to REF (independent errors assumed; after the chains decorrelate this is the right test), and the largest |z|.
Also the first bin where the bin values differ from REF (trajectory divergence)."""
import sys, os, math
import numpy as np

def scal(d, name):
    v = []
    for line in open(os.path.join(d, name)):
        p = line.replace("(", " ").replace(")", " ").replace(",", " ").split()
        v.append((float(p[1]), float(p[3])))          # (Re obs, sign)
    return np.array(v)

def localtau(d):
    L = open(os.path.join(d, "SpinZ_localtau")).read().split("\n")
    bins, i = [], 0
    while i < len(L) and L[i].strip():
        h = L[i].split(); sgn, nunit, nt = float(h[0]), int(h[2]), int(h[3]); i += 1
        a = np.empty((nunit, nt))
        for u in range(nunit):
            i += 1                                          # coordinates
            for t in range(nt):
                a[u, t] = float(L[i].replace("(", " ").replace(",", " ").split()[0]); i += 1
        bins.append((sgn, a))
    return bins

def mean_err(x):
    n = len(x); return x.mean(), x.std(ddof=1) / math.sqrt(n)

skip, ref, runs = int(sys.argv[1]), sys.argv[2], sys.argv[3:]
E = {d: scal(d, "Ener_scal") for d in [ref] + runs}
T = {d: localtau(d) for d in [ref] + runs}
def ener(d):
    v = E[d][skip:]; return mean_err(v[:, 0] / v[:, 1])   # sign is 1 here (no sign problem expected; checked below)
def lt(d):
    b = T[d][skip:]; x = np.array([a / s for s, a in b]); return x.mean(0), x.std(0, ddof=1) / math.sqrt(len(b))
er, ee = ener(ref); lr, le = lt(ref)
print(f"{'run':10s} {'nbin':>4s} {'energy':>22s} {'dE/err':>7s} {'first diff bin':>14s} {'lt chi2/dof':>11s} {'lt max|z|':>9s} {'min sign':>8s}")
for d in [ref] + runs:
    m, e = ener(d); lm, lee = lt(d)
    z = (lm - lr) / np.sqrt(le**2 + lee**2 + 1e-300)
    k = np.isfinite(z) & ((le + lee) > 0)
    fd = next((i for i in range(min(len(E[d]), len(E[ref]))) if E[d][i, 0] != E[ref][i, 0]), None)
    dz = (m - er) / math.sqrt(e**2 + ee**2) if d != ref else 0.0
    print(f"{os.path.basename(d):10s} {len(E[d]) - skip:4d} {m:12.5f} +- {e:7.5f} {dz:7.2f} {str(fd):>14s} "
          f"{(z[k]**2).mean() if d != ref else 0:11.3f} {np.abs(z[k]).max() if d != ref else 0:9.2f} {E[d][:, 1].min():8.3f}")
