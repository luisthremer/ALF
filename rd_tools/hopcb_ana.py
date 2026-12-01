#!/usr/bin/env python3
"""usage: hopcb_ana.py DIR TAG [nskip]  -> chi_m(pi,pi) mean+-err per arm (error from seed-to-seed scatter) and difference d0-d1."""
import sys, glob, numpy as np
d, tag = sys.argv[1:3]; ns = int(sys.argv[3]) if len(sys.argv) > 3 else 300
res = {}
for a in ("0", "1"):
    fs = sorted(glob.glob("%s/%s_d%s_s*/chi_bins.npy" % (d, tag, a)))
    m = np.array([np.load(f)[ns:].mean() for f in fs]); n = sum(len(np.load(f)) - ns for f in fs)
    res[a] = m
    print("arm d%s (%s): %d seeds, %d bins  chi = %.6f +- %.6f  (rel %.2e)" % (a, "dense" if a == "1" else "checkerboard", len(m), n, m.mean(), m.std(ddof=1) / np.sqrt(len(m)), m.std(ddof=1) / np.sqrt(len(m)) / m.mean()))
a, b = res["0"], res["1"]; df = a.mean() - b.mean(); er = np.hypot(a.std(ddof=1), b.std(ddof=1)) / np.sqrt(len(a))
print("checkerboard - dense = %.6f +- %.6f  (rel %.2e +- %.2e)" % (df, er, df / b.mean(), er / b.mean()))
