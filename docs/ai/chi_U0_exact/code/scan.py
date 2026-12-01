"""Scan chi_m(q=(pi,pi), omega=0) at U=0 over L and T. Writes data/chi_table.csv (appends; skips rows already there)."""
import os, sys, time
import numpy as np
from chi_u0 import PiFlux, stag_response, chis

DTAU = 0.1
LS = [4, 8, 12, 16, 20, 24, 28, 32, 36, 40, 48, 56, 64, 80, 96, 128, 192, 256, 384, 512]
# Ltrot even (ALF ana 'PH' branch), log-spaced from beta ~ 0.5 (T ~ 2) to beta = 50 (T = 0.02)
LTROTS = sorted({int(2 * round(x / 2)) for x in np.geomspace(5, 500, 40)})
# extension to beta = 120 (started 01.12., stopped by owner; 98 rows L<=64 in the table, ignored by analyze.py)
# LTROTS = sorted(set(LTROTS) | {int(2 * round(x / 2)) for x in np.geomspace(500, 1200, 9)[1:]})

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "chi_table.csv")
os.makedirs(os.path.dirname(out), exist_ok=True)
done = set()
if os.path.exists(out):
    for line in open(out).read().splitlines()[1:]:
        f = line.split(",")
        done.add((int(f[0]), int(f[1])))
else:
    with open(out, "w") as fh:
        fh.write("L,Ltrot,beta,T,chi_a,chi_b,C_tau0,C_beta_half\n")

Ls = [int(a) for a in sys.argv[1:]] or LS
for L in Ls:
    model = PiFlux(L)
    for Lt in LTROTS:
        if (L, Lt) in done:
            continue
        beta = Lt * DTAU
        t0 = time.time()
        C = stag_response(L, beta, DTAU, model=model, symmetric_shortcut=True)
        ca, cb = chis(C, DTAU)
        with open(out, "a") as fh:
            fh.write(f"{L},{Lt},{beta:.10g},{1/beta:.10g},{ca:.15e},{cb:.15e},{C[0]:.15e},{C[Lt//2]:.15e}\n")
        print(f"L={L:4d} beta={beta:6.1f} chi_a={ca:.10f} ({time.time()-t0:.1f}s)", flush=True)
