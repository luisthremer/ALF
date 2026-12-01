"""Usable (L, beta) region at U=0: beta < beta*(L) = 1/T*(L), from data/Tstar.csv. Writes fig_usable_beta.png."""
import os
import numpy as np
import matplotlib, matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
d = np.genfromtxt(os.path.join(HERE, "data", "Tstar.csv"), delimiter=",", names=True, dtype=None, encoding=None)
L = d["L"].astype(float)
fp = np.genfromtxt(os.path.join(HERE, "data", "Tstar_fits.csv"), delimiter=",", names=True)
FIT = {float(r["eps"]): (float(r["A"]), float(r["p"])) for r in fp}          # T*(L) = A L^p (analyze.py)
bstar = lambda eps, x: x ** -FIT[eps][1] / FIT[eps][0]                       # beta* = 1/T*

LMAX = 192                               # last L with a computed T* point (0.01 %)
Lx = np.geomspace(4, LMAX, 300)
BMIN, BMAX = 0.3, 50.0                   # plot only the computed grid (beta <= 50)
fig, ax = plt.subplots(figsize=(8, 6))
ax.fill_between(Lx, BMIN, bstar(1e-4, Lx), color="tab:green", alpha=0.40, lw=0, label="deviation < 0.01 %")
ax.fill_between(Lx, bstar(1e-4, Lx), bstar(1e-3, Lx), color="tab:green", alpha=0.18, lw=0, label="deviation 0.01 – 0.1 %")
ax.fill_between(Lx, bstar(1e-3, Lx), bstar(1e-2, Lx), color="tab:olive", alpha=0.25, lw=0, label="deviation 0.1 – 1 %")
ax.fill_between(Lx, bstar(1e-2, Lx), BMAX, color="tab:red", alpha=0.15, lw=0, label="finite-size effects > 1 %")
for col, f, fl, eps, name in (("tab:olive", "Tstar_1pc", "flag_1pc", 1e-2, "1\\%"),
                              ("tab:green", "Tstar_0p1pc", "flag_0p1pc", 1e-3, "0.1\\%"),
                              ("darkgreen", "Tstar_0p01pc", "flag_0p01pc", 1e-4, "0.01\\%")):
    ok = d[fl] == "="
    ax.plot(L[ok], 1 / d[f][ok], "o", color=col, ms=5, mec="k", mew=0.5)
    xin = Lx[Lx <= L[ok].max()]
    A, p = FIT[eps]
    ax.plot(xin, bstar(eps, xin), "-", color=col, lw=1.5,
            label=rf"$\beta^*_{{{name}}}={1/A:.3f}\,L^{{{-p:.2f}}}$")
ax.plot(Lx, Lx, "k--", lw=1.2, label=r"production $\beta=L$")
for Ls in (8, 12, 16, 20, 24, 28, 32, 36):
    b = 1 / d["Tstar_1pc"][L == Ls][0]          # data value, not fit
    ax.annotate(f"{b:.1f}", (Ls, b), textcoords="offset points", xytext=(0, -12), ha="center", fontsize=7)
ax.set_yscale("log"); ax.set_xscale("log")
ax.set_xlim(4, LMAX); ax.set_ylim(BMIN, BMAX)
ax.set_xticks([4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192])
ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlabel("$L$")
ax.set_ylabel(r"$\beta = 1/T$")
sec = ax.secondary_yaxis("right", functions=(lambda b: 1 / b, lambda t: 1 / t))
sec.set_ylabel("$T$")
ax.set_title(r"Usable $\beta$ per $L$ at $U=0$ ($\pi$ flux, $h_0=1$, $\Delta\tau=0.1$): use $\beta<\beta^*(L)$"
             "\nnumbers: $\\beta^*_{1\\%}$ at production sizes; computed grid $\\beta\\leq 50$, $L\\leq 384$", fontsize=10)
ax.grid(True, which="both", alpha=0.25)
ax.legend(fontsize=8, loc="upper left", frameon=True)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_usable_beta.png"), dpi=150)

print("L   beta*(1%)  beta*(0.1%)   [data]")
for row in d:
    if True:
        print(f"{row['L']:3d}  {1/row['Tstar_1pc']:7.2f}   {1/row['Tstar_0p1pc']:7.2f}")
