"""Plots and T*(L) from data/chi_table.csv. Writes fig_chi_vs_T.png, fig_dlogchi_dlogT.png, fig_Tstar.png,
data/Tstar.csv and data/dlogchi.csv."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
raw = np.genfromtxt(os.path.join(HERE, "data", "chi_table.csv"), delimiter=",", names=True)
raw = raw[raw["Ltrot"] <= 500]          # main grid beta <= 50 (rows beyond are a stopped extension)
Ls = np.unique(raw["L"]).astype(int)
nT = max((raw["L"] == L).sum() for L in Ls)
Ls = np.array([L for L in Ls if (raw["L"] == L).sum() == nT])   # only L with the full T grid

Lref = Ls.max()                      # chi_infinity = largest L
EPS = (1e-2, 1e-3, 1e-4)


def series(L):
    s = raw[raw["L"] == L]
    o = np.argsort(s["T"])
    return s["T"][o], s["chi_a"][o], s["chi_b"][o]


Tg, chi_inf, _ = series(Lref)
Tprev, chi_prev, _ = series(Ls[-2])
conv = np.abs(chi_prev - chi_inf) / chi_inf
print(f"chi_inf = L={Lref}; max |chi_{Ls[-2]} - chi_{Lref}|/chi_{Lref} over T = {conv.max():.2e} at T = {Tg[conv.argmax()]:.4f}")

# ratio chi_b / (dtau chi_a)
rb = raw["chi_b"] / (0.1 * raw["chi_a"])
print(f"chi_b / (dtau*chi_a): min {rb.min():.15f} max {rb.max():.15f}")

cmap = plt.cm.viridis
col = {L: cmap(i / (len(Ls) - 1)) for i, L in enumerate(Ls)}

# --- chi vs T ---
fig, ax = plt.subplots(figsize=(7, 5))
for L in Ls:
    T, ca, cb = series(L)
    ax.loglog(T, ca, "-", lw=1.5, color=col[L], label=f"L={L}")
ax.set_xlabel("$T$ (units of $t$)")
ax.set_ylabel(r"$\chi_a=\sum_{r,\tau_n}(-1)^{x+y}\langle m_r(\tau_n)\rangle_h$   ($\chi_b=\Delta\tau\,\chi_a$)")
ax.set_title(r"$U=0$, $\pi$ flux, $h_0=1$, $\Delta\tau=0.1$: $\chi_m(\pi,\pi)$")
ax.grid(True, which="both", alpha=0.25)
ax.legend(fontsize=7, ncol=2, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_chi_vs_T.png"), dpi=150)

# --- d log chi / d log T ---
fig, ax = plt.subplots(figsize=(7, 5))
rows = []
for L in Ls:
    T, ca, _ = series(L)
    d = np.gradient(np.log(ca), np.log(T))
    rows += [(L, t, v) for t, v in zip(T, d)]
    ax.semilogx(T, d, "-", lw=1.5, color=col[L], label=f"L={L}")
ax.axhline(-1, color="gray", lw=1, ls="--")
ax.set_xlabel("$T$")
ax.set_ylabel(r"$d\log\chi_m/d\log T$")
ax.set_title(r"$U=0$: logarithmic derivative (dashed: $-1$)")
ax.grid(True, which="both", alpha=0.25)
ax.legend(fontsize=7, ncol=2, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_dlogchi_dlogT.png"), dpi=150)
np.savetxt(os.path.join(HERE, "data", "dlogchi.csv"), np.array(rows), delimiter=",",
           header="L,T,dlogchi_dlogT", comments="", fmt=["%d", "%.10g", "%.10e"])


# --- T*(L) ---
def tstar(L, eps):
    """Highest T (scanning down from T_max) where |chi_L - chi_inf|/chi_inf first exceeds eps; log-log interpolation.
    Returns (T*, flag): flag '>' if already above eps at T_max, '<' if never (down to T_min)."""
    T, ca, _ = series(L)
    dev = np.abs(ca - chi_inf) / chi_inf
    T, dev = T[::-1], dev[::-1]                  # descending T
    if dev[0] > eps:
        return T[0], ">"
    for i in range(1, len(T)):
        if dev[i] > eps:
            x0, x1 = np.log(T[i - 1]), np.log(T[i])
            y0, y1 = np.log(max(dev[i - 1], 1e-300)), np.log(dev[i])
            return float(np.exp(x0 + (np.log(eps) - y0) * (x1 - x0) / (y1 - y0))), "="
    return T[-1], "<"


res = {eps: [tstar(L, eps) for L in Ls] for eps in EPS}
fits = {}
for eps in EPS:
    Lf = np.array([L for L, (t, f) in zip(Ls, res[eps]) if f == "=" and L >= 8 and L < Lref])
    Tf = np.array([t for L, (t, f) in zip(Ls, res[eps]) if f == "=" and L >= 8 and L < Lref])
    p, lnA = np.polyfit(np.log(Lf), np.log(Tf), 1)
    c1 = np.exp(np.mean(np.log(Tf * Lf)))                       # fixed exponent -1: T* = c/L
    cmax = np.max(Tf * Lf)
    fits[eps] = (np.exp(lnA), p, c1, cmax, Lf.min(), Lf.max())
    print(f"eps={eps:g}: free fit T* = {np.exp(lnA):.4f} L^{p:.4f} (L={Lf.min()}..{Lf.max()});"
          f" fixed -1: T* = {c1:.4f}/L, max(T* L) = {cmax:.4f}")

with open(os.path.join(HERE, "data", "Tstar.csv"), "w") as fh:
    fh.write("L,Tstar_1pc,flag_1pc,Tstar_0p1pc,flag_0p1pc,Tstar_1pc_times_L,Tstar_0p1pc_times_L,Tstar_0p01pc,flag_0p01pc\n")
    for L, a, b, c in zip(Ls, res[EPS[0]], res[EPS[1]], res[EPS[2]]):
        fh.write(f"{L},{a[0]:.5g},{a[1]},{b[0]:.5g},{b[1]},{a[0]*L:.4g},{b[0]*L:.4g},{c[0]:.5g},{c[1]}\n")
with open(os.path.join(HERE, "data", "Tstar_fits.csv"), "w") as fh:
    fh.write("eps,A,p,Lmin,Lmax\n")
    for eps in EPS:
        A, p, c1, cmax, lo, hi = fits[eps]
        fh.write(f"{eps},{A:.6g},{p:.6g},{lo},{hi}\n")

fig, ax = plt.subplots(figsize=(6, 4.5))
for eps, mk in zip(EPS, ("o", "s", "^")):
    A, p, c1, cmax, lo, hi = fits[eps]
    LL = np.array([L for L, (t, f) in zip(Ls, res[eps]) if f == "=" and L < Lref])
    TT = np.array([t for L, (t, f) in zip(Ls, res[eps]) if f == "=" and L < Lref])
    ax.loglog(LL, TT, mk, ms=6, label=fr"$\epsilon={eps*100:g}\%$")
    xx = np.geomspace(4, Lref, 50)
    ax.loglog(xx, A * xx ** p, "-", lw=1, color=ax.lines[-1].get_color(),
              label=fr"fit ${A:.2f}\,L^{{{p:.2f}}}$")
ax.set_xlabel("$L$"); ax.set_ylabel(r"$T^*(L)$")
ax.set_title(r"$|\chi_L-\chi_\infty|/\chi_\infty>\epsilon$ below $T^*$" + f"  ($\\chi_\\infty$: L={Lref})")
ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig_Tstar.png"), dpi=150)

print("\nL, T*(1%), T*(0.1%), T*(0.01%)")
for L, a, b, c in zip(Ls, res[EPS[0]], res[EPS[1]], res[EPS[2]]):
    print(f"{L:4d}  {a[1]}{a[0]:.4f}   {b[1]}{b[0]:.4f}   {c[1]}{c[0]:.4f}")
