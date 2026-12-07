"""Compares <J_x(tau) J_x(0)> of ALF (HeatJJ_scal) and SuperLattice (qmc_bin_averages*_ED_corr0.txt).
usage: compare_alf_sl.py --alf DIR [DIR ...] --sl DIR [DIR ...] [--skip N] [--rebin N] [--out FILE]
Each DIR is one independent run; the bins of all runs of one code are pooled.
Prints for every tau the two averages with jackknife errors, the difference in units of the combined error,
chi^2 per degree of freedom with independent errors and with the full covariance matrix of the bins."""
import sys, os, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmc_io import read_alf_scal, read_sl_corr

def pool_alf(dirs, skip, rebin):
    bins = []
    for d in dirs:
        b, s = read_alf_scal(os.path.join(d, "HeatJJ_scal"), skip)
        assert np.allclose(s, 1.0), "sign problem: not handled here"
        nb = (len(b) // rebin) * rebin
        bins.append(b[:nb].reshape(nb // rebin, rebin, -1).mean(axis=1))
    return np.concatenate(bins)

def pool_sl(dirs, skip, rebin):
    bins = []
    for d in dirs:
        b = read_sl_corr(os.path.join(d, "RUN") if os.path.isdir(os.path.join(d, "RUN")) else d, skip)
        nb = (len(b) // rebin) * rebin
        bins.append(b[:nb].reshape(nb // rebin, rebin, -1).mean(axis=1))
    return np.concatenate(bins)

def stats(b):
    n = len(b); m = b.real.mean(axis=0)
    cov = np.cov(b.real, rowvar=False) / n
    return m, np.sqrt(np.diag(cov)), cov, np.abs(b.imag.mean(axis=0)).max()

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--alf", nargs="+", required=True); ap.add_argument("--sl", nargs="+", required=True)
    ap.add_argument("--skip", type=int, default=1); ap.add_argument("--rebin", type=int, default=1)
    ap.add_argument("--slskip", type=int, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    ba = pool_alf(a.alf, a.skip, a.rebin); bs = pool_sl(a.sl, a.skip if a.slskip is None else a.slskip, a.rebin)
    nt = bs.shape[1]                      # SL: tau = 0 .. Nt-1; ALF: tau = 0 .. Nt
    assert ba.shape[1] == nt + 1, (ba.shape, bs.shape)
    ba = ba[:, :nt]
    ma, ea, ca, ima = stats(ba); ms, es, cs, ims = stats(bs)
    d = ma - ms; e = np.sqrt(ea ** 2 + es ** 2)
    lines = ["# ALF: %d bins from %d runs, SL: %d bins from %d runs; max |Im|: ALF %.1e, SL %.1e" % (len(ba), len(a.alf), len(bs), len(a.sl), ima, ims),
             "# tau_index   ALF  err   SL  err   (ALF-SL)/combined_err"]
    for k in range(nt):
        lines.append("%3d  %11.5f %8.5f  %11.5f %8.5f  %6.2f" % (k, ma[k], ea[k], ms[k], es[k], d[k] / e[k]))
    chi2d = np.sum((d / e) ** 2)
    chi2c = d @ np.linalg.solve(ca + cs, d)
    lines.append("# max |ALF-SL|/combined error = %.2f at tau index %d" % (np.abs(d / e).max(), np.abs(d / e).argmax()))
    lines.append("# chi^2/dof (independent errors) = %.2f / %d = %.2f" % (chi2d, nt, chi2d / nt))
    lines.append("# chi^2/dof (full covariance)    = %.2f / %d = %.2f" % (chi2c, nt, chi2c / nt))
    lines.append("# mean relative error: ALF %.4f, SL %.4f" % (np.mean(ea / np.abs(ma)), np.mean(es / np.abs(ms))))
    print("\n".join(lines))
    if a.out:
        open(a.out, "w").write("\n".join(lines) + "\n")
