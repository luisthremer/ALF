"""Readers for bin files of ALF (scalar observables, *_scal) and SuperLattice (qmc_bin_averages<bin>_ED_corr0.txt),
and jackknife averages."""
import glob, os, re
import numpy as np

def read_alf_scal(fname, n_skip=0):
    """Returns (bins[nbin, N] complex, sign[nbin]) of an ALF scalar observable file."""
    rows, signs = [], []
    num = re.compile(r"\(\s*([-+0-9.EeDd]+)\s*,\s*([-+0-9.EeDd]+)\s*\)")
    for line in open(fname):
        z = [complex(float(a.replace("D", "E")), float(b.replace("D", "E"))) for a, b in num.findall(line)]
        if not z:
            continue
        rows.append(z)
        signs.append(float(line[line.rfind(")") + 1:].split()[0]))
    return np.array(rows)[n_skip:], np.array(signs)[n_skip:]

def read_sl_corr(run_dir, n_skip=0, name="ED_corr0"):
    """Returns bins[nbin, Ntau] complex of an SL user-defined correlator. Bin 0 (thermalisation) is always skipped."""
    files = glob.glob(os.path.join(run_dir, "qmc_bin_averages*_%s.txt" % name))
    key = lambda f: int(re.search(r"qmc_bin_averages(\d+)_", os.path.basename(f)).group(1))
    files = sorted([f for f in files if key(f) > 0], key=key)[n_skip:]
    bins = []
    for f in files:
        rows = []
        for line in open(f):               # data lines: tau index, 4 dummy indices, Re, err, Im, err
            w = line.split()
            if len(w) == 9 and w[0].isdigit():
                rows.append(complex(float(w[5]), float(w[7])))
        bins.append(rows)
    return np.array(bins)

def jackknife(bins, sign=None, n_rebin=1):
    """Mean and error of <O s>/<s> (or plain mean if sign is None) over bins (axis 0)."""
    bins = np.asarray(bins)
    nb = (bins.shape[0] // n_rebin) * n_rebin
    b = bins[:nb].reshape(nb // n_rebin, n_rebin, *bins.shape[1:]).mean(axis=1)
    s = np.ones(nb // n_rebin) if sign is None else np.asarray(sign)[:nb].reshape(nb // n_rebin, n_rebin).mean(axis=1)
    n = b.shape[0]
    tot, stot = b.sum(axis=0), s.sum()
    jk = np.array([(tot - b[i]) / (stot - s[i]) for i in range(n)])
    mean = jk.mean(axis=0)
    err = np.sqrt((n - 1) * ((jk.real - mean.real) ** 2).mean(axis=0)) \
        + 1j * np.sqrt((n - 1) * ((jk.imag - mean.imag) ** 2).mean(axis=0))
    return mean, err
