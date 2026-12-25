#!/usr/bin/env python3
"""Sampling of the test model Bond_Phonon (L = 2) against the exact transfer matrix at the same finite dtau (luisthremer/ALF#463).

Reference: ref_bond_phonon.py (next to this file, independent of ALF); its numbers are stored below, so this test needs no numpy.  The
reference contains the Trotter step and the discrete field of the run exactly: no extrapolation, every deviation is an error of the code.
Model: two sites, one phonon, t = 1, lambda = 0.7, M = K = 1, beta = 2, dtau = 0.1, Symm = .F., U = -2 and U = 0.
Updates: sequential (Amplitude 1) and one global move per sweep (shift of the whole phonon column, Shift_width 3).

Limits, fixed before the first run (2026-12-25) and not to be loosened: for Kin, Pot, Part, Ener, Q, Q2, QB and all QQ[k]
    |QMC - ref| <= 4 sigma      and      sigma <= P |ref|,   P = 1 % (--long), 3 % (default, for CI).
sigma: the first tenth of the bins is dropped, the rest is averaged into 50 blocks, jackknife over the blocks.  Where the value has no
statistical error (Pot = 0 and Part = 2 at U = 0) |QMC - ref| <= 1e-8 is required instead.
Fixed seeds (Start/seeds); fresh ones with $ALF_TEST_SEED (exact_lib.run_alf, the statistical rerun of the pipeline).
usage: bond_phonon_vs_exact.py <ALF.out> <Start dir> [--long] [--control lambda] [--set key=value ...]
  --control lambda: the runs use lambda = 0.8 against the reference of 0.7; passes only if QB is then off by more than 4 sigma.
  --set: further parameters of the run (for example Ltau=1); the limits stay as they are.
"""
import os, re, shutil, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "Exact.tests"))

# ref_bond_phonon.py, 10 digits
REF = {
"U-2": {"Kin": -1.7646452301, "Pot": -1.2710151059, "Part": 2.0000000000, "Q": -1.2352516611, "Q2": 2.3073796699, "QB": -2.3647955880, "QQ": [2.3073796699, 2.2606397837, 2.2199580598, 2.1849373884, 2.1552385575, 2.1305753055, 2.1107106592, 2.0954541499, 2.0846596957, 2.0782240314, 2.0760856236], "Ener": -3.2113160336},
"U0": {"Kin": -1.8568060673, "Pot": 0.0000000000, "Part": 2.0000000000, "Q": -1.2997642471, "Q2": 2.4262235612, "QB": -2.5291063700, "QQ": [2.4262235612, 2.3795028067, 2.3388733357, 2.3039288535, 2.2743199152, 2.2497504314, 2.2299747074, 2.2147949859, 2.2040594696, 2.1976608035, 2.1955350008], "Ener": -2.0861441946},
}
CASES = [("U-2", "-2.d0"), ("U0", "0.d0")]
MODEL = """&VAR_lattice
L1 = 2
/
&VAR_Model_Generic
N_SUN = 2
N_FL = 1
Symm = .F.
Projector = .F.
Dtau = 0.1d0
Beta = 2.d0
/
&VAR_Bond_Phonon
Ham_T = 1.d0
Ham_U = -2.d0
Ham_lambda = 0.7d0
Ham_M = 1.d0
Ham_K = 1.d0
Shift_width = 3.d0
/
"""
BASE = dict(ham_name='"Bond_Phonon"', Nwrap="5", Ltau="0", Sequential=".T.", Global_moves=".T.", N_Global="1", Amplitude="1.d0", NSweep="200")
Z_MAX, BLOCKS, EXACT = 4.0, 50, 1e-8

def start_dir(start):
    """A Start folder for this model: the general blocks of Start/parameters (run, errors, tempering) and the blocks of the model."""
    d = tempfile.mkdtemp(prefix="start_bond_phonon_")
    shutil.copy(os.path.join(start, "seeds"), d)
    text = open(os.path.join(start, "parameters")).read()
    keep = re.findall(r"(?ms)^&(?:VAR_ham_name|VAR_QMC|VAR_errors|VAR_TEMP)\b.*?^/", text)
    open(os.path.join(d, "parameters"), "w").write("\n".join(keep) + "\n" + MODEL)
    return d

def vector_bins(d, name):
    """Per bin of a scalar observable file: (list of the real parts, sign).  Line: number of values + 1, (re,im) ..., sign."""
    out = []
    num = r"[-+0-9.EeDd]+"
    for l in open(os.path.join(d, name)):
        values = re.findall(r"\(\s*(%s)\s*,\s*%s\s*\)" % (num, num), l)
        sign = re.search(r"\)\s+(%s)\s*$" % num, l)
        if not values or not sign:
            sys.exit("cannot read %s: %s" % (name, l.strip()))
        out.append(([float(v.replace("D", "E")) for v in values], float(sign.group(1).replace("D", "E"))))
    return out

def estimate(bins, k):
    from exact_lib import jackknife
    b = [(v[k], s) for v, s in bins[max(1, len(bins) // 10):]]
    m = len(b) // BLOCKS
    if m < 1:
        sys.exit("too few bins")
    blocks = [(sum(x[0] for x in b[i*m:(i+1)*m]) / m, sum(x[1] for x in b[i*m:(i+1)*m]) / m) for i in range(BLOCKS)]
    return jackknife(blocks, skip=0)

def main():
    from exact_lib import run_alf
    exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    long_run = "--long" in sys.argv
    control = sys.argv[sys.argv.index("--control") + 1] if "--control" in sys.argv else None
    if control not in (None, "lambda"):
        sys.exit("unknown control %s" % control)
    extra = dict(a.split("=", 1) for a in sys.argv[sys.argv.index("--set") + 1:]) if "--set" in sys.argv else {}
    precision = 0.01 if long_run else 0.03
    base = dict(BASE, NBin="5556" if long_run else "223", **{k: v for k, v in extra.items() if k not in BASE})
    base.update(extra)
    if control:
        base["Ham_lambda"] = "0.8d0"
    ok, detected = True, True
    own_start = start_dir(start)
    try:
        for name, U in CASES:
            d = run_alf(exe, own_start, dict(base, Ham_U=U), "bond_phonon_" + name)
            try:
                for obs, ref in REF[name].items():
                    b = vector_bins(d, obs + "_scal")
                    refs = ref if obs == "QQ" else [ref]
                    if len(b[0][0]) != len(refs):
                        sys.exit("%s has %d values, expected %d" % (obs, len(b[0][0]), len(refs)))
                    for k, r in enumerate(refs):
                        mean, err = estimate(b, k)
                        dev = abs(mean - r)
                        label = "%-4s %-7s" % (name, obs + ("[%d]" % k if obs == "QQ" else ""))
                        if err <= EXACT:
                            good = dev <= EXACT
                            print("%s QMC %.10f  ref %.10f  no statistical error  %s" % (label, mean, r, "ok" if good else "FAIL"))
                        else:
                            noisy = err > precision * abs(r)
                            good = dev <= Z_MAX * err and not noisy
                            print("%s QMC %9.5f +- %.5f  ref %9.5f  z = %5.2f  sigma/|ref| = %.2f %%  %s" % (label, mean, err, r, dev / err,
                                  100 * err / abs(r) if r else float("inf"), "ok" if good else "FAIL (too noisy)" if noisy else "FAIL"))
                        if obs == "QB":
                            detected = detected and dev > Z_MAX * err
                        ok = ok and good
            finally:
                shutil.rmtree(d, ignore_errors=True)
    finally:
        shutil.rmtree(own_start, ignore_errors=True)
    if control:
        print("control lambda: %s" % ("detected" if detected else "NOT DETECTED"))
        sys.exit(0 if detected else 1)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
