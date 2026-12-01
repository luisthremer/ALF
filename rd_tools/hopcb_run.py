#!/usr/bin/env python3
"""Run ALF (Mac, GPU=host or CPU) for the pin-hopping check and print chi_m(pi,pi).
usage: hopcb_run.py OUTDIR EXE L beta dtau U dense(0|1) nbin nsweep seedshift [key=val ...]
chi = ana_tau 'PH' convention: trapezoid over tau in [0,beta/2] x 2dtau of the staggered sum of SpinZ_localtau."""
import os, re, sys, shutil, subprocess, importlib.util, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/Users/luis/Documents/_WORK/Projects/QCF/chi_U525_test")
from make_run import params   # same jakob_params substitution as the U=5.25 finite-size test
from analyze_run import read_C, chis
ROOT = os.path.dirname(HERE)

def main():
    out, exe, L, beta, dtau, U, dense, nbin, nsweep, shift = sys.argv[1:11]
    extra = sys.argv[11:]
    L = int(L); beta = float(beta); dtau = float(dtau)
    tmpl = open(os.path.join(ROOT, "Scripts_and_Parameters_files/Start/parameters")).read()
    s = params(tmpl, L, beta, 1, 0)
    def sub(key, val):
        nonlocal s
        s, n = re.subn(r"(?mi)^(\s*%s\s*=\s*)[^!\n]*" % key, lambda m: m.group(1) + val + "  ", s, count=1); assert n == 1, key
    sub("Dtau", "%gd0" % dtau); sub("Beta", "%gd0" % beta)
    sub("ham_U", "%gd0" % float(U)); sub("NBin", nbin); sub("NSweep", nsweep)
    sub("Nwrap", str(min(10, int(round(beta / dtau)) // 2)))
    sub("Ltau", "0")
    for e in extra:
        k, v = e.split("=", 1); sub(k, v)
    if int(dense):
        s = re.sub(r"(?mi)^(\s*ham_h0\s*=.*\n)", lambda m: m.group(1) + "ham_pin_dense = .T.\n", s, count=1)
    shutil.rmtree(out, ignore_errors=True); os.makedirs(out)
    open(os.path.join(out, "parameters"), "w").write(s)
    sd = open(os.path.join(ROOT, "Scripts_and_Parameters_files/Start/seeds")).read().split()
    open(os.path.join(out, "seeds"), "w").write(" ".join(str(int(x) + int(shift)) for x in sd) + "\n")
    env = dict(os.environ, OMP_NUM_THREADS="1")
    r = subprocess.run([os.path.abspath(exe)], cwd=out, env=env, capture_output=True, text=True)
    open(os.path.join(out, "stdout"), "w").write(r.stdout + r.stderr)
    if r.returncode: sys.exit("run failed rc=%d: %s" % (r.returncode, (r.stdout + r.stderr)[-500:]))
    C, dt = read_C(os.path.join(out, "SpinZ_localtau"))
    ca, cb = chis(C, dt)
    np.save(os.path.join(out, "chi_bins.npy"), cb)
    os.remove(os.path.join(out, "SpinZ_localtau"))
    print("%s nbin=%d chi_b=%.8f" % (out, len(cb), cb.mean()))

if __name__ == "__main__":
    main()
