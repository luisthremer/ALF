#!/usr/bin/env python3
"""T44-3 (KNOWN_ISSUES.md, ticket luisthremer/ALF#84): the Spin_Peierls parameter check at start-up.
With SU(2) symmetry (Ham_h = 0) the model runs only with N_FL = 1 and N_SUN = 2 (Documentation/Spin_Peierls.tex: "It requires
N_FL=1 and N_SUN = 2"). Every other N_FL / N_SUN combination must stop at start-up (return code /= 0, the message naming
N_FL and N_SUN); the valid combination must run (return code 0). A 4x4 run of one sweep, so the test is short.
usage: spin_peierls_param_check.py <ALF.out> <Start dir>"""
import os, re, shutil, subprocess, sys, tempfile

exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
BASE = {"ham_name": '"Spin_Peierls"', "Model": '"Spin_Peierls"', "L1": "4", "L2": "4", "Beta": "1.d0",
        "NSweep": "1", "NBin": "1", "Ltau": "0", "Ham_h": "0.d0"}


def run(n_fl, n_sun):
    d = tempfile.mkdtemp(prefix="t44_3_")
    try:
        for f in ("parameters", "seeds"):
            shutil.copy(os.path.join(start, f), d)
        p = os.path.join(d, "parameters")
        t = open(p).read()
        for k, v in dict(BASE, N_FL=str(n_fl), N_SUN=str(n_sun)).items():
            t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(k), r"\g<1>%s" % v, t)
            assert n, k
        open(p, "w").write(t)
        r = subprocess.run([exe], cwd=d, env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True)
        return r.returncode, r.stdout
    finally:
        shutil.rmtree(d, ignore_errors=True)


bad = 0
# (N_FL, N_SUN): only (1, 2) is valid with SU(2) symmetry
for n_fl, n_sun in ((1, 2), (2, 2), (1, 4), (1, 1), (2, 1)):
    rc, out = run(n_fl, n_sun)
    valid = (n_fl, n_sun) == (1, 2)
    refused = rc != 0 and re.search(r"N_FL\s+has\s+to\s+be", out) is not None
    ok = (rc == 0) if valid else refused
    print("%-4s N_FL = %d, N_SUN = %d: %s, rc = %d" % ("OK" if ok else "FAIL", n_fl, n_sun,
                                                      "must run" if valid else "must be refused", rc))
    if not ok:
        print(out[-1500:])
        bad += 1
print("PASS: Spin_Peierls parameter check" if not bad else "FAILED: %d" % bad)
sys.exit(1 if bad else 0)
