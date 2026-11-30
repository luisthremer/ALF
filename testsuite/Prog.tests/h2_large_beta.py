#!/usr/bin/env python3
"""H2: large inverse temperature overflows the scaled matrix of CGR (4x4 Hubbard U = 8, Beta = 30, Nwrap = 5; KNOWN_ISSUES H2).
Default build: the run must stop with the H2 message of CGR_check_overflow (names the scales, suggests LOG), never with the NaN phase message; a compiler that does not
overflow here (nvfortran) runs it correctly (finite energy) and passes too.
LOG build (mode 'log'): the same input runs and gives finite observables.  Control in both modes: Beta = 5 runs with rc 0 (so the stop is the overflow).
usage: h2_large_beta.py <ALF.out> <Start dir> default|log"""
import math, os, re, shutil, subprocess, sys, tempfile

exe, start, mode = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]

def run(edits):
    d = tempfile.mkdtemp(prefix="h2_")
    try:
        for f in ("parameters", "seeds"):
            shutil.copy(os.path.join(start, f), d)
        p = os.path.join(d, "parameters"); t = open(p).read()
        for k, v in edits.items():
            t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(k), r"\g<1>%s" % v, t)
            assert n, k
        open(p, "w").write(t)
        r = subprocess.run([exe], cwd=d, env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        ener = None
        if os.path.exists(os.path.join(d, "Ener_scal")):
            m = re.match(r"\s*\d+\s+\(\s*([-+0-9.EeDd]+)\s*,", open(os.path.join(d, "Ener_scal")).readline())
            ener = float(m.group(1).replace("D", "E")) if m else None
        return r.returncode, r.stdout, ener
    finally:
        shutil.rmtree(d, ignore_errors=True)

BASE = {"L1": "4", "L2": "4", "Mz": ".T.", "ham_U": "8.d0", "Dtau": "0.1d0", "Nwrap": "5", "NSweep": "2", "NBin": "2", "Ltau": "0"}
rc, out, e = run(dict(BASE, Beta="5.d0"))
if rc != 0 or e is None or not math.isfinite(e):
    print(out[-1500:]); sys.exit("control (Beta = 5) failed")
rc, out, e = run(dict(BASE, Beta="30.d0"))
if mode == "default":
    if "Determinant phase is NaN" in out:
        sys.exit("FAIL: the NaN phase message appeared (the H2 check did not run first)")
    if rc == 0:
        # compilers whose |z| and QR do not overflow here (nvfortran on the H100 build: Ener -8.4, Precision Green 7e-12) run the input correctly
        if e is None or not math.isfinite(e):
            sys.exit("FAIL: Beta = 30 ended with rc 0 but without a finite energy")
        print("PASS: Beta = 30 runs with a finite energy (%.4f): this compiler does not overflow; control Beta = 5 runs" % e)
    else:
        if "(H2)" not in out or "LOG" not in out:
            print(out[-1500:]); sys.exit("FAIL: stopped, but without the H2 message")
        print("PASS: Beta = 30 stops with the H2 message; control Beta = 5 runs")
else:
    if rc != 0 or e is None or not math.isfinite(e):
        print(out[-1500:]); sys.exit("FAIL: LOG build did not run Beta = 30")
    print("PASS: LOG build runs Beta = 30 (Ener %.4f); control Beta = 5 runs" % e)
