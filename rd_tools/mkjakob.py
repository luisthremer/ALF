#!/usr/bin/env python3
"""Start dir with the jakob_params set (h0=1, N_FL=2, Beta=L, N_Phi=L^2/2, Mz=F, Ltau=0, submatrix N_delay 64, NSweep 10).
usage: mkjakob.py OUTDIR L U [key=value ...]   (extra keys as in run1.py; keys missing in the file go into &VAR_QMC)"""
import os, re, sys, shutil
out, L, U = sys.argv[1], int(sys.argv[2]), sys.argv[3]
here = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(here, "..", "Scripts_and_Parameters_files", "Start")
t = open(os.path.join(src, "parameters")).read()
kv = dict(L1=L, L2=L, N_FL=2, N_Phi=L*L//2, Beta="%d.d0" % L, Dtau="0.1d0", Mz=".F.", ham_U=U, ham_h0="1.d0",
          ham_T2="1.d0", ham_U2="4.d0", ham_Tperp="1.d0", Checkerboard=".T.", Symm=".T.", Projector=".F.",
          Nwrap=10, NSweep=10, NBin=5, Ltau=0, Sequential_scheme='"submatrix"', N_delay=64, n_skip=0)
for a in sys.argv[4:]:
    k, v = a.split("=", 1); kv[k] = v
for k, v in kv.items():
    t, n = re.subn(r"(?m)^(\s*%s\s*=\s*)[^!\n]*" % re.escape(k), lambda m: m.group(1) + str(v) + " ", t, count=1)
    if n != 1:
        t, n = re.subn(r"(?mi)^(\s*&VAR_QMC\b.*\n)", lambda m: m.group(1) + "%s = %s\n" % (k, v), t, count=1)
        assert n == 1, k
os.makedirs(out, exist_ok=True)
open(os.path.join(out, "parameters"), "w").write(t)
shutil.copy(os.path.join(src, "seeds"), out)
