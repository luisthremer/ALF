import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmc_io import *
d = sys.argv[1]; nskip = int(sys.argv[2]) if len(sys.argv) > 2 else 1
if os.path.exists(os.path.join(d, "HeatJJ_scal")):
    b, s = read_alf_scal(os.path.join(d, "HeatJJ_scal"), nskip); m, e = jackknife(b, s)
    bj, sj = read_alf_scal(os.path.join(d, "HeatJ_scal"), nskip); mj, ej = jackknife(bj, sj)
    print("ALF", d, "bins", len(b), "<sign>", s.mean(), "<J> = %.4f(%.4f) %+.4f(%.4f)i" % (mj[0].real, ej[0].real, mj[0].imag, ej[0].imag))
else:
    b = read_sl_corr(os.path.join(d, "RUN"), nskip); m, e = jackknife(b)
    print("SL", d, "bins", len(b))
for k in range(len(m)):
    print("%3d  %12.6f %10.6f   Im %10.2e %9.2e" % (k, m[k].real, e[k].real, m[k].imag, e[k].imag))
