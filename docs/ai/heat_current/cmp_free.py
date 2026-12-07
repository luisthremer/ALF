import sys, os, subprocess, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qmc_io import read_alf_scal
from free_fermion_exact import current_matrix, correlator
d, L1, L2, beta = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
b, s = read_alf_scal(os.path.join(d, "HeatJJ_scal")); c = b.mean(axis=0); nt = len(c) - 1
T, M = current_matrix(L1, L2, "--piflux" in sys.argv, "--diag" in sys.argv)
J, C = correlator(T, M, beta, np.arange(nt + 1) * beta / nt)
print("%-22s exact C(0)=%.12f  ALF C(0)=%.12f  max|ALF-exact| over tau = %.2e  (max |Im ALF| = %.1e)" % (os.path.basename(d), C[0].real, c[0].real, np.abs(c - C).max(), np.abs(c.imag).max()))
