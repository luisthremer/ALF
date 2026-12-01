"""Validation: ALF U=0 run (L=4, beta=4) vs dense brute force (ALF gauge) vs fast momentum-space code."""
import sys, numpy as np
from chi_u0 import dense_localtau, stag_response, chis
from read_alf import read_localtau

alf_file, L, beta, dtau = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), 0.1
bins = read_localtau(alf_file)
m_dense, lst = dense_localtau(L, beta, dtau)
s = (-1.0) ** (lst[:, 0] + lst[:, 1])
for b, (xy, m) in enumerate(bins):
    assert np.allclose(xy, lst)
    d = np.max(np.abs(m.real.T - m_dense)); im = np.max(np.abs(m.imag))
    print(f"bin {b}: max|ALF - dense| per (r,tau) = {d:.2e}   max|Im ALF| = {im:.1e}")
C_dense = m_dense @ s
C_fast = stag_response(L, beta, dtau)
print(f"max|C_dense - C_fast| = {np.max(np.abs(C_dense - C_fast)):.2e}")
C_alf = bins[-1][1].real.T @ s
print(f"max|C_ALF - C_fast|   = {np.max(np.abs(C_alf - C_fast)):.2e}")
print("chi_a, chi_b (fast):", chis(C_fast, dtau), " ALF:", chis(C_alf, dtau))
print("C(tau) symmetric? max|C(n)-C(L-n)| =", np.max(np.abs(C_fast - C_fast[::-1])))
print("pin-site m(tau=0..3):", m_dense[:4, 10 - 0].round(6) if False else "")
