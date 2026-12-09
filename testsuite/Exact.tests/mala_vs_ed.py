#!/usr/bin/env python3
"""KNOWN_ISSUES CI-2 (ticket #102): MALA energies of the Hubbard model against exact diagonalisation, for sequential, global-tau and global MALA.

Reference: ref_mala_trotter.py (next to this file; stdlib only, independent of ALF), exact diagonalisation in Fock space of the Hubbard ring of 4 sites
(t = 1, U = 2, mu = 0, beta = 2) with continuous HS fields at the dtau of the run (0.2, Symm = .F., Checkerboard = .F.).  The Gaussian HS is exact, so
the only approximation of the QMC is the Trotter step, and the reference contains exactly that step: no dtau extrapolation, one run per variant.
The dtau -> 0 ED energy (-2.28979) is 2.2 % away from the dtau = 0.2 value (-2.34077): a run that converged to the wrong one fails.
Limits (Ener_scal, Kin_scal, Pot_scal; first bin dropped; jackknife error sigma):
    |O_QMC - O_ref| <= 4 sigma for each,   and   4 sigma(Ener) <= 0.5 % of |E_ref| (else the run fails as too noisy),
so a bias of 1 % of |E_ref| is at least 0.5 % >= 4 sigma away from the pass band: it fails (z >= 8 against the reference, z >= 4 beyond the band).
Measured on a laptop (Apple M-series, GNU, -O3): sigma(Ener) / |E_ref| = 0.08 % (sequential), 0.08 % (global tau), 0.10 % (global); limit 0.125 %.
Step sizes: Delta_t = 1.0 (sequential, global tau, acceptance 0.8 and 0.6) and 0.6 (global, acceptance 0.65), Max_Force = 5; tuned for the error
per CPU second, the defaults (0.1) mix too slowly for the 1 % resolution at reasonable cost.
Fixed seeds from Start/seeds; fresh ones with $ALF_TEST_SEED (exact_lib.run_alf, the pipeline's statistical rerun).
usage: mala_vs_ed.py <ALF.out> <Start dir> <sequential|global-tau|global> [--control bias]
--control bias: the reference energy is moved by 1 % of |E_ref| (a planted 1 % bias); the test passes only if the energy check then fails (z > 4).
"""
import os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_lib import run_alf, bins, jackknife

# ref_mala_trotter.py, case ring4_U2_beta2_dtau0.2 (12 digits)
REF = {"Ener_scal": -2.34077428258, "Kin_scal": -3.60066330489, "Pot_scal": 1.25988902231}
BASE = dict(Lattice_type='"N_leg_ladder"', L1="4", L2="1", ham_T="1.d0", ham_Tperp="0.d0", ham_U="2.d0", ham_chem="0.d0", Mz=".T.",
            Continuous=".T.", Checkerboard=".F.", Symm=".F.", Beta="2.d0", Dtau="0.2d0", Nwrap="5", Ltau="0")
VARIANTS = {
    "sequential": dict(BASE, Sequential=".T.", Sequential_MALA=".T.", Delta_t_MALA_sequential="1.0", Max_Force_MALA_sequential="5.0",
                       NSweep="100", NBin="321"),
    "global-tau": dict(BASE, Sequential=".T.", Global_tau_MALA_moves=".T.", N_Global_tau_MALA="1", Nt_sequential_start="0",
                       Nt_sequential_end="-1", Delta_t_MALA_global_tau="1.0", Max_Force_MALA_global_tau="5.0", NSweep="100", NBin="321"),
    "global": dict(BASE, Sequential=".F.", Global_MALA_moves=".T.", N_Global_MALA_sweeps="1", Delta_t_MALA_global="0.6",
                   Max_Force_MALA_global="5.0", NSweep="500", NBin="1001"),
}
Z_MAX = 4.0
REL = 0.005                               # 4 sigma(Ener) must stay below this fraction of |E_ref|

def main():
    if len(sys.argv) < 4 or sys.argv[3] not in VARIANTS:
        sys.exit(__doc__)
    exe, start, variant = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
    control = sys.argv[sys.argv.index("--control") + 1] if "--control" in sys.argv else None
    if control not in (None, "bias"):
        sys.exit("unknown control %s" % control)
    ok = True; zE = None
    d = run_alf(exe, start, VARIANTS[variant], "mala_" + variant.replace("-", "_"))
    try:
        for name, r in REF.items():
            if control == "bias":
                if name != "Ener_scal":
                    continue
                r = r + 0.01 * abs(r)
            mean, err = jackknife(bins(d, name))
            z = abs(mean - r) / err if err > 0 else float("inf")
            wide = name == "Ener_scal" and Z_MAX * err > REL * abs(r)
            print("MALA %-10s %-10s QMC %.5f +- %.5f  ref %.5f  z = %.2f  sigma/|ref| = %.3f %%%s" % (
                variant, name, mean, err, r, z, 100 * err / abs(r), "  (too noisy: 4 sigma > %.1f %%)" % (100 * REL) if wide else ""))
            if z > Z_MAX or wide:
                ok = False
            if name == "Ener_scal":
                zE = z
    finally:
        shutil.rmtree(d, ignore_errors=True)
    if control is None:
        print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    hit = zE is not None and zE > Z_MAX
    print("control bias (reference energy moved by 1 %%): z = %.1f (needs > %g): %s" % (zE, Z_MAX, "detected" if hit else "NOT DETECTED"))
    sys.exit(0 if hit else 1)

main()
