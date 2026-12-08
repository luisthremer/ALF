#!/usr/bin/env python3
"""Cases 4 and 5 of T15: QMC of the Hubbard model against exact enumeration at the same finite dtau.

The reference numbers below come from ref_hubbard_enum.py (next to this file; stdlib only, independent of ALF).  It sums over all 4^(N L)
HS configurations of a ring of 4 sites (N = 4, L = 2, dtau = 0.5) or of one site (N = 1, L = 8):
    w(f) = prod_{i,t} gamma(f_it) det(1 + B_up) det(1 + B_dn),   B_s = B_s(L) ... B_s(1),   B_s(t) = exp(V_s(t)) exp(-dtau T),
    V_s(t) = diag(phi(f_it) g_s),  g_up = -g_dn = sqrt(dtau U / 2),  phi(+-1) = +-sqrt(2(3-sqrt 6)),  phi(+-2) = +-sqrt(2(3+sqrt 6)),
    gamma(+-1) = 1 + sqrt6/3, gamma(+-2) = 1 - sqrt6/3  (HS type 2 of Fields_mod),  T_ii = -mu,  T_ij = -t = -1 on the four bonds of the ring (a ring of 4, not of 2: ALF's periodic chain with L1 = 2 counts the bond twice in Kin, KNOWN_ISSUES T15-1; odd rings are not available),
    <O> = sum_f w O / sum_f w,  G = (1 + B)^-1,  Kin = sum_ij T_ij <c^+_i c_j>,  Pot = U sum_i <n_up,i><n_dn,i> (per configuration),  Part = <N>,  Ener = Kin + Pot.
Statistics: 400 bins of 100 sweeps, first bin dropped, jackknife error; pass band |QMC - ref| < 4 sigma and sigma < 2 % of max(1,|ref|) (so a huge
error bar cannot pass).  The seeds are fixed (Start/seeds), fresh ones with $ALF_TEST_SEED (exact_lib.run_alf, pipeline rerun); a rounding-different build may follow another random stream, the band covers that.
Cases: ring of 4 sites with hopping (U = 4, mu = 0.3 and U = 2, mu = 0), in the standard, delayed and submatrix update scheme; the atomic limit t = 0 of two
independent sites (reference = 2 x the one-site enumeration; the atomic formula Z = 1 + 2 exp(beta(U/2+mu)) + exp(2 beta mu) is the dtau -> 0 value of it:
Part = 1.06120 per site against the finite-dtau 1.06120).
usage: hubbard_enum_vs_qmc.py <ALF.out> <Start dir> [--control U] [--nbin N]
--nbin N: N bins instead of 400 (device builds: 100, KNOWN_ISSUES RG2: a sweep of these 4-site runs costs 4 ms on the RTX 4060 and
about 20 ms on the Arc B580 against 0.1 ms on a CPU core; with 100 bins the error bars double, still far below the 2 % limit).
--control U: the QMC is run with U + 0.2 against the reference of U; the test passes only if the deviation is detected (> 4 sigma in some observable); only two cases with 150 bins are run (CI time).
"""
import math, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_lib import run_alf, bins, jackknife

# label: (model edits, scheme edits, reference {Kin_scal, Pot_scal, Part_scal, Ener_scal})  [ref_hubbard_enum.py, 12 digits]
BASE = dict(Lattice_type='"N_leg_ladder"', L1="4", L2="1", ham_Tperp="0.d0", Checkerboard=".F.", Symm=".F.", Mz=".T.", Dtau="0.5d0", Nwrap="2",
            NSweep="100", NBin="400", Ltau="0")
RING_U4 = {"Kin_scal": -3.96086766489, "Pot_scal": 1.70382855613, "Part_scal": 4.15054502602, "Ener_scal": -2.25703910876}
RING_U2 = {"Kin_scal": -2.94179024544, "Pot_scal": 1.27217728103, "Part_scal": 4.0, "Ener_scal": -1.66961296441}
ATOM = {"Kin_scal": 2 * -0.53059953966, "Pot_scal": 2 * 0.38726207186, "Part_scal": 2 * 1.06119907932, "Ener_scal": 2 * -0.1433374678}
STD, DLY, SUB = {}, {"Sequential_scheme": '"delayed"', "N_delay": "2"}, {"Sequential_scheme": '"submatrix"', "N_delay": "2"}
R4 = dict(BASE, ham_T="1.d0", ham_U="4.d0", ham_chem="0.3d0", Beta="1.d0")
CASES = [("ring4_U4_mu03_std", R4, STD, RING_U4),
         ("ring4_U4_mu03_delayed", R4, DLY, RING_U4),
         ("ring4_U4_mu03_submatrix", R4, SUB, RING_U4),
         ("ring4_U2_mu0", dict(BASE, ham_T="1.d0", ham_U="2.d0", ham_chem="0.d0", Beta="1.d0"), STD, RING_U2),
         ("atom_U4_mu05", dict(BASE, L1="2", ham_T="0.d0", ham_U="4.d0", ham_chem="0.5d0", Beta="1.d0", Dtau="0.125d0", Nwrap="2"), STD, ATOM)]

def main():
    exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    control = sys.argv[sys.argv.index("--control") + 1] if "--control" in sys.argv else None
    nbin = sys.argv[sys.argv.index("--nbin") + 1] if "--nbin" in sys.argv else None
    maxz = 0.0; failed = False
    cases = CASES if control is None else [CASES[0], CASES[3]]       # the control needs only two cases and fewer bins
    for label, edits, scheme, ref in cases:
        e = dict(edits, **scheme)
        if control is not None:
            e["NBin"] = "150"
        elif nbin is not None:
            e["NBin"] = str(int(nbin))
        if control == "U":
            e["ham_U"] = "%.3fd0" % (float(e["ham_U"].replace("d0", "")) + 0.2)
        d = run_alf(exe, start, e, label)
        try:
            for name, r in ref.items():
                mean, err = jackknife(bins(d, name))
                z = abs(mean - r) / err if err > 0 else (0.0 if abs(mean - r) < 1e-9 else float("inf"))
                big = err > 0.02 * max(1.0, abs(r))
                print("%-22s %-10s QMC %.5f +- %.5f  ref %.5f  z = %.2f%s" % (label, name, mean, err, r, z, "  (error bar too large)" if big else ""))
                maxz = max(maxz, z)
                if control is None and (z > 4.0 or big):
                    failed = True
        finally:
            shutil.rmtree(d, ignore_errors=True)
    if control is None:
        print("PASS (largest z = %.2f)" % maxz if not failed else "FAIL"); sys.exit(1 if failed else 0)
    ok = maxz > 4.0
    print("control %s: largest z = %.1f (needs > 4): %s" % (control, maxz, "detected" if ok else "NOT DETECTED")); sys.exit(0 if ok else 1)

main()
