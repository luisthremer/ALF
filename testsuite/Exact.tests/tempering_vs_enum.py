#!/usr/bin/env python3
"""Exchange of two parameter sets whose weights are complex, against exact enumeration at the same finite dtau (luisthremer/ALF#472).

A run samples |Re W|, so the exchange must be accepted with prod_sets |Re W(new) / Re W(old)|; with |W(new) / W(old)| both sets drift
to the distribution of |W|.  Ring of 4 sites, density decoupling (N_FL = 1, N_SUN = 2, U = 4: complex weights), dtau = 0.5, two slices,
mu = 0.3 (set 0) and mu = 1.0 (set 1); one sweep, then 20 exchange steps.  With the wrong ratio set 1 was off by 5 to 8 sigma (Pot 2.51 instead of 2.70).
Pass band: |QMC - ref| < 4 sigma, sigma < 2 % of max(1, |ref|).  Needs a TEMPERING build and $ALF_TEST_MPIEXEC (exact_lib.launch).
usage: tempering_vs_enum.py <ALF.out> <Start dir> [--control mu]   control: set 1 runs at mu = 1.05; must be detected.
"""
import os, re, shutil, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_lib import bins, jackknife, launch, set_parameters

# {mu: reference}  [ref_hubbard_enum.py, 12 digits]
REF = {0.3: {"Kin": -3.94947768628, "Pot": 1.65131795181, "Part": 4.14593404105, "Ener": -2.29815973446},
       1.0: {"Kin": -7.20592323115, "Pot": 2.70201240225, "Part": 4.51523969763, "Ener": -4.5039108289}}
EDITS = dict(Lattice_type='"N_leg_ladder"', L1="4", L2="1", ham_Tperp="0.d0", ham_T="1.d0", ham_U="4.d0", Checkerboard=".F.", Symm=".F.", Mz=".F.",
             N_FL="1", N_SUN="2", Dtau="0.5d0", Beta="1.d0", Nwrap="2", NSweep="500", NBin="400", Ltau="0", N_exchange_steps="20",
             N_Tempering_frequency="1", Tempering_calc_det=".T.")

def main():
    exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    control = "--control" in sys.argv
    d = tempfile.mkdtemp(prefix="exact_tempering_")
    try:
        for f in ("parameters", "seeds"):
            shutil.copy(os.path.join(start, f), d)
        set_parameters(os.path.join(d, "parameters"), EDITS)
        launch(exe, d, sets=[dict(ham_chem="%.3fd0" % (mu + (0.05 if control and mu == 1.0 else 0.0))) for mu in REF])
        maxz, failed = 0.0, False
        for g, (mu, ref) in enumerate(REF.items()):
            for name in ("Kin", "Pot", "Part", "Ener"):
                mean, err = jackknife(bins(os.path.join(d, "Temp_%d" % g), name + "_scal"))
                z = abs(mean - ref[name]) / err
                big = err > 0.02 * max(1.0, abs(ref[name]))
                print("mu = %.2f  %-5s QMC %.5f +- %.5f  ref %.5f  z = %.2f%s" % (mu, name, mean, err, ref[name], z, "  (error bar too large)" if big else ""))
                maxz = max(maxz, z)
                failed = failed or z > 4.0 or big
    finally:
        shutil.rmtree(d, ignore_errors=True)
    if control:
        print("control: largest z = %.1f (needs > 4)" % maxz); sys.exit(0 if maxz > 4.0 else 1)
    print("FAIL" if failed else "PASS (largest z = %.2f)" % maxz); sys.exit(1 if failed else 0)

main()
