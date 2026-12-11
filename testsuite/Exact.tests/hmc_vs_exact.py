#!/usr/bin/env python3
"""HMC on the continuous-field Hubbard model against the exact value at the same finite dtau (KNOWN_ISSUES HE1, issue #106).

Reference: ref_hubbard_fock.py (next to this file; stdlib only, independent of ALF): the Trotter product with the continuous HS field
integrated out exactly in Fock space; its Fock-space code reproduces the exact enumeration of ref_hubbard_enum.py (`--check`).
Model: ring of 4 sites (N_leg_ladder, L1 = 4), Mz = .T., Continuous = .T., U = 4, dtau = 0.1, no checkerboard, no symmetrisation.
HMC parameters of the HE1 check: Leapfrog_steps 5, Delta_t_Langevin_HMC 0.1.
Cases:
  hmc_alone_mu0, hmc_alone_mu03: HMC alone (Sequential = .F., Global_moves = .F.) at beta = 1, where det(1 + B_up) stays positive
    (no sector boundary in the way): HMC itself (forces, leapfrog, acceptance) samples the right weight.
  hmc_global_beta5: HMC with Global_moves (the model's world-line flip) at beta = 5, where det(1 + B_up) < 0 on about 3 % of the
    weight; HMC alone and HMC + Sequential never reach that sector (HE1), the world-line flip does.
Statistics: the bins after the first tenth are rebinned into 20 blocks (the HMC autocorrelation is long; bin-level errors are too small,
which is how HE1's first check overstated its z), jackknife over the blocks; pass band |QMC - ref| < 4 sigma and sigma < 2 % of
max(1, |ref|).  Fixed seeds (Start/seeds); fresh ones with $ALF_TEST_SEED (exact_lib.run_alf, pipeline rerun).
usage: hmc_vs_exact.py <ALF.out> <Start dir> [--control U] [--nsweep N] [--err-frac F] [--zcontrol Z]
--nsweep N: N sweeps per bin in every case instead of 50 (device builds, #196: the A30 needs 0.04 s/sweep, 0.2 s/sweep at beta = 5; the number of
bins, hence the 20 blocks and the jackknife, stay as they are; the error bars widen by sqrt(50/N), the 4 sigma criterion is unchanged).
--err-frac F: error-bar limit as a fraction of max(1, |ref|) instead of 0.02; --zcontrol Z: control threshold instead of 4
(device builds, #196: reduced precision for now, follow-up issue to restore it).
--control U: hmc_alone_mu0 runs with U + 0.6 against the reference of U; passes only if the deviation is detected (> 4 sigma).
"""
import os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_lib import run_alf, bins, jackknife

# references: ref_hubbard_fock.py (11 digits)
REF = {"ring4_U4_beta1":      {"Kin_scal": -2.36474907995, "Pot_scal": 1.70544965181, "Part_scal": 4.0, "Ener_scal": -0.65929942814},
       "ring4_U4_mu03_beta1": {"Kin_scal": -3.6151940858, "Pot_scal": 2.06196005844, "Part_scal": 4.16302514921, "Ener_scal": -1.55323402737},
       "ring4_U4_beta5":      {"Kin_scal": -3.22183067623, "Pot_scal": 1.19679315497, "Part_scal": 4.0, "Ener_scal": -2.02503752126}}
BASE = dict(Lattice_type='"N_leg_ladder"', L1="4", L2="1", ham_Tperp="0.d0", Checkerboard=".F.", Symm=".F.", Mz=".T.", Continuous=".T.",
            ham_T="1.d0", ham_U="4.d0", ham_chem="0.d0", Beta="1.d0", Dtau="0.1d0", Nwrap="5", NSweep="50", NBin="600", Ltau="0",
            Sequential=".F.", Global_moves=".F.", HMC=".T.", Leapfrog_steps="5", Delta_t_Langevin_HMC="0.1d0")
CASES = [("hmc_alone_mu0", dict(BASE), "ring4_U4_beta1"),
         ("hmc_alone_mu03", dict(BASE, ham_chem="0.3d0"), "ring4_U4_mu03_beta1"),
         ("hmc_global_beta5", dict(BASE, Beta="5.d0", Global_moves=".T.", N_Global="1", NBin="300"), "ring4_U4_beta5")]

def blocked(b, nblock=20):
    """Drop the first tenth of the bins (warm-up), average the rest into nblock blocks."""
    b = b[max(1, len(b) // 10):]
    k = len(b) // nblock
    return [(sum(x[0] for x in b[i * k:(i + 1) * k]) / k, sum(x[1] for x in b[i * k:(i + 1) * k]) / k) for i in range(nblock)]

def main():
    exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    control = sys.argv[sys.argv.index("--control") + 1] if "--control" in sys.argv else None
    cases = CASES if control is None else CASES[:1]
    nsweep = sys.argv[sys.argv.index("--nsweep") + 1] if "--nsweep" in sys.argv else None
    errfrac = float(sys.argv[sys.argv.index("--err-frac") + 1]) if "--err-frac" in sys.argv else 0.02
    zcontrol = float(sys.argv[sys.argv.index("--zcontrol") + 1]) if "--zcontrol" in sys.argv else 4.0
    maxz = 0.0; failed = False
    for label, edits, refname in cases:
        e = dict(edits)
        if nsweep:
            e["NSweep"] = nsweep
        if control == "U":
            e["ham_U"] = "%.3fd0" % (float(e["ham_U"].replace("d0", "")) + 0.6)
        d = run_alf(exe, start, e, label)
        try:
            for name, r in REF[refname].items():
                mean, err = jackknife(blocked(bins(d, name)), skip=0)
                z = abs(mean - r) / err if err > 0 else (0.0 if abs(mean - r) < 1e-9 else float("inf"))
                big = err > errfrac * max(1.0, abs(r))
                print("%-16s %-10s QMC %.5f +- %.5f  ref %.5f  z = %.2f%s" % (label, name, mean, err, r, z, "  (error bar too large)" if big else ""))
                maxz = max(maxz, z)
                if control is None and (z > 4.0 or big):
                    failed = True
        finally:
            shutil.rmtree(d, ignore_errors=True)
    if control is None:
        print("PASS (largest z = %.2f)" % maxz if not failed else "FAIL"); sys.exit(1 if failed else 0)
    ok = maxz > zcontrol
    print("control %s: largest z = %.1f (needs > %g): %s" % (control, maxz, zcontrol, "detected" if ok else "NOT DETECTED")); sys.exit(0 if ok else 1)

main()
