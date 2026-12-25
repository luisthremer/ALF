#!/usr/bin/env python3
"""Case 1 of T15: Hubbard at U = 0 against the free-fermion sums.

With ham_U = 0 the HS coupling g = sqrt(dtau U / 2) of every vertex is zero, and with Checkerboard = .F., Symm = .F. the hopping is the
exact matrix exponential, so the QMC result is deterministic and has no Trotter error: B(beta,0) = exp(-beta T) to round-off.
Reference (per run, N_SUN * N_FL = 2 species):  eps_k = -2 t sum_d cos(k_d) - mu,  f = 1 / (exp(beta eps) + 1),
    Kin_scal  = Ener_scal = 2 sum_k eps_k f(eps_k),   Part_scal = 2 sum_k f(eps_k),   Pot_scal = 0.
The kinetic energy contains the chemical potential (T_Loc = -mu), the energy is Kin + Pot.  Tolerance: relative 1e-10 (round-off of the
stabilised chain at beta <= 4 is ~1e-13).
Also a pinned site without hopping and chemical potential (ham_h0 = 1, beta = 2, #475): SpinZ_local = -tanh(beta h0 / 2) there, 0 elsewhere.
Also Hubbard_Plain_Vanilla where its particle-hole reconstruction of one flavour does not hold (#476): a ring of 3 sites (energies and
density), and the projector on 6 sites with mu = 0.3 and half filling, Green_tau(k, tau) = 2 exp(-(eps_k - mu) tau) for empty k.
usage: u0_free_fermions.py <ALF.out> <Start dir> [--control mu|beta]
--control: the reference is computed with a perturbed mu / beta; the test passes only if the comparison then FAILS by > 1e3 x tolerance.
"""
import math, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_lib import run_alf, bins, info_value

TOL = 1e-10
# (label, lattice edits, k-grid, mu, beta, Mz)
CASES = [("sq4x4_mz_mu0", dict(Lattice_type='"Square"', L1="4", L2="4"), "square4", 0.0, 2.0, True),
         ("sq4x4_su2_mu03", dict(Lattice_type='"Square"', L1="4", L2="4"), "square4", 0.3, 4.0, False),
         ("chain6_mz_mum05", dict(Lattice_type='"N_leg_ladder"', L1="6", L2="1", ham_Tperp="0.d0"), "chain6", -0.5, 3.0, True)]

def energies(kind):
    if kind == "square4":
        return [-2 * (math.cos(2 * math.pi * a / 4) + math.cos(2 * math.pi * b / 4)) for a in range(4) for b in range(4)]
    n = int(kind[5:])
    return [-2 * math.cos(2 * math.pi * a / n) for a in range(n)]

def reference(kind, mu, beta):
    eps = [e - mu for e in energies(kind)]
    f = [1 / (math.exp(beta * e) + 1) for e in eps]
    kin = 2 * sum(e * x for e, x in zip(eps, f)); part = 2 * sum(f)
    return {"Kin_scal": kin, "Ener_scal": kin, "Part_scal": part, "Pot_scal": 0.0}

def pinned_atom(exe, start):
    """largest deviation of SpinZ_local from the exact values; the pinned site is the one with a value"""
    d = run_alf(exe, start, dict(Lattice_type='"Square"', L1="2", L2="2", ham_U="0.d0", ham_T="0.d0", ham_chem="0.d0", ham_h0="1.d0", Mz=".T.",
                                 Beta="2.d0", Dtau="0.1d0", Nwrap="10", NSweep="2", NBin="1", Ltau="0", Checkerboard=".F.", Symm=".F."), "pinned_atom")
    try:
        text = open(os.path.join(d, "SpinZ_local")).read()
    finally:
        shutil.rmtree(d, ignore_errors=True)
    m = sorted(float(l.strip("( ").split(",")[0]) for l in text.splitlines() if l.lstrip().startswith("("))
    want = [-math.tanh(1.0), 0.0, 0.0, 0.0]
    dev = max(abs(a - b) for a, b in zip(m, want)) if len(m) == 4 else float("inf")
    print("pinned_atom      SpinZ_local", m, "dev %.2e" % dev)
    return dev

def plain_vanilla(exe, start):
    """largest deviation of the two Hubbard_Plain_Vanilla runs from the exact values"""
    pars = dict(ham_name='"Hubbard_Plain_Vanilla"', Lattice_type='"Square"', L2="1", ham_U="0.d0", ham_T="1.d0", Dtau="0.1d0", Nwrap="10",
                NSweep="1", NBin="1", Symm=".F.")
    d = run_alf(exe, start, dict(pars, L1="3", ham_chem="0.d0", Beta="2.d0", Ltau="0"), "vanilla_ring3")
    try:
        worst = 0.0
        for name, r in reference("chain3", 0.0, 2.0).items():
            v, s = bins(d, name)[0]
            print("vanilla_ring3    %-10s run %.14g  ref %.14g" % (name, v / s, r))
            worst = max(worst, abs(v / s - r))
    finally:
        shutil.rmtree(d, ignore_errors=True)
    d = run_alf(exe, start, dict(pars, L1="6", ham_chem="0.3d0", Beta="1.d0", Projector=".T.", Theta="20.d0", Ltau="1"), "vanilla_projector")
    try:
        lines = open(os.path.join(d, "Green_tau")).read().splitlines()[2:]
    finally:
        shutil.rmtree(d, ignore_errors=True)
    nt, empty = 11, 0
    for i in range(0, len(lines) - nt, nt + 1):          # one line k, then nt lines
        eps = -2 * math.cos(float(lines[i].split()[0]))
        if eps > 0:
            empty += 1
            for t in range(nt):
                v = float(lines[i + 1 + t].strip("( ").split(",")[0])
                worst = max(worst, abs(v - 2 * math.exp(-(eps - 0.3) * 0.1 * t)))
    print("vanilla_projector  Green_tau at %d empty k, worst deviation of both runs %.2e" % (empty, worst))
    return worst if empty == 3 else float("inf")

def main():
    exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    control = sys.argv[sys.argv.index("--control") + 1] if "--control" in sys.argv else None
    worst = 0.0; failed = False
    for label, lat, kind, mu, beta, mz in CASES:
        edits = dict(lat, ham_U="0.d0", Checkerboard=".F.", Symm=".F.", ham_T="1.d0", ham_chem="%.3fd0" % mu, Beta="%.3fd0" % beta, Dtau="0.1d0",
                     Nwrap="10", NSweep="2", NBin="3", Ltau="0", Mz=".T." if mz else ".F.")
        d = run_alf(exe, start, edits, label)
        try:
            # the run really is the U = 0, exact-hopping path
            assert float(info_value(d, "Ham_U").replace("D", "E").replace("d", "e")) == 0.0, "Ham_U /= 0"
            assert info_value(d, "Checkerboard").startswith("F"), "Checkerboard is on"
            assert info_value(d, "Symm. decomp").startswith("F"), "Symm is on"
            rmu, rbeta = mu + (0.01 if control == "mu" else 0.0), beta * (1.001 if control == "beta" else 1.0)
            ref = reference(kind, rmu, rbeta)
            for name, r in ref.items():
                b = bins(d, name); vals = [v / s for v, s in b]
                dev = max(abs(v - r) for v in vals) / max(1.0, abs(r))
                spread = max(vals) - min(vals)
                print("%-16s %-10s run %.14g  ref %.14g  rel dev %.2e  (bin spread %.1e)" % (label, name, sum(vals) / len(vals), r, dev, spread))
                worst = max(worst, dev)
                if control is None and (dev > TOL or spread > TOL * max(1.0, abs(r))):
                    failed = True
        finally:
            shutil.rmtree(d, ignore_errors=True)
    if control is None:
        failed = pinned_atom(exe, start) > TOL or failed
        failed = plain_vanilla(exe, start) > TOL or failed
        print("PASS" if not failed else "FAIL: deviation above %.0e" % TOL); sys.exit(1 if failed else 0)
    ok = worst > 1e3 * TOL
    print("control %s: worst deviation %.2e (needs > %.0e): %s" % (control, worst, 1e3 * TOL, "detected" if ok else "NOT DETECTED"))
    sys.exit(0 if ok else 1)

main()
