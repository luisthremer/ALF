#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A16 independent Hubbard references for the resident schedule."""
import math
import sys
from pathlib import Path

from resident_science import Hubbard, compare, expect_failure, run_case, tolerance
from walker_reference import require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Exact.tests"))
import exact_lib  # noqa: E402


def free_check(result, case, offset=0.):
    # Square 4x4, t=1, no twist, exact hopping. Green_eq counts both
    # species. Green_tau is the per-flavour <c(tau) c†(0)> at every k.
    mu = case.edits["ham_chem"] + offset
    beta = case.edits["Beta"]
    nbins = case.edits["NBin"]
    grid = range(4)
    energies = [-2*(math.cos(k*math.pi/2) + math.cos(q*math.pi/2)) - mu for k in grid for q in grid]
    filling = [1 / (1 + math.exp(beta * e)) for e in energies]
    kin = 2 * math.fsum(e * f for e, f in zip(energies, filling))
    worst = 0.
    for name, value in dict(Kin=kin, Ener=kin, Part=2*math.fsum(filling), Pot=0.).items():
        samples = exact_lib.bins(result.path, name + "_scal")
        require(len(samples) == nbins, f"{name}: wrong bin count")
        for sample, sign in samples:
            require(sign == 1, f"{name}: free sign")
            worst = max(worst, abs(sample - value) / max(1., abs(value)))
    for kind, nt in (("eq", 1), ("tau", case.slices + 1)):
        plain, components = result.bins["Green_" + kind]
        count = case.sites
        stride = 2 * count + (3 if kind == "eq" else 5)
        for ib in range(nbins):
            chunk = plain[ib * stride:(ib + 1) * stride]
            require(chunk[0] == 1, "incorrect free sign")
            seen = set()
            momenta = chunk[-2 * count:]
            for i, (x, y) in enumerate(zip(momenta[::2], momenta[1::2])):
                k, q = (2 * x / math.pi, 2 * y / math.pi)
                require(max(abs(k - round(k)), abs(q - round(q))) < 1.e-12, "invalid momentum")
                a, b = round(k) % 4, round(q) % 4
                seen.add((a, b))
                e = energies[4*a+b]
                for t in range(nt):
                    tau = t * case.edits["Dtau"]
                    expected = 2 * filling[4*a+b] if kind == "eq" else math.exp(-tau*e)/(1+math.exp(-beta*e))
                    index = 2 * (ib * (1 + nt * count) + 1 + i * nt + t)
                    measured = complex(*components[index:index+2])
                    worst = max(worst, abs(measured - expected) / max(1., abs(expected)))
            require(len(seen) == count, "missing or repeated momentum")
    require(worst <= 1.e-10, f"free-fermion error {worst:.6g}")
    print(f"{result.path.name} free-fermion worst={worst:.6g}")


def free_fermions(args, root, layout):
    for mz, mu in ((True, 0.), (False, 0.3)):
        case = Hubbard(dict(L1=4, L2=4, Beta=2., Dtau=0.1, Nwrap=10, Phi_X=0., NSweep=1, NBin=2, Ltau=1,
                            Mz=mz, ham_U=0., ham_T=1., ham_chem=mu, Checkerboard=False, Symm=False))

        def launch(label, width, **kwargs):
            return run_case(args, root, layout, case, f"free-{mz}-{label}", width, **kwargs)

        host = launch("host", 1, disabled=True)
        free_check(host, case)
        null = launch("null", 1, disabled=True, edits=dict(Nwrap=5))
        tol = tolerance(host, null)
        for width in (1, 2, 4):
            trial = launch(width, width)
            compare(trial, host, tol)
            free_check(trial, case)
            expect_failure("shifted chemical potential", lambda: free_check(trial, case, offset=0.01))
    print("Resident exact passed")
    return 0
