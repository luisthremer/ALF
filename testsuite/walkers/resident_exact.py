#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A16 independent Hubbard references for the resident schedule."""
import math
import sys
from pathlib import Path

from resident_science import Hubbard, compare, expect_failure, run_case, tolerance
from walker_reference import SEEDS_BY_ID, require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Exact.tests"))
import exact_lib  # noqa: E402


def free_check(result, case, offset=0.):
    # Square 4x4, no twist, exact hopping. Green_eq counts both
    # species. Green_tau is the per-flavour <c(tau) c†(0)> at every k.
    mu = case.edits["ham_chem"] + offset
    beta = case.edits["Beta"]
    nbins = case.edits["NBin"]
    grid = range(4)
    energies = [-2*case.edits["ham_T"]*(math.cos(k*math.pi/2) + math.cos(q*math.pi/2)) - mu for k in grid for q in grid]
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
    # At t=U=mu=0 the propagator is the identity. Exercise the individual
    # stabilisation with no hopping or field updates to obscure a bad factor.
    for mz, mu, hopping in ((True, 0., 1.), (False, 0.3, 1.), (True, 0., 0.)):
        name = f"free-{mz}" if hopping else "zero"
        case = Hubbard(dict(L1=4, L2=4, Beta=2., Dtau=0.1, Nwrap=10, Phi_X=0., NSweep=1, NBin=2, Ltau=1,
                            Mz=mz, ham_U=0., ham_T=hopping, ham_chem=mu, Checkerboard=False, Symm=False))

        def launch(label, width, **kwargs):
            return run_case(args, root, layout, case, f"{name}-{label}", width, **kwargs)

        host = launch("host", 1, disabled=True)
        free_check(host, case)
        null = launch("null", 1, disabled=True, edits=dict(Nwrap=5))
        tol = tolerance(host, null)
        for width in ((1, 2, 4) if hopping else (1,)):
            trial = launch(width, width)
            compare(trial, host, tol)
            free_check(trial, case)
            expect_failure("shifted chemical potential", lambda: free_check(trial, case, offset=0.01))
    print("Resident exact passed")
    return 0


def ring_statistics(path, references, count):
    """Same ratio jackknife and 4σ/2% limits as T15. A bin already pools all four owners."""
    failed = []
    for name, reference in references.items():
        records = exact_lib.bins(path, name + "_scal")
        require(len(records) == count, f"{path}: incomplete {name}")
        require(all(abs(sign - 1.) <= 1.e-12 for _, sign in records), f"{path}: wrong {name} sign")
        mean, error = exact_lib.jackknife(records, skip=1)
        require(math.isfinite(mean) and math.isfinite(error) and error >= 0., f"{path}: invalid jackknife")
        delta = abs(mean - reference)
        z = delta / error if error else (0. if delta < 1.e-9 else math.inf)
        precise = error <= 0.02 * max(1., abs(reference))
        print(f"{path.name} {name} mean={mean:.12g} se={error:.9g} exact={reference:.12g} "
              f"z={z:.5f} precise={precise}", flush=True)
        if z > 4. or not precise:
            failed.append(name)
    return failed


def statistics(args, root, layout):
    # Four-site bipartite ring, exact sum over 4**8 HS configurations at the
    # finite time step. The second case transforms one species into holes:
    # at mu=0, (-2)n_up*(1-n_down) = 2*n_up*n_down - 2*n_up, sum <n_up>=2.
    # This maps the repulsive spin decomposition to the attractive density
    # decomposition field by field. The hopping and half filling are unchanged.
    from ref_hubbard_enum import CASES, enumerate_hubbard
    # A missing half of the sum can hide if the sign is also halved.
    control = root / "sign-control"
    control.mkdir()
    (control / "Pot_scal").write_text("2 (0.5,0.) 0.5\n" * 100)
    expect_failure("lost half of both sums", lambda: ring_statistics(control, {"Pot": 1.}, 100))
    failures = []
    for label, mz, coupling, mu, tau in (("ring4_U4_mu03", True, 4., 0.3, 0), ("ring4_U2_mu0", False, -2., 0., 1)):
        exact = enumerate_hubbard(*CASES[label])
        require(abs(exact.pop("avg_sign") - 1.) < 1.e-12, "unexpected sign problem in enumeration")
        if not mz:
            exact["Pot"] -= 4.
            exact["Ener"] -= 4.
        case = Hubbard(dict(Lattice_type="N_leg_ladder", L1=4, L2=1, ham_Tperp=0., Beta=1., Dtau=0.5,
                            Nwrap=2, Phi_X=0., NSweep=25, NBin=100, Ltau=tau, Mz=mz, ham_U=coupling,
                            ham_T=1., ham_chem=mu, Checkerboard=False, Symm=False))
        for mode, width in (("host", 1), ("one", 1), ("two", 2), ("four", 4)):
            run = f"ring-U{coupling:g}-{mode}"
            print(f"{run} 100 bins x 25 sweeps x 4 IDs, discard 1 pooled bin, seeds={SEEDS_BY_ID}", flush=True)
            result = run_case(args, root, layout, case, run, width, disabled=mode == "host")
            bad = ring_statistics(result.path, exact, 100)
            failures.extend(f"{run}:{name}" for name in bad)
            if mode == "four":
                missed = ring_statistics(result.path, {"Pot": -exact["Pot"]}, 100)
                require(missed == ["Pot"], "missed wrong-sign interaction energy")
    require(not failures, f"outside predeclared band: {failures}")
    print("Resident statistics passed")
    return 0
