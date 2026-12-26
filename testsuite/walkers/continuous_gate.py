#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Four continuous-field walkers vs separate ALF runs, including restart.

Production bins pool walkers. The linked test driver writes one bin per
walker per sweep so the raw observable files can be compared byte for byte.
The public executable must still refuse multiple walkers for these schemes.
"""
from pathlib import Path
import argparse
import shutil
import tempfile

from walker_gate import C, execute, make_text, prepare, with_walkers
from walker_reference import SEEDS_BY_ID

CASES = {
    "langevin": dict(Langevin=True, Max_Force=0.25),
    "hmc": dict(HMC=True, Leapfrog_steps=3, N_HMC_sweeps=2),
    "global": dict(Global_MALA_moves=True, N_Global_MALA_sweeps=2),
    "sequential": dict(Sequential=True, Sequential_MALA=True),
    "tau": dict(Sequential=True, Global_tau_MALA_moves=True),
    "hmc-mala": dict(HMC=True, N_HMC_sweeps=1, Global_MALA_moves=True, N_Global_MALA_sweeps=3),
    "mixed": dict(HMC=True, Global_MALA_moves=True, Sequential=True,
                  Sequential_MALA=True, Global_tau_MALA_moves=True, Nt_sequential_start=1, Nt_sequential_end=4),
    "hmc-global": dict(HMC=True, Global_moves=True, Leapfrog_steps=2),
}
ACTIVITY = {
    "Langevin": "Langevin Mean, Max",
    "HMC": "HMC Acceptance",
    "Sequential_MALA": "Sequential MALA Force",
    "Global_tau_MALA_moves": "Global tau MALA Force",
    "Global_MALA_moves": "Global Acceptance_MALA",
}
BINS = 3


def run(exe, folder, text, seeds, previous, record="confin"):
    prepare(folder, [text], seeds, 1, "serial")
    if previous:
        for path in previous.glob("confout_*"):
            shutil.copyfile(path, folder / path.name.replace("confout", record))
        if (previous / "steps.out").exists():
            shutil.copyfile(previous / "steps.out", folder / "steps.in")
        steps = previous / "Langevin_time_steps"
        if steps.exists() and not (folder / "steps.in").exists():
            shutil.copy(steps, folder)
    if execute(exe, folder, None, 1):
        raise AssertionError(f"{folder}\n{(folder / 'stdout').read_text()}")
    return folder


def observables(folder):
    files = {p.name: p.read_bytes() for p in folder.iterdir()
             if p.name.endswith(("_scal", "_eq", "_tau"))}
    assert "Ener_scal" in files and all(files.values()), folder
    return files


def check_bins(singles, split, ltau):
    actual = observables(split)
    refs = [observables(d) for d in singles]
    assert all(r.keys() == actual.keys() for r in refs), split
    assert any(f.endswith("_eq") for f in actual), split
    assert any(f.endswith("_tau") for f in actual) == bool(ltau), split
    for name, data in actual.items():
        lines = [r[name].splitlines(keepends=True) for r in refs]
        n, extra = divmod(len(lines[0]), BINS)
        assert not extra and n and all(len(x) == n * BINS for x in lines), name
        expected = b"".join(line for i in range(BINS) for x in (lines if i % 2 == 0 else reversed(lines)) for line in x[i*n:(i+1)*n])
        assert data == expected, split / name
    return len(actual) * C


def check_case(start, exe, driver, folder, options, ltau, reference_exe):
    pars = dict(L1=4, L2=1, Lattice_type="N_leg_ladder", Checkerboard=False,
                Continuous=True, Beta=1.0, Nwrap=4, Ltau=ltau, Sequential=False,
                NSweep=1, NBin=BINS)
    pars.update(options)
    text, missing = make_text((start / "parameters").read_text(), pars)
    assert not missing, missing
    seeds = (start / "seeds").read_text().split()[:C]
    assert tuple(map(int, reversed(seeds))) == SEEDS_BY_ID
    prev = {}
    count = 0
    for stage in ("fresh", "restart"):
        base = folder / stage
        base.mkdir(parents=True)
        seed = base / "seeds"
        singles = []
        for c, value in enumerate(reversed(seeds)):
            seed.write_text(value + "\n")
            key = f"single{c}"
            prev[key] = run(reference_exe, base / key, text, seed, prev.get(key))
            singles.append(prev[key])
        reference = [(d / "confout_0").read_bytes() for d in singles]
        assert len(set(reference)) == C
        seed.write_text("\n".join(seeds) + "\n")
        info = " ".join((singles[0] / "info").read_text().split())
        for flag, marker in ACTIVITY.items():
            if options.get(flag):
                assert marker in info, (folder, marker)
        if stage == "fresh":
            grouped = base / "grouped"       # ALF.out with all walkers in one process: the chains of the single runs
            prepare(grouped, [with_walkers(text, C)], seed, 1, "serial")
            assert execute(exe, grouped, None, 1) == 0, grouped
            for c, data in enumerate(reference):
                assert data == (grouped / f"confout_{c}").read_bytes(), (grouped, c)
        d = run(driver, base / "split", text, seed, prev.get("split"), record="held")
        prev["split"] = d
        if options.get("HMC") and options.get("Global_MALA_moves") and not options.get("Sequential"):
            # HMC and the three MALA decisions each measure 10 equal-time slices.
            # Only the last decision of each scheme starts a time-displaced pass.
            counts = [tuple(map(int, row.split())) for row in (d / "counts").read_text().splitlines()]
            expected = [(i+1, c, 40, 2*ltau) for i in range(BINS)
                        for c in (range(C) if i % 2 == 0 else reversed(range(C)))]
            assert counts == expected, (d, counts, expected)
        for c, data in enumerate(reference):
            path = d / f"confout_{c}"
            assert data == path.read_bytes(), path
        if options.get("Langevin"):
            expected = [(s / "Langevin_time_steps").read_bytes() for s in singles]
            assert len(set(expected)) > 1
            assert (d / "steps.out").read_bytes() == b"".join(expected), d
        count += check_bins(singles, d, ltau)
    if options.get("Langevin") and not options["Projector"] and not ltau:
        for index, value in enumerate(("", "0", "NaN", "-1", "Infinity")):
            bad = folder / f"bad-steps-{index}"
            prepare(bad, [text], seed, 1, "serial")
            (bad / "Langevin_time_steps").write_text(value + "\n")
            assert execute(exe, bad, None, 1) != 0 and "Langevin_time_steps" in (bad / "stdout").read_text(), bad
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("start", "exe", "driver", "work"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--reference", type=Path, help="Pinned single-walker executable for byte comparisons")
    args = parser.parse_args()
    start, exe, driver, work = args.start, args.exe.resolve(), args.driver.resolve(), args.work
    reference = args.reference.resolve() if args.reference else exe
    work.mkdir(parents=True, exist_ok=True)
    total = 0
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        for name, options in CASES.items():
            for projector in (False, True):
                for ltau in (0, 1):
                    label = f"{name}-projector{int(projector)}-ltau{ltau}"
                    case = dict(options, Projector=projector, Theta=1.0)
                    total += check_case(start, exe, driver, Path(tmp) / label, case, ltau, reference)
                    print(label, "fresh and restarted OK", flush=True)
    print(total, "per-walker observable file comparisons")


if __name__ == "__main__":
    main()
