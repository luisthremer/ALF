#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Acquisition adapter for the unchanged Exact.tests reference calculations and decisions."""
import re
import sys

import science_plan as plan
import science_run as runner
import science_v2 as decoder
from science_plan import require

PROGRAMS = {
    "free": ("u0_free_fermions",),
    "mu": ("u0_free_fermions", "--control", "mu"),
    "beta": ("u0_free_fermions", "--control", "beta"),
    "enum": ("hubbard_enum_vs_qmc",),
    "U": ("hubbard_enum_vs_qmc", "--control", "U"),
    "hmc": ("hmc_vs_exact",),
    "hmc-U": ("hmc_vs_exact", "--control", "U"),
    "mala-global": ("mala_vs_ed", "global"),
    "mala-sequential": ("mala_vs_ed", "sequential"),
    "mala-tau": ("mala_vs_ed", "global-tau"),
    "mala-bias": ("mala_vs_ed", "sequential", "--control", "bias"),
}


def exact(args, root, rng, name):
    program, *flags = PROGRAMS[name]
    if rng == "philox" and name == "mala-bias":
        flags[0] = "global"
    refusal = rng == "philox" and name in ("mala-sequential", "mala-tau")
    start = args.repo / "Scripts_and_Parameters_files/Start"
    code = args.repo / "testsuite/Exact.tests" / (program + ".py")
    argv = [sys.executable, code, args.cpu / "Prog/ALF.out", start, *flags, "--rng", rng, "--keep", root]
    if args.rehearse:
        argv.append("--rehearse")
    rc = runner.command(argv, root, 1800)
    print("Exact command", list(map(str, argv)), "exit", rc)
    if refusal:
        require(rc == 1 and (root / "stderr").read_text().splitlines() ==
                ["expected refusal: sequential or global-tau MALA"],
                "missing specific Philox MALA refusal")
    else:
        require(rc == 0, f"{name} exited {rc}, see stdout and stderr")


def verify(path, rng, seed, edits):
    """Check original output before the reference computes its statistic or removes scratch files."""
    info = (path / "info").read_text()
    require(info.count("FIN TIME:") == 1 and info.count(f"RNG requested={rng} effective={rng} stream=1 state=1") == 1
            and info.count("RNG mode=fresh input=none") == 1, "wrong generator or incomplete")
    require(re.findall(r"Seed_in\s+(-?\d+)", info) == [str(seed)], "seed")
    n, m = int(edits["NBin"]), int(edits["NSweep"])
    runner.analysis.printed(info, "Sweeps", m)
    runner.analysis.printed(info, "Bins", n)
    if rng == "philox":
        rows = decoder.decode_manifest(path / "confout.manifest", path)
        require(len(rows) == 1, "expected one owner")
        r = rows[0]["record"]
        require(r["rng/key"] == [seed, 0] and r["rng/counter"][2:] == [0, 0] and r["bins"] == n
                and r["sweeps"] == n*m, "Philox tuple or progress")
        decoder.check_cursor(r)
    else:
        require((path / "confout_0").is_file() and not (path / "confout.manifest").exists(), "native checkpoint")
    for name in plan.OBSERVABLES:
        rows = runner.analysis.observable_rows(path / (name + "_scal"))
        require(len(rows) == n and all(len(row) == 4 and row[0] == 2 for row in rows), "scalar record count or shape")
        require(all(abs(row[-1] - 1.) <= plan.SIGN_TOL for row in rows), f"unexpected {name} sign")
