#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14 predeclared production cohort: workloads, cells and seed map (issue 376, protocol comment 1).

Constants only; nothing here runs ALF. usage: science_plan.py <repo> [--selftest]
"""
import hashlib
import sys
from pathlib import Path

SEEDS_SHA256 = "67aca8ef9711c2d8d83d747bc5acb979f5f58f52ef5ddf8c1dfc354f637cbe53"
FIRST_LINE, LAST_LINE, REPLICATES, OWNERS = 198, 581, 24, 4
WORKLOADS = (("L4_mz0", 4, "mz0"), ("L8_su2_1", 8, "su2_1"))  # label, side, resident_benchmark.workload name
GENERATORS = ("fortran", "philox")
OBSERVABLES = ("Ener", "Kin", "Pot", "Part")
SIDE = {label: side for label, side, _ in WORKLOADS}
LTAU = {"L4_mz0": 0, "L8_su2_1": 1}
BINS, SKIP, NSWEEP = 10, 2, 10  # bins 1-2 are the 20 equilibration sweeps, bins 3-10 are measured
SIGN_TOL = 1.e-12
PART_TOL = 1.e-10     # |Re Part_scal / (L^2 sign) - 1| per bin: half filling (separate check, fixed before data)
CONTROL_TOL = 1.e-10  # pooled one-owner / MPI control against the four-owner run
# Counts per owner, from the schedule (Ltrot = 20, sequential updates, LOBS 1..20): per sweep 20 + 19 equal-time
# measurements and, with Ltau = 1, one time-displaced pass. Grouped Fortran runs print the group counts in info.
SWEEPS, EQUAL_COUNT, WRAP_SLICES = BINS * NSWEEP, 39 * BINS * NSWEEP, 40 * BINS * NSWEEP
TAU_COUNT = {label: SWEEPS * ltau for label, ltau in LTAU.items()}
USED_NOT_DATA = ((1, 8), (582, 589), (600, 695), (1000, 1095), (1100, 1107), (1201, 1232), (1241, 1245),
                 (1251, 1259), (1261, 1261), (1271, 1286), (1301, 1309), (1401, 1404), (1501, 1514),
                 (1531, 1546), (1601, 1984), (1991, 1994))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_seeds(repo):
    raw = (Path(repo) / "Scripts_and_Parameters_files/Start/seeds").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == SEEDS_SHA256, "Start/seeds changed")
    return [int(x) for x in raw.split()]


def settings(workload):
    """P16, independent of the template and benchmark generator."""
    side = SIDE[workload]
    return dict(Mz=workload == "L4_mz0", Ltau=LTAU[workload], L1=side, L2=side, Beta=2., Dtau=.1,
                Nwrap=10, Phi_X=0., ham_T=1., ham_chem=0., ham_U=4., Checkerboard=True, Symm=True)


def cells():
    """(workload, generator, replicate) in the declared order."""
    return [(w, g, r) for w, _, _ in WORKLOADS for g in GENERATORS for r in range(REPLICATES)]


def key(cell):
    return "%s/%s/r%02d" % cell


def block_lines(cell):
    """The four 1-based seed file lines of a cell."""
    index = cells().index(cell)
    first = FIRST_LINE + OWNERS * index
    return list(range(first, first + OWNERS))


def ids(seeds, lines):
    """Seeds by persistent ID. ALF reads line N-ID of the run's seeds file, which holds `lines` in file order."""
    return tuple(seeds[line - 1] for line in reversed(lines))


def check_map(seeds, mapping):
    """mapping: cell -> (lines, seeds by ID). Every declared property, checked on the result, not on the formula."""
    require(list(mapping) == cells(), "cells missing or out of order")
    lines = [n for c in mapping for n in mapping[c][0]]
    require(lines == list(range(FIRST_LINE, LAST_LINE + 1)), "lines 198-581 not used once, in order")
    for c, (block, by_id) in mapping.items():
        require(list(by_id) == [seeds[n - 1] for n in block][::-1], "%s: ID assignment not reversed" % key(c))
    used = [s for _, by_id in mapping.values() for s in by_id]
    require(len(used) == len(set(used)), "a seed is used twice")
    forbidden = {seeds[n-1] for a, b in USED_NOT_DATA for n in range(a, b+1)}
    require(not forbidden.intersection(used) and not any(900000000 <= s <= 900001919 for s in used), "cohort overlaps test seeds")
    require(len(set(seeds[:LAST_LINE])) == LAST_LINE, "first 581 seeds not distinct")
    require(not set(used) & set(seeds[:FIRST_LINE - 1]), "cohort overlaps the exact-test seeds")


def seed_map(seeds):
    mapping = {c: (block_lines(c), ids(seeds, block_lines(c))) for c in cells()}
    check_map(seeds, mapping)
    return mapping


def rehearsal_map(seeds):
    sample = [cell for cell in cells() if cell[2] < 2]
    first = 1201
    return {c: (list(range(i, i + 4)), ids(seeds, range(i, i + 4)))
            for n, c in enumerate(sample) for i in [first + 4*n]}


def selftest(repo):
    seeds = read_seeds(repo)
    good = seed_map(seeds)
    first, second = cells()[:2]

    def rejected(label, mapping, numbers=seeds):
        try:
            check_map(numbers, mapping)
        except ValueError as exc:
            print("Detected %s: %s" % (label, exc))
            return
        raise ValueError("missed planted error: " + label)

    rejected("forward ID order", {**good, first: (good[first][0], good[first][1][::-1])})
    rejected("reused block", {**good, second: good[first]})
    rejected("shifted block", {c: ([n + 1 for n in v[0]], ids(seeds, [n + 1 for n in v[0]])) for c, v in good.items()})
    rejected("missing cell", {c: v for c, v in good.items() if c != second})
    twice = list(seeds)
    twice[FIRST_LINE - 1] = twice[FIRST_LINE]
    rejected("repeated seed", {c: (v[0], ids(twice, v[0])) for c, v in good.items()}, twice)
    require(good[cells()[0]][0] == [198, 199, 200, 201] and good[cells()[-1]][0] == [578, 579, 580, 581], "end blocks")
    print("science_plan selftest passed: %d cells" % len(good))


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest(sys.argv[1])
    else:
        for cell, (lines, by_id) in seed_map(read_seeds(sys.argv[1])).items():
            print(key(cell), "%d-%d" % (lines[0], lines[-1]), *("id%d=%d" % (i, s) for i, s in enumerate(by_id)))
