#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Planted faults: decision-records must reject a traced ALF with a broken rule or order, and pass the unbroken one.

The mutants are decision-trace with one source rebuilt with ALF_MUTATE_ACCEPT (vertex_rules.inc) or ALF_MUTATE_ORDER
(dev_tile_mod.F90), both together with ALF_RULE_TEST_BUILD. A rejection is a differing decision in every case, in a group
of four and in a single walker; a mutant that only crashes does not count.

usage: mutants.py <unbroken traced ALF> <mutant> [<mutant> ...] -- [options of decision_records.py]
"""
import re
import subprocess
import sys
from pathlib import Path

CASES = ("hubbard_mz", "hubbard_su2")


def main():
    cut = sys.argv.index("--")
    good, mutants, options = sys.argv[1], sys.argv[2:cut], sys.argv[cut + 1:]
    judge = [sys.executable, str(Path(__file__).with_name("decision_records.py"))]
    failed = []
    for i, exe in enumerate([good, *mutants]):
        run = subprocess.run(judge + [exe, *options, "--cases", ",".join(CASES)], capture_output=True, text=True)
        name = Path(exe).name
        if i == 0:
            ok = run.returncode == 0
        else:
            # one "FAIL <case> <rng>: ..." block per case, one line "<layout>: ... decision N: ..." per layout
            blocks = re.split(r"(?m)^(?=FAIL |PASS )", run.stdout)
            ok = run.returncode == 1 and all(
                any(block.startswith(f"FAIL {case} ") and all(
                    re.search(rf"{layout}: group \d+ walker \d+ decision \d+: ", block)
                    for layout in ("4 walkers, width 4", "1 walkers, width 1")) for block in blocks) for case in CASES)
        print(f"{'PASS' if ok else 'FAIL'} {name}: {'accepted' if run.returncode == 0 else 'rejected'}", flush=True)
        if not ok:
            failed.append(name)
            print(run.stdout[-3000:] + run.stderr[-3000:])
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
