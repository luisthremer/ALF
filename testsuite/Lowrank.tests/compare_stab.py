#!/usr/bin/env python3
"""Compare two ALF executables (e.g. default stabilisation against STAB1 / STAB2 / STAB3 / LOG builds) on the serial
scenarios of testsuite/test_branch_parameters.json with the same seeds (P2.8.5).  Per scenario: is confout byte-identical,
and the largest relative difference max|a - b| / max(|a|, |b|, 1) of all observables (compare_schemes.compare).
Usage: compare_stab.py --exe-a A --exe-b B --start <ALF>/Scripts_and_Parameters_files/Start --work DIR [--tol 1e-8]
       [--skip NAME,NAME]  (scenarios left out, listed in the output; the machine gate leaves out HMC_1: release_gate.py
       STAB_CHAOTIC). The machine gate runs it with --stab (test gate-compare-stab, ticket #97)."""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_schemes import make_text, prepare, execute, compare


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe-a", required=True)
    ap.add_argument("--exe-b", required=True)
    ap.add_argument("--start", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--skip", default="", help="scenarios left out, comma separated")
    args = ap.parse_args()
    args.exe_a, args.exe_b, args.start = (os.path.abspath(x) for x in (args.exe_a, args.exe_b, args.start))
    skip = [x for x in args.skip.split(",") if x]
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "..", "test_branch_parameters.json")) as f:
        scen = json.load(f)
    with open(os.path.join(args.start, "parameters")) as f:
        template = f.read()
    os.environ["OMP_NUM_THREADS"] = "1"
    bad = 0
    for name, (model, pars) in scen.items():
        if isinstance(pars, list):
            continue
        if name in skip:
            print("%-26s left out (--skip)" % name)
            continue
        text, missing = make_text(template, pars, 2, None)
        if missing:
            continue
        dirs = []
        for tag, exe in (("a", args.exe_a), ("b", args.exe_b)):
            w = os.path.join(args.work, tag, name)
            prepare(w, [text], os.path.join(args.start, "seeds"), 1, "serial")
            dirs.append((w, execute(exe, w, None, 1)))
        if dirs[0][1] != 0 or dirs[1][1] != 0:
            print("%-26s rc %s / %s" % (name, dirs[0][1], dirs[1][1]))
            bad += 1
            continue
        same, worst, problem = compare(dirs[0][0], dirs[1][0])
        ok = problem is None and worst <= args.tol
        bad += not ok
        print("%-26s confout %-9s max rel diff %.2e %s%s" % (name, "identical" if same else "differs", worst,
                                                              "ok" if ok else "FAIL", "  " + problem if problem else ""))
    print("FAILED: %d" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
