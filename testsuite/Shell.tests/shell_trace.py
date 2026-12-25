#!/usr/bin/env python3
"""The trace of the sweep shell (Prog/montecarlo/sweep/shell_trace_mod.F90, luisthremer/ALF#516) of short runs.

The program is a copy of Prog/main.F90 that turns the trace on (shell_trace_hooks_mod.F90). Each case runs at walker
groups of 1, 2 and 4 and as two groups of 2. The steps of a trace (columns pass, visit, step, slot) must be the steps that
`expected` derives from the parameters alone (Beta, Dtau, Theta, Nwrap, LOBS_ST, LOBS_EN,
Ltau). Every width and every build is held against the same list, so equal steps at all widths and in GPU=none and
GPU=host follow; the printed digest is that of the steps in the trace, for a comparison between builds.

Known differences are in GAPS, each with its issue. A step may be missing only as a whole, only on the route
named there, and it is printed. A gap that has closed needs no change here.

Routes: host (host variants; a GPU build runs them with its device path off), device (GPU builds, the default variants,
one walker per group) and resident (GPU builds, a group kept on the device).

usage: shell_trace.py <repo> <program> <workdir> [--case NAME] [--gpu-build] [--resident] [--launcher "mpirun ..."]
       shell_trace.py <repo> <program> <workdir> --fault planted-kind|planted-picked [--gpu-build] ...
       shell_trace.py --selftest
"""
import argparse
import hashlib
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "Lowrank.tests"))
sys.path.insert(0, os.path.join(HERE, "..", "walkers"))

RUN = dict(L1=4, L2=4, Beta=1.0, Dtau=0.1, Theta=1.0, Nwrap=4, NSweep=2, NBin=1, Ltau=1, LOBS_ST=2, LOBS_EN=8)
PROJ = dict(Projector=True, LOBS_ST=12, LOBS_EN=18)
CASES = {  # name -> parameters over RUN
    "Hubbard": dict(Model="Hubbard"),
    "Hubbard_projector": dict(PROJ, Model="Hubbard"),
    "Hubbard_projector_late": dict(PROJ, Model="Hubbard", Nwrap=15),  # Nwrap > Thtrot+1: tau_p at the end of the pass
    "Hubbard_submatrix": dict(Model="Hubbard"),
    "Kondo": dict(Model="Kondo", Lattice_type="Bilayer_square", Ham_Uf=1.0),
    "Kondo_projector": dict(PROJ, Model="Kondo", Lattice_type="Bilayer_square", Ham_Uf=1.0),
    "Z2_Matter": dict(Model="Z2_Matter", Ltau=0, Ham_T=0.0, Ham_TZ2=1.0, Ham_K=0.0, Ham_J=0.0, Ham_h=0.0, Ham_g=1.0, Ham_U=0.0,
                      Global_tau_moves=True),
    "Hubbard_Plain_Vanilla": dict(PROJ, Model="Hubbard_Plain_Vanilla"),
    "tV": dict(Model="tV", Ham_V=-1.0, N_SUN=1),
    "LRC": dict(Model="LRC", ham_U=4.0, ham_alpha=0.0, Percent_change=0.1, Global_tau_moves=True),
    "Spin_Peierls": dict(Model="Spin_Peierls", N_SUN=2, N_FL=1, ham_U=1.5, ham_Lambda=0.1, Ham_omega0=0.5),
}
LAYOUTS = ((1, 1), (2, 2), (4, 4), (4, 2))  # walkers, group width
STEPS = {"stab_begin": "stab_scheme", "wrap": "propagate_slice+Sequential_scheme", "stabilise": "stab_scheme",
         "sync": "walker_sync", "measure": "measure", "tau_m": "time_displaced+measure", "tau_p": "-+measure"}
GAPS = {  # (route, step) -> why the step may be missing
    ("host", "sync"): "#505: one measurement call for the group has no synchronisation step of its own",
    ("resident", "sync"): "#505: one measurement call for the group has no synchronisation step of its own",
    ("resident", "stab_begin"): "#513: the resident route returns before the timer call",
    ("resident", "stabilise"): "#513: the resident route returns before the timer call",
    ("resident", "tau_m"): "#515: the resident route returns before the timer call",
}


def expected(par, groups):
    """[(pass, visit, step)] of the whole run, from the parameters."""
    slices = round(par["Beta"] / par["Dtau"])
    projector = par.get("Projector", False)
    theta = round(par["Theta"] / par["Dtau"]) if projector else 0
    slices += 2 * theta
    stab = sorted(set(range(par["Nwrap"], slices, par["Nwrap"])) | {slices})
    seen = range(par["LOBS_ST"], par["LOBS_EN"] + 1)
    tau_p = max([0] + [s for s in stab if s <= theta + 1])
    up, down = [(0, "stab_begin")], [(0, "stab_begin")]
    for t in range(1, slices + 1):
        up.append((t, "wrap"))
        if t in stab:
            up.append((t, "stabilise"))
        if t in seen:
            up += [(t, "sync"), (t, "measure")]
    for visit in range(1, slices + 1):
        t = slices - visit
        down.append((visit, "wrap"))
        if t in seen:
            down += [(visit, "sync"), (visit, "measure")]
        if t in stab or t == 0:
            down.append((visit, "stabilise"))
        if par["Ltau"] == 1 and projector and t == tau_p:
            down.append((visit, "tau_p"))
    if par["Ltau"] == 1 and not projector:
        down.append((slices, "tau_m"))
    legs = (up + [None] + down + [None]) * groups * par["NSweep"]
    rows, number = [], 1
    for item in legs:
        if item is None:
            number += 1
        else:
            rows.append((number,) + item)
    return rows


def read(text):
    """(rows, count lines, problems) of a trace."""
    rows, counts, bad = [], [], []
    lines = text.splitlines()
    if lines[:2] != ["# ALF shell trace 1", "# pass visit step slot width calls variant kind check"]:
        bad.append("unknown header")
    for line in lines[2:]:
        if line.startswith("# counts "):
            counts.append(line)
        elif line.startswith("#"):
            bad.append(line)
        else:
            w = line.split(" ", 8)
            if len(w) != 9:
                bad.append("malformed row: " + line)
                continue
            rows.append(dict(zip(("pass", "visit", "step", "slot", "width", "calls", "variant", "kind", "check"), w)))
            if w[8] != "ok" and "%s: %s" % (w[2], w[8]) not in bad:
                bad.append("%s: %s" % (w[2], w[8]))
    return rows, counts, bad


def check(text, par, walkers, width, route, gpu):
    """(problems, notes, digest) of one trace."""
    rows, counts, bad = read(text)
    notes = []
    want = expected(par, walkers // width)
    got = [(int(r["pass"]), int(r["visit"]), r["step"]) for r in rows]
    present = {r["step"] for r in rows}
    for step in sorted({w[2] for w in want} - present):
        # host route: sync may only be missing where every measurement is one call
        single = route != "host" or all(r["calls"] == "1" for r in rows if r["step"] == "measure")
        if (route, step) in GAPS and single:
            notes.append("no row for %s (%s)" % (step, GAPS[route, step]))
            want = [w for w in want if w[2] != step]
    if got != want:
        i = next((k for k, (a, b) in enumerate(zip(got, want)) if a != b), min(len(got), len(want)))
        bad.append("step %d is %s, expected %s" % (i + 1, got[i] if i < len(got) else None, want[i] if i < len(want) else None))
    for r in rows:
        if r["slot"] != STEPS.get(r["step"]):
            bad.append("step %s names slot %s" % (r["step"], r["slot"]))
            break
    if {r["width"] for r in rows} != {str(width)}:
        bad.append("widths %s, expected %d" % (sorted({r["width"] for r in rows}), width))
    if len(counts) != 2 * (walkers // width) * par["NSweep"]:
        bad.append("%d count lines" % len(counts))
    if not gpu and any(not re.fullmatch(r"# counts pass \d+ launches 0 bytes 0 waits 0", c) for c in counts):
        bad.append("a build without a device path counts device work: " + counts[0])
    kinds = {k for r in rows for k in r["kind"].split("+")}
    if route == "host" and kinds & {"offload", "vendor"}:
        bad.append("kinds %s on the host route" % sorted(kinds))
    if route != "host" and "cpu+" in " ".join(r["kind"] + " " for r in rows if r["step"] == "wrap"):
        bad.append("a host variant in the wrap step of a device route")
    digest = hashlib.sha256("\n".join("%s %s %s %s" % (r["pass"], r["visit"], r["step"], r["slot"])
                                      for r in rows).encode()).hexdigest()[:12]
    return bad, notes, digest


def trace(a, name, walkers, width, route, fault=None):
    """Run the traced program; (parameters, trace)."""
    from compare_schemes import make_text, prepare, with_scheme
    from walker_gate import with_group, with_walkers
    par = dict(RUN, **CASES[name])
    start = os.path.join(a.repo, "Scripts_and_Parameters_files", "Start")
    with open(os.path.join(start, "parameters")) as f:
        text, missing = make_text(f.read(), par)
    if missing:
        raise SystemExit("unknown parameters %s" % missing)
    scheme = "submatrix" if "submatrix" in name else "standard"
    text = with_group(with_scheme(with_walkers(text, walkers), scheme, 3), width, a.gpu_build and route == "host")
    d = os.path.join(a.work, "%s_%s_%dx%d%s" % (name, route, walkers // width, width, "_" + fault if fault else ""))
    prepare(d, [text], os.path.join(start, "seeds"), 1, "serial")
    extra = {"resident": "gpu_resident = .true.\nallow_experimental = .true.\n"}.get(route, "")
    accel = os.path.join(d, "accel")
    with open(accel) as f:
        settings = f.read()
    if fault:
        settings = re.sub(r"(?m)^measure = .*\n", "", settings)
        extra += 'measure = "%s"\n' % ("planted" if fault == "planted-kind" else "host")
    with open(accel, "w") as f:
        f.write(settings[:settings.rindex("/")] + extra + "/\n")
    cmd = (a.launcher.split() if a.launcher else []) + [os.path.abspath(a.program)] + ([fault] if fault else [])
    with open(os.path.join(d, "stdout"), "w") as out:
        rc = subprocess.run(cmd, cwd=d, stdout=out, stderr=subprocess.STDOUT, env=dict(os.environ, OMP_NUM_THREADS="1")).returncode
    if rc != 0:
        with open(os.path.join(d, "stdout"), errors="replace") as f:
            print("".join(f.readlines()[-15:]))
        raise SystemExit("FAIL %s: exit code %d" % (d, rc))
    with open(os.path.join(d, "shell_trace.txt")) as f:
        return par, f.read()


def selftest():
    """The checker itself: a right trace passes, and each planted defect is reported."""
    par = dict(RUN, **CASES["Hubbard"])

    def write(rows):
        body = ["%d %d %s %s 1 1 v %s ok" % (p, v, s, STEPS[s], "+".join(["cpu"] * (STEPS[s].count("+") + 1))) for p, v, s in rows]
        return "\n".join(["# ALF shell trace 1", "# pass visit step slot width calls variant kind check"] + body +
                         ["# counts pass %d launches 0 bytes 0 waits 0" % (i + 1) for i in range(4)]) + "\n"
    good = expected(par, 1)
    # the first pass by hand: beta 1, dtau 0.1, Nwrap 4, measurements on slices 2 to 8
    hand = "b w wsm wsm wSsm wsm wsm wsm wSsm w wS".split()
    letters = dict(b="stab_begin", w="wrap", s="sync", m="measure", S="stabilise")
    first = [(1, v, letters[c]) for v, word in enumerate(hand) for c in word]
    assert good[:len(first)] == first and good[len(first)][0] == 2, "the expected steps differ from the ones written by hand"

    def problems(text, width=1):
        return check(text, par, width, width, "host", False)[0]
    assert problems(write(good)) == []
    swapped = list(good)
    i = next(k for k in range(1, len(good)) if good[k][2] == "stabilise")
    swapped[i], swapped[i + 1] = swapped[i + 1], swapped[i]
    faults = dict(order=write(swapped), missing=write(good[:i] + good[i + 1:]), twice=write(good[:i] + good[i:i + 1] + good[i:]),
                  one_sync=write([g for g in good if g[:3] != (1, 3, "sync")]), no_stab=write([g for g in good if g[2] != "stabilise"]),
                  short=write(good[:-1]), wrong=write(good).replace(" ok\n", " WRONG: planted\n", 1),
                  slot=write(good).replace(" measure measure ", " measure walker_sync ", 1),
                  counts=write(good).replace("bytes 0", "bytes 8", 1), device=write(good).replace(" cpu ok", " offload ok", 1))
    for name, text in faults.items():
        assert problems(text), "the defect %s is not reported" % name
    print("PASS selftest: %d planted defects reported" % len(faults))


def main():
    if sys.argv[1:] == ["--selftest"]:
        return selftest()
    ap = argparse.ArgumentParser()
    ap.add_argument("repo"); ap.add_argument("program"); ap.add_argument("work")
    ap.add_argument("--case", choices=sorted(CASES))
    ap.add_argument("--gpu-build", action="store_true")
    ap.add_argument("--resident", action="store_true", help="also the groups kept on the device")
    ap.add_argument("--fault", choices=("planted-kind", "planted-picked"))
    ap.add_argument("--launcher")
    a = ap.parse_args()
    if a.fault:
        for walkers, width in ((1, 1), (4, 4)):
            par, text = trace(a, "Hubbard", walkers, width, "host", a.fault)
            bad = check(text, par, walkers, width, "host", a.gpu_build)[0]
            named = [b for b in bad if "slot measure" in b and "WRONG" in b]
            if not named or ("planted" not in named[0] and a.fault == "planted-kind"):
                raise SystemExit("FAIL: the planted variant is not reported: %s" % bad)
            print("PASS %s width %d reported: %s" % (a.fault, width, named[0]))
        return
    failed = False
    for name in [a.case] if a.case else CASES:
        runs = [("host",) + x for x in LAYOUTS]
        if a.gpu_build:
            runs.append(("device", 1, 1))
        if a.resident and name == "Hubbard":
            runs += [("resident",) + x for x in LAYOUTS if x[1] > 1]
        for route, walkers, width in runs:
            par, text = trace(a, name, walkers, width, route)
            bad, notes, digest = check(text, par, walkers, width, route, a.gpu_build)
            calls = {r["step"]: r["calls"] for r in read(text)[0]}
            print("%s %-22s %-8s groups %d width %d steps %s calls %s" % ("FAIL" if bad else "PASS", name, route, walkers // width, width, digest,
                  ",".join("%s:%s" % c for c in calls.items())))
            for line in ["  WRONG " + b for b in bad] + ["  difference: " + n for n in notes]:
                print(line)
            failed = failed or bool(bad)
    if failed:
        raise SystemExit("FAIL")


if __name__ == "__main__":
    main()
