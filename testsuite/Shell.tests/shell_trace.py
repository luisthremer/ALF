#!/usr/bin/env python3
"""The trace of the sweep shell (Prog/montecarlo/sweep/shell_trace_mod.F90, luisthremer/ALF#516) of short runs.

The program is a copy of Prog/main.F90 that turns the trace on (shell_trace_hooks_mod.F90). Each case runs at walker
groups of 1, 2 and 4 and as two groups of 2. A row of the trace is a slot call that took place. The rows (pass, visit, step,
slot, slice, walkers) must be the ones that `expected` derives from the parameters alone (Beta, Dtau, Theta, Nwrap, LOBS_ST,
LOBS_EN, Ltau, number and width of the groups). Every width and every build is held against the same list; the printed
digest is that of the columns without the walkers, for a comparison between widths and builds.

Tracing must not change the run. Two checks, neither of which uses the trace:
- output: every file of the run has the same bytes as that of Prog/ALF.out (--plain). HDF5 stores in each file when its
  objects were made: in an .h5 file bytes may differ only inside such a time stamp (same_h5), and so may the digest of
  that file in Langevin_step_<n>. info has the same lines apart from times and git data;
- route: the same program without the trace (word off) counts the same calls of every step, the same calls of slot measure
  per walker and, in a GPU build, the same launches and bytes (slot_counts.txt, counted in every run). A shell that takes a
  loop over the walkers where it would have called the group once is caught here.

Not judged: whether a variant computes the right thing (a propagator that does nothing gives a perfect trace), and whether
one walker has a code path of its own that calls the same slots (#558).

Known differences are in GAPS, each with its issue (#505 is done, that one stays); each one that occurs is printed. A gap
that has closed needs no change here. A route that the shell does not cover writes a row `untraced <name> issue <n>`. Each case names the ones it switches
on: one more or one less fails, and a pass says which they are.

Routes: host (host variants; a GPU build runs them with its device path off), device (GPU builds, the default variants,
one walker per group) and resident (GPU builds, a group kept on the device).

usage: shell_trace.py <repo> <program> <workdir> [--case NAME] [--plain ALF.out] [--gpu-build] [--resident]
                      [--launcher "mpirun ..."] [--tempering]
       shell_trace.py <repo> <program> <workdir> --fault planted-kind|planted-picked|planted-stab [--gpu-build] ...
       shell_trace.py --selftest
"""
import argparse
import filecmp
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
    "Z2_Matter_tau_moves": dict(Model="Z2_Matter", Ltau=0, Ham_T=1.0, Ham_TZ2=1.0, Ham_K=1.0, Ham_J=1.0, Ham_h=1.0, Ham_g=1.0,
                                Ham_U=0.0, Global_tau_moves=True),  # the model asks for moves on a slice if Ham_T is not 0
    "Hubbard_Plain_Vanilla": dict(PROJ, Model="Hubbard_Plain_Vanilla"),
    "tV": dict(Model="tV", Ham_V=-1.0, N_SUN=1),
    "LRC": dict(Model="LRC", ham_U=4.0, ham_alpha=0.0, Percent_change=0.1, Global_tau_moves=True),
    "Spin_Peierls": dict(Model="Spin_Peierls", N_SUN=2, N_FL=1, ham_U=1.5, ham_Lambda=0.1, Ham_omega0=0.5),
}
CONT = dict(Model="Hubbard", Continuous=True, Mz=False, Amplitude=2.0, Delta_t_Langevin_HMC=0.05)
SINGLE = {  # routes that refuse groups, or that need no second width: groups of one only
    "Hubbard_global": dict(Model="Hubbard", Global_moves=True, N_Global=1),
    "Hubbard_HMC": dict(CONT, HMC=True, Leapfrog_steps=2),
    "Hubbard_HMC_only": dict(CONT, HMC=True, Leapfrog_steps=2, Sequential=False),
    "Hubbard_Langevin": dict(CONT, Langevin=True, Sequential=False),
    "Hubbard_MALA": dict(CONT, Global_MALA_moves=True),
    "Hubbard_sequential_MALA": dict(CONT, Sequential_MALA=True),
    "Hubbard_global_tau_MALA": dict(CONT, Global_tau_MALA_moves=True, Nt_sequential_start=1, Nt_sequential_end=16),
}
CASES.update(SINGLE)
CASES["Hubbard_walker_parallel"] = dict(Model="Hubbard")
CASES["Hubbard_tempering"] = dict(Model="Hubbard", N_Tempering_frequency=1)
PARTS = {"Sequential_scheme:wrap+accept+flush 560", "cgr_phase 513"}  # inside the slot calls of every sweep
RESIDENT_TAU = "stab_scheme:tau_reset+tau_wrap 515"
UNTRACED = {  # case -> the routes it runs outside the shell, with their issues
    "Hubbard_global": {"global_moves 465"}, "Hubbard_HMC": {"HMC 465"}, "Hubbard_HMC_only": {"HMC 465"},
    "Hubbard_Langevin": {"Langevin 465"}, "Hubbard_MALA": {"MALA 465"},
    "Hubbard_sequential_MALA": {"sequential_MALA 521"}, "Hubbard_global_tau_MALA": {"global_tau_MALA 521"},
    "Z2_Matter_tau_moves": {"global_tau_moves 521"}, "LRC": {"global_tau_moves 521"}, "Hubbard_tempering": {"tempering_exchange 466"},
}
# every vertex of these runs is moved by the untraced route: no call of Sequential_scheme in wrap
NO_SEQUENTIAL = ("Hubbard_sequential_MALA", "LRC")
LAYOUTS = ((1, 1), (2, 2), (4, 4), (4, 2))  # walkers, group width
COLUMNS = ("pass", "visit", "step", "slot", "slice", "walkers", "nw", "calls", "variant", "kind", "check")
HEADER = ["# ALF shell trace 2", "# " + " ".join(COLUMNS)]
NAMELESS = ("propagate_slice", "time_displaced")  # their calls do not name the walkers: #560 and #515
GAPS = {  # (route, step) -> why its rows may be missing or stand outside a step
    ("host", "sync"): "by design since #505: the one measurement call for the group has no synchronisation step of its own",
    ("resident", "sync"): "by design since #505: the one measurement call for the group has no synchronisation step of its own",
    ("resident", "stab_begin"): "#513: the resident route returns before the timer call",
    ("resident", "stabilise"): "#513: the resident route returns before the timer call",
    ("resident", "tau_m"): "#515: the resident route returns before the timer call",
}


def runs(numbers):
    """1..4,9 for 1 2 3 4 9, as the trace writes them."""
    out, i = [], 0
    while i < len(numbers):
        j = i
        while j + 1 < len(numbers) and numbers[j + 1] == numbers[j] + 1:
            j += 1
        out.append(str(numbers[i]) if i == j else "%d..%d" % (numbers[i], numbers[j]))
        i = j + 1
    return ",".join(out) or "-"


def expected(par, groups, width, sequential=True):
    """[(pass, visit, step, slot, slice, walkers)] of the whole run, from the parameters."""
    slices = round(par["Beta"] / par["Dtau"])
    projector = par.get("Projector", False)
    theta = round(par["Theta"] / par["Dtau"]) if projector else 0
    slices += 2 * theta
    stab = sorted(set(range(par["Nwrap"], slices, par["Nwrap"])) | {slices})
    seen = range(par["LOBS_ST"], par["LOBS_EN"] + 1)
    tau_p = max([0] + [s for s in stab if s <= theta + 1])

    def measured(visit, t):
        return [(visit, "sync", "walker_sync", "-"), (visit, "measure", "measure", str(t))] if t in seen else []
    up, down = [(0, "stab_begin", "stab_scheme", "-")], [(0, "stab_begin", "stab_scheme", "-")]
    for t in range(1, slices + 1):
        up += [(t, "wrap", "propagate_slice", str(t)), (t, "wrap", "Sequential_scheme", str(t))]
        if t in stab:
            up.append((t, "stabilise", "stab_scheme", str(t)))
        up += measured(t, t)
    for visit in range(1, slices + 1):
        t = slices - visit
        down += [(visit, "wrap", "Sequential_scheme", str(t + 1)), (visit, "wrap", "propagate_slice", str(t + 1))]
        down += measured(visit, t)
        if t in stab or t == 0:
            down.append((visit, "stabilise", "stab_scheme", str(t)))
        if par["Ltau"] == 1 and projector and t == tau_p:
            # displacement 0 on slice theta+1 is measured first; the slot moves the functions to every later slice
            down += [(visit, "tau_p", "measure", runs(list(range(theta + 1, slices - theta + 2)))),
                     (visit, "tau_p", "time_displaced", runs(list(range(theta + 2, slices - theta + 2))))]
    if par["Ltau"] == 1 and not projector:
        down += [(slices, "tau_m", "time_displaced", runs(list(range(1, slices + 1)))),
                 (slices, "tau_m", "measure", runs(list(range(slices + 1))))]
        if par.get("HMC"):  # the walk moves the Green function with the forces, through the slot
            down.append((slices, "tau_m", "propagate_slice", runs(list(range(1, slices + 1)))))
    if not sequential:
        up, down = ([r for r in leg if r[2] != "Sequential_scheme"] for leg in (up, down))
    rows, number = [], 0
    for _ in range(par["NSweep"]):
        for g in range(groups):
            ids = runs(list(range(g * width, (g + 1) * width)))
            for leg in (up, down):
                number += 1
                rows += [(number,) + r + ("-" if r[2] in NAMELESS else ids,) for r in leg]
    return rows


def read(text):
    """(rows, count lines, untraced routes, problems) of a trace."""
    rows, counts, untraced, bad = [], [], [], []
    lines = text.splitlines()
    if lines[:2] != HEADER:
        bad.append("unknown header")
    for line in lines[2:]:
        if line.startswith("# counts "):
            counts.append(line)
        elif line.startswith("untraced "):
            w = line.split()
            untraced.append("%s %s" % (w[1], w[3]))
        elif line.startswith("#"):
            bad.append(line)
        else:
            w = line.split(" ", 10)
            if len(w) != 11:
                bad.append("malformed row: " + line)
                continue
            rows.append(dict(zip(COLUMNS, w)))
    return rows, counts, untraced, bad


def key(r):
    return (int(r["pass"]), int(r["visit"]), r["step"], r["slot"], r["slice"], r["walkers"])


def inside(rows, route, notes):
    """The rows of slot calls outside a step, put where the gaps of the resident route say they belong."""
    out, last = [], None
    outside = "WRONG: slot call outside a step"
    for r in rows:
        r = dict(r)
        if r["step"] == "-" and r["check"] == outside and route == "resident" and r["slot"] != "walker_sync":
            step = "stab_begin" if r["slice"] == "-" else "stabilise"
            if r["slot"] != "stab_scheme":
                step = "tau_m"
            r.update(step=step, check="ok")
            notes.add("%s outside its step (%s)" % (step, GAPS[route, step]))
            if step == "tau_m":  # one row per slice and slot: joined to the two rows of the step
                k = next((o for o in out if key(o)[:4] == key(r)[:4]), None)
                if k is not None:
                    k["parts"].append(r["slice"])
                    continue
                r["parts"] = [r["slice"]]
        elif r["step"] == "-" and r["slot"] == "walker_sync" and route == "resident":
            continue
        out.append(r)
    for r in out:
        if "parts" in r:
            r["slice"] = runs([int(s) for s in r.pop("parts") if s != "-"])
    return out


def check(text, par, walkers, width, route, gpu, untraced=frozenset(), sequential=True):
    """(problems, notes, digest) of one trace."""
    rows, counts, ran, bad = read(text)
    notes = set()
    sweeps = par.get("Sequential", True)
    rows = inside(rows, route, notes)
    for r in rows:
        if r["check"] != "ok":
            line = "%s: %s" % (r["step"], r["check"])
            if line not in bad:
                bad.append(line)
    # walker_sync copies data between host and device; only the step sync is a step of the shell, elsewhere it is an aid
    aids = {r["step"] for r in rows if r["slot"] == "walker_sync" and r["step"] != "sync"}
    if aids:
        notes.add("walker_sync also called in " + ", ".join(sorted(aids)))
    rows = [r for r in rows if r["slot"] != "walker_sync" or r["step"] == "sync"]
    want = expected(par, walkers // width, width, sequential) if sweeps else []
    if route == "resident":  # its walk starts without a call of time_displaced: displacement 0 is measured first
        for k in range(1, len(want)):
            if want[k][2:4] == ("tau_m", "measure"):
                want[k - 1], want[k] = want[k], want[k - 1]
    got = [key(r) for r in rows]
    if "sync" not in {r["step"] for r in rows} and all(r["nw"] in (str(width), "0") for r in rows if r["step"] == "measure"):
        if any(w[2] == "sync" for w in want):
            notes.add("no row for sync (%s)" % GAPS.get((route, "sync"), "no issue"))
        if (route, "sync") in GAPS:
            want = [w for w in want if w[2] != "sync"]
    if got != want:
        i = next((k for k, (a, b) in enumerate(zip(got, want)) if a != b), min(len(got), len(want)))
        bad.append("row %d is %s, expected %s" % (i + 1, got[i] if i < len(got) else None, want[i] if i < len(want) else None))
    for r in rows:
        if r["step"] == "wrap" and r["slot"] == "propagate_slice" and r["nw"].isdigit() and int(r["nw"]) * int(r["calls"]) != width:
            bad.append("propagate_slice served %s x %s walkers of %d in pass %s, visit %s" % (r["calls"], r["nw"], width, r["pass"], r["visit"]))
            break
    if len(counts) != (2 * (walkers // width) * par["NSweep"] if sweeps else 0):
        bad.append("%d count lines" % len(counts))
    if not gpu and any(not re.fullmatch(r"# counts pass \d+ launches 0 bytes 0 waits 0", c) for c in counts):
        bad.append("a build without a device path counts device work: " + counts[0])
    untraced = set(untraced) | (PARTS if sweeps else set())
    if route == "resident" and par["Ltau"] == 1:
        untraced.add(RESIDENT_TAU)
    if set(ran) != untraced:
        bad.append("untraced: %s, expected %s" % (sorted(set(ran)), sorted(untraced)))
    kinds = {r["kind"] for r in rows}
    if route == "host" and kinds & {"offload", "vendor"}:
        bad.append("kinds %s on the host route" % sorted(kinds))
    if route != "host" and any(r["kind"] == "cpu" for r in rows if r["step"] == "wrap"):
        bad.append("a host variant in the wrap step of a device route")
    digest = hashlib.sha256("\n".join(" ".join(map(str, k[:5])) for k in got).encode()).hexdigest()[:12]
    return bad, sorted(notes), digest


VARY = re.compile(r"TIME|CPU Time|[Gg]it|[Bb]ranch|commit|N_delay: candidates", re.I)


def same_h5(one, two, now):
    """Whether two HDF5 files agree byte for byte, except in 4-byte Unix times that lie within a day of now in both."""
    if len(one) != len(two):
        return False

    def stamp(k):
        return all(abs(int.from_bytes(f[k:k + 4], "little") - now) < 86400 for f in (one, two))
    k = 0
    while k < len(one):
        if one[k:k + 4096] == two[k:k + 4096]:
            k += 4096
        elif one[k] == two[k]:
            k += 1
        else:
            start = next((s for s in range(max(0, k - 3), k + 1) if stamp(s)), None)
            if start is None:
                return False
            k = start + 4
    return True


def same_output(d, plain):
    """Every file of the plain run against the traced one; the number of files compared."""
    n = 0
    for root, _, files in os.walk(plain):
        for name in files:
            if name in ("stdout", "accel", "parameters", "seeds", "RUNNING", "info_git"):
                continue
            one, two = os.path.join(root, name), os.path.join(d, os.path.relpath(os.path.join(root, name), plain))
            if not os.path.exists(two):
                raise SystemExit("FAIL %s: no file %s" % (d, name))
            if name == "info":
                a, b = ([x for x in open(f, errors="replace") if not VARY.search(x)] for f in (one, two))
                if a != b:
                    raise SystemExit("FAIL %s: info differs from the run without the trace: %s" % (d, [x for x in zip(a, b) if x[0] != x[1]][:2]))
                continue  # info alone is no comparison of results
            n += 1
            same = filecmp.cmp(one, two, shallow=False)
            if not same and name.endswith(".h5"):
                with open(one, "rb") as f, open(two, "rb") as g:
                    same = same_h5(f.read(), g.read(), os.path.getmtime(one))
            if not same and name.startswith("Langevin_step_") and any(f.endswith(".h5") for f in files):
                # it names its checkpoint by a digest of confout_<n>.h5, time stamps included
                a, b = (re.sub(r"(?m)^checkpoint [0-9A-F]{16} ", "checkpoint ", open(f).read()) for f in (one, two))
                same = a == b
            if not same:
                raise SystemExit("FAIL %s: %s differs from the run without the trace" % (d, name))
    if n == 0:
        raise SystemExit("FAIL %s: no output file compared" % d)
    return n


def same_route(d, off, processes):
    """The counters of the run with the trace against those of the same program without it."""
    for name in ["slot_counts.txt"] + ["slot_counts_%d.txt" % p for p in range(1, processes)]:
        with open(os.path.join(d, name)) as f, open(os.path.join(off, name)) as g:
            on, without = f.read().splitlines(), g.read().splitlines()
        if not without or not without[0].startswith("sweep "):
            raise SystemExit("FAIL %s: no counters" % off)
        if on != without:
            raise SystemExit("FAIL %s: the trace changes the route: %s with it, without it %s" % (
                d, *map(list, zip(*[(x, y) for x, y in zip(on, without) if x != y]))))


def trace(a, name, walkers, width, route, fault=None):
    """Run the traced program; (parameters, the trace of every process)."""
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
    label = "%s_%s_%dx%d%s" % (name, route, walkers // width, width, "_" + fault if fault else "")
    if name == "Hubbard_walker_parallel":
        text = text.replace("walker_group_size =", "allow_experimental = .true.; walker_parallel = .true.; walker_group_size =", 1)
    extra = {"resident": "gpu_resident = .true.\nallow_experimental = .true.\n"}.get(route, "")

    def run(program, d, words):
        prepare(d, [text] * (2 if a.tempering else 1), os.path.join(start, "seeds"), 1, "tempering" if a.tempering else "serial")
        for sub in ("", "Temp_0", "Temp_1"):
            accel = os.path.join(d, sub, "accel")
            if not os.path.exists(accel):
                continue
            with open(accel) as f:
                settings = f.read()
            more = extra
            if fault:
                settings = re.sub(r"(?m)^measure = .*\n", "", settings)
                more += 'measure = "%s"\n' % ("planted" if fault == "planted-kind" else "host")
            with open(accel, "w") as f:
                f.write(settings[:settings.rindex("/")] + more + "/\n")
        cmd = (a.launcher.split() if a.launcher else []) + [os.path.abspath(program)] + words
        with open(os.path.join(d, "stdout"), "w") as out:
            rc = subprocess.run(cmd, cwd=d, stdout=out, stderr=subprocess.STDOUT, env=dict(os.environ, OMP_NUM_THREADS="2" if name == "Hubbard_walker_parallel" else "1")).returncode
        if rc != 0 and fault != "planted-operation":
            with open(os.path.join(d, "stdout"), errors="replace") as f:
                print("".join(f.readlines()[-15:]))
            raise SystemExit("FAIL %s: exit code %d" % (d, rc))
    d = os.path.join(a.work, label)
    run(a.program, d, [fault] if fault else [])
    if not fault:
        run(a.plain, d + "_plain", [])
        same_output(d, d + "_plain")
        run(a.program, d + "_off", ["off"])
        if os.path.exists(os.path.join(d + "_off", "shell_trace.txt")):
            raise SystemExit("FAIL %s: the word off does not turn the trace off" % d)
        same_route(d, d + "_off", 2 if a.tempering else 1)
    texts = []
    for name in ["shell_trace.txt"] + (["shell_trace_1.txt"] if a.tempering else []):
        with open(os.path.join(d, name)) as f:
            texts.append(f.read())
    return par, texts


def selftest():
    """The checker itself: a right trace passes, and each planted defect is reported."""
    par = dict(RUN, **CASES["Hubbard"])

    def write(rows, width=1):
        body = ["%d %d %s %s %s %s %d 1 v cpu ok" % (r + (width,)) for r in rows]
        return "\n".join(HEADER + body + ["# counts pass %d launches 0 bytes 0 waits 0" % (i + 1) for i in range(rows[-1][0])] +
                         ["untraced %s issue %s" % tuple(u.split()) for u in sorted(PARTS)]) + "\n"
    good = expected(par, 1, 1)
    # the first pass by hand: beta 1, dtau 0.1, Nwrap 4, measurements on slices 2 to 8; p propagate, v vertices
    hand = "b pv pvsm pvsm pvSsm pvsm pvsm pvsm pvSsm pv pvS".split()
    letters = dict(b=("stab_begin", "stab_scheme"), p=("wrap", "propagate_slice"), v=("wrap", "Sequential_scheme"), s=("sync", "walker_sync"),
                   m=("measure", "measure"), S=("stabilise", "stab_scheme"))
    first = [(1, v) + letters[c] + ("-" if c in "bs" else str(v), "-" if c == "p" else "0") for v, word in enumerate(hand) for c in word]
    assert good[:len(first)] == first and good[len(first)][0] == 2, "the expected rows differ from the ones written by hand"

    def problems(text, groups=1, width=1, untraced=()):
        return check(text, par, groups * width, width, "host", False, frozenset(untraced))[0]
    assert problems(write(good)) == []
    assert problems(write(expected(par, 2, 2), 2), 2, 2) == []
    i = next(k for k in range(1, len(good)) if good[k][2] == "stabilise")
    w = next(k for k in range(1, len(good)) if good[k][:3] == (1, 4, "wrap"))
    m = next(k for k in range(1, len(good)) if good[k][:3] == (1, 5, "measure"))

    def swap(j, k):
        out = list(good)
        out[j], out[k] = out[k], out[j]
        return out

    def slices(rows, change):
        return [r[:4] + (change.get(r[4], r[4]),) + r[5:] if r[0] == 1 and r[2] in ("wrap", "measure") else r for r in rows]
    faults = dict(order=write(swap(i, i + 1)), hop_after_vertices=write(swap(w, w + 1)), no_stab_once=write(good[:i] + good[i + 1:]),
                  twice=write(good[:i] + good[i:i + 1] + good[i:]), no_update=write(good[:w] + good[w + 2:]),
                  no_vertices=write(good[:w + 1] + good[w + 2:]), no_measure=write(good[:m] + good[m + 1:]),
                  no_sync_once=write([g for g in good if g[:3] != (1, 3, "sync")]), no_stab=write([g for g in good if g[2] != "stabilise"]),
                  short=write(good[:-1]), slices_swapped=write(slices(good, {"4": "5", "5": "4"})),
                  wrong=write(good).replace(" ok\n", " WRONG: planted\n", 1), slot=write(good).replace(" measure measure ", " measure walker_sync ", 1),
                  outside=write(good).replace(" measure measure ", " - measure ", 1),
                  counts=write(good).replace("bytes 0", "bytes 8", 1), device=write(good).replace(" cpu ok", " offload ok", 1),
                  hop_twice=write(good).replace("propagate_slice 1 - 1 1", "propagate_slice 1 - 1 2", 1),
                  untraced=write(good) + "untraced global_moves issue 465\n")
    for name, text in faults.items():
        assert problems(text), "the defect %s is not reported" % name
    two = expected(par, 2, 2)
    same_group = [r[:5] + (r[5].replace("2..3", "0..1"),) for r in two]
    assert problems(write(same_group, 2), 2, 2), "a group swept twice is not reported"
    twice_served = [r[:5] + (r[5] + "," + r[5],) if r[2] == "stabilise" else r for r in two]
    assert problems(write(twice_served, 2), 2, 2), "walkers served twice are not reported"
    assert problems(write(good), untraced=["global_moves 465"]), "a missing untraced row is not reported"
    # HDF5 files: a time stamp may differ, a result may not
    now = 1800000000
    data = bytes(range(256)) * 40
    h5 = [data + t.to_bytes(4, "little") + data for t in (now - 1, now, now - 256, 5)]
    assert same_h5(h5[0], h5[1], now) and same_h5(h5[0], h5[2], now) and same_h5(h5[1], h5[1], now)
    changed = bytearray(h5[1])
    changed[77] ^= 1
    assert not same_h5(h5[0], bytes(changed), now) and not same_h5(h5[0], h5[3], now) and not same_h5(h5[0], h5[0] + b"x", now)
    print("PASS selftest: %d planted defects reported" % (len(faults) + 6))


def main():
    if sys.argv[1:] == ["--selftest"]:
        return selftest()
    ap = argparse.ArgumentParser()
    ap.add_argument("repo"); ap.add_argument("program"); ap.add_argument("work")
    ap.add_argument("--case", choices=sorted(CASES))
    ap.add_argument("--plain", default=os.path.join(HERE, "..", "..", "Prog", "ALF.out"), help="the program without the trace")
    ap.add_argument("--gpu-build", action="store_true")
    ap.add_argument("--resident", action="store_true", help="also the groups kept on the device")
    ap.add_argument("--tempering", action="store_true", help="two replicas on two processes")
    ap.add_argument("--fault", choices=("planted-kind", "planted-picked", "planted-stab", "planted-operation"))
    ap.add_argument("--launcher")
    a = ap.parse_args()
    if a.fault == "planted-operation":
        d = os.path.join(a.work, "Hubbard_host_1x1_planted-operation")
        try:
            trace(a, "Hubbard", 1, 1, "host", a.fault)
        except FileNotFoundError:  # stopped before the trace file was made
            with open(os.path.join(d, "stdout"), errors="replace") as f:
                if "does not know Measure_planted of slot_measure_mod" in f.read():
                    return print("PASS planted-operation: the run stops and names it")
        raise SystemExit("FAIL: an operation that the trace does not know does not stop the run")
    if a.fault:
        slot, name = ("stab_scheme", "householder_qr/planted") if a.fault == "planted-stab" else ("measure", "planted")
        for case in ("Hubbard", "Kondo"):
            for walkers, width in ((1, 1), (4, 4)):
                par, texts = trace(a, case, walkers, width, "host", a.fault)
                bad = check(texts[0], par, walkers, width, "host", a.gpu_build)[0]
                named = [b for b in bad if "WRONG" in b and "variant %s of slot %s" % (name, slot) in b]
                if not named or any(r["variant"] != name for r in read(texts[0])[0] if r["slot"] == slot):
                    raise SystemExit("FAIL: the planted variant is not reported: %s" % bad)
                print("PASS %s %s width %d reported: %s" % (a.fault, case, width, named[0]))
        return
    failed = False
    for name in [a.case] if a.case else [c for c in CASES if (c == "Hubbard_tempering") == a.tempering]:
        runs_ = [("host",) + x for x in LAYOUTS]
        if a.gpu_build:
            runs_.append(("device", 1, 1))
        if a.resident and name == "Hubbard":
            runs_ += [("resident",) + x for x in LAYOUTS if x[1] > 1]
        if name == "Hubbard_walker_parallel":
            runs_ = [r for r in runs_ if r[2] > 1]
        if name in SINGLE or a.tempering:
            runs_ = [r for r in runs_ if r[1:] == (1, 1)]
        for route, walkers, width in runs_:
            par, texts = trace(a, name, walkers, width, route)
            for text in texts:
                bad, notes, digest = check(text, par, walkers, width, route, a.gpu_build, UNTRACED.get(name, frozenset()), name not in NO_SEQUENTIAL)
                loops = sorted({r["step"] + ":" + r["slot"] for r in read(text)[0] if r["nw"] != str(width) and r["slot"] != "walker_sync"})
                print("%s %-23s %-8s groups %d width %d steps %s%s" % ("FAIL" if bad else "PASS", name, route, walkers // width, width,
                      digest, " loop over the walkers: " + " ".join(loops) if loops else ""))
                ran = sorted(set(read(text)[2]))
                print("  with %d untraced: %s" % (len(ran), ", ".join("%s (#%s)" % tuple(u.split()) for u in ran)))
                for line in ["  WRONG " + b for b in bad] + ["  difference: " + n for n in notes]:
                    print(line)
                failed = failed or bool(bad)
    if failed:
        raise SystemExit("FAIL")


if __name__ == "__main__":
    main()
