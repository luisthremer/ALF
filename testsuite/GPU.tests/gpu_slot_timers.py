#!/usr/bin/env python3
"""Per-slot timers of the sweep (ticket #42), whole ALF.out runs of a debug GPU build (GPU=host is enough).

Run A: debug namelist empty (the default): the info file has no "GPU slot timer" line.
Run B: same parameters and seeds with gpu_uprof = "1": the info file has one line per slot, and the call counts are those of the
       algorithm for these parameters (expected values from the parameters, not from the code):
         sweep total (Sweep_up/down)       2 per sweep (one up, one down)
         wrap+update (Wrap_slice, excl.)   2 x Ltrot per sweep (every slice once up, once down)
         tau_m pass (all inside)           1 per sweep (Ltau = 1, finite temperature)
       and the time-displaced pass reports its three parts (hopping, operator segments, CGR2_2) as update timers.
A and B: every output file equal up to rounding (the timers only read the clock and synchronise the device). Device sums are not
       bitwise reproducible (reduction order: two runs without timers differ in the last 1-2 digits, issue #162), so numbers are
       compared token by token with |a-b| <= RTOL*max(|a|,|b|) + ATOL; all non-numeric text must be identical.
Planted defect (shown once, see docs/benchmarks/warp_baseline/README.md): a delay in one slot appears in that slot only.
usage: gpu_slot_timers.py <ALF.out> <Start dir>"""
import filecmp, os, re, shutil, subprocess, sys, tempfile

exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
BETA, DTAU, NWRAP, NSWEEP, NBIN = 2.0, 0.1, 5, 2, 2
LTROT = round(BETA / DTAU)
SWEEPS = NSWEEP * NBIN
EXPECT = {"sweep total (Sweep_up/down)": 2 * SWEEPS, "wrap+update (Wrap_slice, excl.)": 2 * LTROT * SWEEPS,
          "tau_m pass (all inside)": SWEEPS}
TAU_PARTS = ["tau hopping (mmthr/l)", "tau op segments Vslice", "tau CGR2_2 (dev_cgr22)"]
SLOT = re.compile(r"GPU slot timer:\s*(.*?)\s+total s\s+(\S+) calls (\d+)")
UPD = re.compile(r"GPU update timer:\s*(.*?)\s+total s\s+(\S+) calls (\d+)")


RTOL, ATOL = 1e-10, 1e-12  # last-digit noise is ~1e-15 relative; a real timer side effect changes values far more


def num(t):
    try:
        return float(t.strip("(),").replace("D", "E").replace("d", "e"))  # complex values are written as (re, im)
    except ValueError:
        return None


def same_file(a, b):
    """Files equal up to rounding of numbers; returns '' if equal, else a description of the first difference."""
    if filecmp.cmp(a, b, shallow=False):
        return ""
    try:
        la, lb = open(a).read().splitlines(), open(b).read().splitlines()
    except UnicodeDecodeError:
        return "binary files differ"
    if len(la) != len(lb):
        return "line count %d vs %d" % (len(la), len(lb))
    for i, (x, y) in enumerate(zip(la, lb), 1):
        tx, ty = x.split(), y.split()
        if len(tx) != len(ty):
            return "line %d: token count differs" % i
        for u, v in zip(tx, ty):
            if u == v:
                continue
            fu, fv = num(u), num(v)
            if fu is None or fv is None or abs(fu - fv) > RTOL * max(abs(fu), abs(fv)) + ATOL:
                return "line %d: %s vs %s" % (i, u, v)
    return ""


def run(d, uprof):
    os.makedirs(d)
    for f in ("parameters", "seeds"):
        shutil.copy(os.path.join(start, f), d)
    t = open(os.path.join(d, "parameters")).read()
    edits = {"L1": "4", "L2": "4", "Beta": "%.1fd0" % BETA, "Dtau": "%.1fd0" % DTAU, "Nwrap": str(NWRAP), "NSweep": str(NSWEEP),
             "NBin": str(NBIN), "Ltau": "1", "Debug_file": '"debug"'}
    for k, v in edits.items():
        t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(k), lambda m: m.group(1) + v, t)
        if n == 0:
            sys.exit("cannot set %s" % k)
    open(os.path.join(d, "parameters"), "w").write(t)
    open(os.path.join(d, "debug"), "w").write('&DEBUG\n%s/\n' % ('gpu_uprof = "1"\n' if uprof else ""))
    env = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_GPU_", "ALFSH_"))}
    env["OMP_NUM_THREADS"] = "1"
    r = subprocess.run([exe], cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        sys.exit("FAIL: run %s ended with rc %d" % (d, r.returncode))
    return open(os.path.join(d, "info")).read()


root = tempfile.mkdtemp(prefix="gpu_slot_timers_")
bad = []
try:
    info_a = run(os.path.join(root, "off"), False)
    info_b = run(os.path.join(root, "on"), True)
    if SLOT.search(info_a) or UPD.search(info_a):
        bad.append("timers off by default: the info file of the run without gpu_uprof has timer lines")
    slots = {m.group(1).strip(): int(m.group(3)) for m in SLOT.finditer(info_b)}
    upd = {m.group(1).strip(): int(m.group(3)) for m in UPD.finditer(info_b)}
    print("slot timers:", slots)
    print("update timers:", upd)
    for name, n in EXPECT.items():
        if slots.get(name) != n:
            bad.append("slot '%s': calls %s, expected %d" % (name, slots.get(name), n))
    for name in TAU_PARTS:
        if not upd.get(name):
            bad.append("tau pass part '%s' not reported" % name)
    for f in sorted(os.listdir(os.path.join(root, "off"))):
        if f in ("info", "debug") or os.path.isdir(os.path.join(root, "off", f)):
            continue
        diff = same_file(os.path.join(root, "off", f), os.path.join(root, "on", f))
        if diff:
            bad.append("output file %s differs between timers off and on beyond rounding (%s)" % (f, diff))
    if bad:
        print("\n".join("FAIL: " + b for b in bad))
        sys.exit(1)
    print("PASS: slot timers off by default, call counts as expected, outputs equal up to rounding")
finally:
    shutil.rmtree(root, ignore_errors=True)
