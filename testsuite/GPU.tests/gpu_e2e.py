#!/usr/bin/env python3
"""Helpers for tests that run ALF.out and compare runs; a library, not registered as a test itself.

Used by comparison-tools (compare) and by the walkers/ harnesses (prepare, run, green_precision, tolerance_rule,
null_level). The tolerance rule of a device run against a CPU run is in docs/gpu-tolerance-rule.md."""
import filecmp, glob, os, re, shutil, subprocess, sys

TOL = 1.0e-11          # round-off of the device kernels: |x - y| / max(1, |y|) over all numbers of an output file
PG_FACTOR = 100.0      # tolerance rule: x Precision Green mean of the CPU run
NULL_FACTOR = 30.0     # tolerance rule: x null (CPU-only pair of the same case, Nwrap halved)
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")
NUM_WS = re.compile(r"\s*" + NUM.pattern)      # a number with its leading blanks (a minus sign takes the place of a blank)
ACCEL_KEYS = ("Sequential_scheme", "N_delay")   # keys of the acceleration file (ADR 0004), written to <d>/accel_base
# Debug switches (ticket #17), named like the old environment variables: run() writes them to the debug namelist <d>/debug
# (named by Debug_file in parameters), which only a debug or replay build reads (DEBUG_BUILD).
DEBUG_BUILD = False
DEBUG_ENV = {"ALF_REPLAY": "replay", "ALF_CGR_FAULT": "cgr_fault", "ALF_GPU_SELFTEST": "gpu_selftest", "ALF_GPU_FAULT": "gpu_fault",
             "ALF_GPU_FAULT_STAB": "gpu_fault_stab", "ALF_GPU_FAULT_TAU": "gpu_fault_tau", "ALF_GPU_NOUPDATE": "gpu_noupdate",
             "ALF_GPU_NOOBS": "gpu_noobs", "ALF_GPU_VXB_DBG": "gpu_vxb_dbg", "ALF_GPU_UPROF": "gpu_uprof",
             "ALF_SYNC_SKIP": "sync_skip"}


def debug_namelist(env):
    """(debug namelist text, env without the switches that moved into it)"""
    rest, lines = {}, []
    for k, v in env.items():
        if k in DEBUG_ENV:
            lines.append('%s = "%s"\n' % (DEBUG_ENV[k], v))
        else:
            rest[k] = v
    return "&DEBUG\n" + "".join(lines) + "/\n", rest


def prepare(d, start, edits):
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    accel = {k: v for k, v in edits.items() if k in ACCEL_KEYS}
    edits = {k: v for k, v in edits.items() if k not in ACCEL_KEYS}
    edits["Accel_file"] = '"accel"'           # written by run() from the case's own keys
    with open(os.path.join(d, "accel_base"), "w") as f:
        f.write("".join("%s = %s\n" % kv for kv in accel.items()))
    if DEBUG_BUILD:
        edits["Debug_file"] = '"debug"'
        with open(os.path.join(d, "debug"), "w") as f:
            f.write("&DEBUG\n/\n")
    for f in ("parameters", "seeds"):
        shutil.copy(os.path.join(start, f), os.path.join(d, f))
    p = os.path.join(d, "parameters")
    t = open(p).read()
    for key, val in (("L1", 4), ("L2", 4), ("NSweep", 6), ("NBin", 2)):
        t, n = re.subn(r"(?m)^(%s\s*=\s*)\d+" % key, r"\g<1>%d" % val, t, count=1)
        if n != 1:
            sys.exit("cannot set %s in parameters" % key)
    for key, val in edits.items():
        # existing key: replace the value in every namelist that has it (only the model's namelists are read); new key of &VAR_QMC:
        # inserted before Ltau
        t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(key), r"\g<1>%s" % val, t)   # namelist names: any case
        if n == 0:
            t, n = re.subn(r"(?m)^(Ltau\s*=)", "%s = %s\n\\g<1>" % (key, val), t, count=1)
        if n < 1:
            sys.exit("cannot set %s in parameters" % key)
    open(p, "w").write(t)


def run(exe, d, env_extra, mpiexec):
    env = dict(os.environ, OMP_NUM_THREADS="1")
    for k in [k for k in env if k.startswith(("ALF_GPU_", "ALF_LA_TEST_", "ALF_CGR_", "ALF_HIP_", "ALFSH_", "ALFSB_"))]:
        del env[k]
    text, rest = debug_namelist(env_extra)
    base = open(os.path.join(d, "accel_base")).read()
    for t in [d] + sorted(glob.glob(os.path.join(d, "Temp_*"))):             # next to every parameters file
        with open(os.path.join(t, "accel"), "w") as f:
            f.write("&ACCEL\n" + base + "/\n")
    if DEBUG_BUILD:
        for t in [d] + sorted(glob.glob(os.path.join(d, "Temp_*"))):       # next to every parameters file
            with open(os.path.join(t, "debug"), "w") as f:
                f.write(text)
    elif text != "&DEBUG\n/\n":
        sys.exit("a debug switch %s needs a debug build" % sorted(env_extra))
    env.update(rest)
    cmd = (mpiexec.split() + [exe]) if mpiexec else [exe]
    with open(os.path.join(d, "stdout"), "w") as out:
        rc = subprocess.call(cmd, cwd=d, env=env, stdout=out, stderr=subprocess.STDOUT)
    return rc


def files(d):
    # Langevin_step_<n> holds digests of the checkpoints, which differ with their last bits; the steps themselves are
    # compared through Langevin_time_steps.
    return [f for f in sorted(os.listdir(d)) if f not in ("info", "info_git", "stdout", "accel", "accel_base", "debug")
            and not f.startswith("Langevin_step_") and not os.path.isdir(os.path.join(d, f))]


NONFINITE = re.compile(r"(?i)(?<![A-Za-z_])[-+]?(?:nan|inf|infinity)(?![A-Za-z_])|\*{5,}")


def nonfinite(f):
    """True if a text file holds a NaN, an Inf or a number that did not fit into its field."""
    return bool(NONFINITE.search(open(f, errors="replace").read()))


def unpaired(a, b):
    """Complaints about files that only one of the two run directories has."""
    fa, fb = set(files(a)), set(files(b))
    return [f + " (missing)" for f in sorted(fa - fb)] + [f + " (only in the reference)" for f in sorted(fb - fa)]


def h5diff(fa, fb, *options):
    """None if two HDF5 files agree, else the complaint. A missing h5diff is one: the files are not compared."""
    if not shutil.which("h5diff"):
        return "%s (not compared: h5diff not found)" % os.path.basename(fa)
    # h5diff alone takes two NaN as equal; the dump shows them
    for f in (fa, fb):
        r = subprocess.run(["h5dump", f], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True) \
            if shutil.which("h5dump") else None
        if r is None or r.returncode != 0:
            return "%s (not compared: h5dump failed)" % os.path.basename(fa)
        if re.search(r"(?i)(?<![A-Za-z_])-?(?:nan|inf)(?![A-Za-z_])", r.stdout):
            return "%s (NaN or Inf)" % os.path.basename(fa)
    if subprocess.call(["h5diff"] + list(options) + [fa, fb], stdout=subprocess.DEVNULL) != 0:
        return "%s (h5diff %s)" % (os.path.basename(fa), " ".join(options) or "exact")
    return None


def numdiff(fa, fb):
    """(max abs difference, max of |x-y|/max(1,|y|)) over the numbers of two text files; None if the layout differs."""
    ta, tb = open(fa, errors="replace").read(), open(fb, errors="replace").read()
    if NUM_WS.sub("#", ta) != NUM_WS.sub("#", tb):
        return None
    va = [float(x.replace("D", "E").replace("d", "e")) for x in NUM.findall(ta)]
    vb = [float(x.replace("D", "E").replace("d", "e")) for x in NUM.findall(tb)]
    return (max([abs(x - y) for x, y in zip(va, vb)] + [0.0]),
            max([abs(x - y) / max(1.0, abs(y)) for x, y in zip(va, vb)] + [0.0]))


def green_precision(d):
    """(mean, max) of the 'Precision Green' line of the info file of run directory d, or None"""
    m = re.search(r"Precision Green\s+Mean, Max\s*:\s*(\S+)\s+(\S+)", open(os.path.join(d, "info"), errors="replace").read())
    return (float(m.group(1).replace("D", "E")), float(m.group(2).replace("D", "E"))) if m else None


def tolerance_rule(pg_mean, null):
    """the one GPU-vs-CPU tolerance of every case: max(1e-11, 100 x Precision Green mean of the CPU run, 30 x null); pg_mean / null
    may be None (then that term is dropped)"""
    return max(TOL, PG_FACTOR * (pg_mean or 0.0), NULL_FACTOR * (null or 0.0))


def null_edits(edits, default_nwrap=10):
    """parameter edits of the CPU-only null run: the case with Nwrap halved (1 -> 2), i.e. a different stabilisation grid"""
    nw = int(edits.get("Nwrap", default_nwrap))
    nn = nw // 2 if nw >= 2 else 2
    if edits.get("Projector") == ".T.":
        # Nwrap > Thtrot + 1 moves the host Tau_p to after the sweep (NST_IN = 0): a different measurement, not round-off, so the null
        # keeps the same side of Thtrot + 1 (dtau = 0.1 in the Start parameters)
        tht = int(round(float(edits.get("Theta", "10.d0").replace("d", "e").replace("D", "e")) / 0.1))
        if nw > tht + 1:
            nn = max(nn, tht + 2)
    return dict(edits, Nwrap=str(nn))


def null_level(d_cpu, d_null):
    """null of a case: largest scaled difference over the numeric non-confout files of the two CPU-only run directories (confout may
    differ in the last bits when the stabilisation grid changes: not an observable; the input files differ by Nwrap); None if a layout differs"""
    worst = 0.0
    for f in files(d_cpu):
        fa, fb = os.path.join(d_cpu, f), os.path.join(d_null, f)
        if f in ("parameters", "seeds", "accel") or f.startswith("confout") or f.endswith(".h5") or not os.path.exists(fb) or filecmp.cmp(fa, fb, shallow=False):
            continue
        dd = numdiff(fa, fb)
        if dd is None:
            return None
        worst = max(worst, dd[1])
    return worst


def compare(a, b, strict, tol=TOL):
    """(files that are not within the rules, {file: (max abs diff, max scaled diff)} of the numeric files).  strict: every file
    byte-identical; else confout_* byte-identical and every other file equal to tol (scaled). Both directories must hold the
    same files, with finite numbers (KNOWN_ISSUES CX16)."""
    bad, diffs = unpaired(a, b), {}
    if not files(a):
        bad.append("no output file")
    for f in sorted(set(files(a)) & set(files(b))):
        fa, fb = os.path.join(a, f), os.path.join(b, f)
        if f.endswith(".h5"):
            why = h5diff(fa, fb)
            if why:
                bad.append(why)
        elif nonfinite(fa) or nonfinite(fb):
            bad.append(f + " (NaN or Inf)")
        elif filecmp.cmp(fa, fb, shallow=False):
            diffs[f] = (0.0, 0.0)
        elif strict or f.startswith("confout"):
            bad.append(f)
        else:
            dd = numdiff(fa, fb)
            if dd is None or dd[1] > (tol(f) if callable(tol) else tol):
                bad.append("%s (%s)" % (f, "layout differs" if dd is None else "max abs diff %.3g, scaled %.3g" % dd))
            diffs[f] = dd
    return bad, diffs
