#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""RULE: a backend limit that holds for some builds or updates only stops exactly those, with the backend's reason.

A GPU=host ALF executable with the test-only backend limits_backend.F90 declares the limits a case names in
ALF_TEST_LIMITS (reason `test backend limit <name>`); the programs ask only philox and philox_builds.
The registration says from the build flags whether this build is one the limit philox_builds leaves open:
  --philox-build  open: no Tempering, parallel parameters, HDF5, STAB1/2/3 or LOG
"""
import argparse
import os
import re
import shlex
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import accel_startup
from accel_startup import ACCEL, run_case

_one_key = accel_startup.parameters_text


def parameters_text(alf, extra):
    """As accel_startup, plus `@first:key = value` for a key several namelists have (the first is the generic model)."""
    lines = extra.split("\n")
    text = _one_key(alf, "\n".join(l for l in lines if not l.startswith("@first:")))
    for line in (l[len("@first:"):] for l in lines if l.startswith("@first:")):
        text, n = re.subn(r"(?im)^\s*%s\s*=.*$" % line.split("=")[0].strip(), lambda m: line, text, count=1)
        assert n == 1, line
    return text


accel_startup.parameters_text = parameters_text

PHILOX = '&ACCEL\nrng = "philox"\n/\n'
RUNS = r"effective=philox"
IMPORT = "\nRestart_import_configuration = .T."


def snapshot(d):
    """Every file of the run folder except the info files, as restart_philox.py compares folders."""
    found = {}
    for root, _, names in os.walk(d):
        for name in names:
            if name not in ("info", "info_git"):
                path = os.path.join(root, name)
                with open(path, "rb") as f:
                    found[os.path.relpath(path, d)] = f.read()
    return found


def launch(alf, exe, d, mpi, extra, accel, limits):
    with open(os.path.join(d, "parameters"), "w") as f:
        f.write(parameters_text(alf, extra))
    with open(os.path.join(d, "accel"), "w") as f:
        f.write(accel)
    e = dict(os.environ)
    if limits is not None:
        e["ALF_TEST_LIMITS"] = limits
    p = subprocess.run(mpi + [exe], cwd=d, capture_output=True, text=True, timeout=300, env=e)
    return p.returncode, p.stdout + p.stderr


def refused_start(alf, exe, work, mpi, kind, regex):
    """A start the limit philox refuses changes no file: fresh, continuation of the run, import of its configuration.

    The first run has the same settings and no limit; a continuation then changes nothing but the limit.
    """
    name = "philox-refused-%s" % kind
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(alf, "Scripts_and_Parameters_files", "Start", "seeds")) as f:
        seeds = f.readlines()
    with open(os.path.join(d, "seeds"), "w") as f:
        f.writelines(seeds)
    accel = PHILOX
    extra = ACCEL
    why = []
    if kind != "fresh":
        rc, out = launch(alf, exe, d, mpi, extra, accel, "")
        if rc != 0:
            why.append("the first run failed, rc %d: %s" % (rc, " | ".join(out.strip().splitlines()[-3:])))
        if kind == "import":             # an import starts new statistics and new streams: no output, new seeds
            extra += IMPORT
            for f in os.listdir(d):
                if not f.startswith(("confout", "info")):
                    os.remove(os.path.join(d, f))
            with open(os.path.join(d, "seeds"), "w") as f:
                f.writelines(seeds[16:] + seeds[:16])
    with open(os.path.join(d, "parameters"), "w") as f:      # the inputs of the refused run are part of "before"
        f.write(parameters_text(alf, extra))
    with open(os.path.join(d, "accel"), "w") as f:
        f.write(accel)
    before = snapshot(d)
    if not why:
        rc, out = launch(alf, exe, d, mpi, extra, accel, "philox")
        after = snapshot(d)
        if rc == 0 or not re.search(regex, out):
            why.append("rc %d, message %s: %s" % (rc, "found" if re.search(regex, out) else "missing",
                                                  " | ".join(l.strip() for l in out.strip().splitlines()
                                                             if "rror" in l or "limit" in l)[:200]))
        if after != before:
            changed = sorted(set(before) ^ set(after)) + sorted(n for n in before if n in after and before[n] != after[n])
            why.append("the refused run changed files: %s" % " ".join(changed[:8]))
    print("%-20s %s%s" % (name, "FAIL" if why else "ok", " (%s)" % "; ".join(why) if why else ""))
    return not why


def cases(a):
    """(name, parameters, acceleration file, expected end, message, limits of the test backend)."""
    build = r"test backend limit philox_builds\b"
    scoped = [("philox-builds", ACCEL, PHILOX, "run", RUNS, "philox_builds") if a.philox_build == "open"
              else ("philox-builds", ACCEL, PHILOX, "stop", build, "philox_builds")]
    return scoped + [
        ("philox-no-limit", ACCEL, PHILOX, "run", RUNS, ""),
        ("philox-limit", ACCEL, PHILOX, "stop", r"test backend limit philox\b", "philox"),
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("alf")
    ap.add_argument("exe")
    ap.add_argument("work")
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--mpiexec2", default="", help="launcher for two ranks: the starts that must change no file")
    ap.add_argument("--philox-build", choices=("open", "refused"), required=True)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    alf, exe, mpi = os.path.abspath(a.alf), os.path.abspath(a.exe), shlex.split(a.mpiexec)
    failed = 0
    for name, extra, accel, expect, regex, limits in cases(a):
        env = {"ALF_TEST_LIMITS": limits}
        failed += not run_case(alf, exe, a.work, mpi, (name, extra, accel, expect, regex), env=env)
    # The limit answers before the start is accepted: nothing is renamed, locked or written.
    ranks = shlex.split(a.mpiexec2) if a.mpiexec2 else mpi
    for kind in ("fresh", "continuation", "import"):
        failed += not refused_start(alf, exe, a.work, ranks, kind, r"ERROR: (Error: )?test backend limit philox\b")
    print("FAILED: %d" % failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
