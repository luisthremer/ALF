#!/usr/bin/env python3
"""Seam S4, start-up decision on the acceleration file (ticket luisthremer/ALF#15, ADR 0004).

Each case starts ALF.out on the small Scripts_and_Parameters_files/Start run (2 sweeps, 1 bin) with one acceleration
file, then checks the outcome: a bad file must stop the run (exit status != 0) with its message; a good file must run
and show every setting with its source in the GPU INFO box of the info file.

The debug namelist (ticket luisthremer/ALF#17) has its own cases: a debug build announces itself with a red banner in the
terminal and the info file and reads the namelist named by Debug_file; a non-debug build stops on a Debug_file; the old
environment switches that moved into the namelist stop the run in every build.

Usage: accel_startup.py ALF_DIR ALF_EXE WORK_DIR [--mpiexec "mpiexec -n 1"] [--only CASE,CASE] [--debug-build]
Prints one line per case and "FAILED: <n>" at the end; exit status 1 if a case failed.
"""
import argparse
import glob
import os
import re
import shlex
import shutil
import subprocess
import sys

ACCEL = 'Accel_file = "accel"'

# (name, VAR_QMC line(s) to add or None, acceleration file text or None, "stop"/"run", regex in stdout+stderr or info)
CASES = [
    ("unknown-name", ACCEL, '&ACCEL\nN_dalay = 4\n/\n', "stop",
     r"unknown setting N_dalay \(known: allow_experimental, Sequential_scheme, N_delay\)"),
    ("out-of-range", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = -3\n/\n', "stop",
     r"N_delay = -3 is out of range -1 \.\."),
    ("unused-by-variant", ACCEL, '&ACCEL\nN_delay = 8\n/\n', "stop",
     r"N_delay is not used by Sequential_scheme = standard"),
    ("unknown-variant", ACCEL, '&ACCEL\nSequential_scheme = "fastest"\n/\n', "stop",
     r'Sequential_scheme = "fastest" is not a variant.*standard, delayed, submatrix, auto'),
    ("wrong-type", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = many\n/\n', "stop",
     r"N_delay = many is not an integer"),
    ("set-twice", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\nN_delay = 4\nN_delay = 8\n/\n', "stop",
     r"N_delay is set twice"),
    ("no-equal-sign", ACCEL, '&ACCEL\nN_delay 4\n/\n', "stop", r"line 2: expected name = value"),
    ("no-group", ACCEL, 'N_delay = 4\n', "stop", r"must start with &ACCEL"),
    ("no-end", ACCEL, '&ACCEL\nSequential_scheme = "delayed"\n', "stop", r"no closing /"),
    ("missing-file", 'Accel_file = "no_such_file"', None, "stop", r"cannot open the acceleration file no_such_file"),
    ("old-key-in-VAR_QMC", 'Sequential_scheme = "delayed"', None, "stop",
     r"(?s)moved from &VAR_QMC to the acceleration file.*cannot read namelist &VAR_QMC"),
    ("untuned-defaults", None, None, "run",
     r"(?s)GPU INFO.*Acceleration file\s*: none.*Sequential_scheme\s*= standard\s+\(untuned default\)"
     r".*N_delay\s*= 0\s+\(untuned default"),
    ("from-file", ACCEL, '&ACCEL ! comment\n  sequential_scheme = "Delayed",\n  N_delay = 4  ! fixed\n/\n', "run",
     r"(?s)GPU INFO.*Acceleration file\s*: accel.*Sequential_scheme\s*= delayed\s+\(file\).*N_delay\s*= 4\s+\(file\)"),
]

DEBUG = 'Debug_file = "debug"'
RED = r"\x1b\[1;31m"

# debug namelist cases: (name, build "debug"/"prod"/"any", VAR_QMC line, debug file text, environment, "stop"/"run",
#                        where the regex is searched "all"/"stdout"/"info", regex)
DEBUG_CASES = [
    ("debug-in-production", "prod", DEBUG, '&DEBUG\nreplay = "record"\n/\n', {}, "stop", "all",
     r"Debug_file.*not a debug build"),
    ("production-quiet", "prod", None, None, {}, "run", "all", r"(?s)\A(?!.*DEBUG BUILD).*GPU INFO"),
    ("debug-banner-terminal", "debug", None, None, {}, "run", "stdout", RED + r".*DEBUG BUILD"),
    ("debug-banner-info", "debug", None, None, {}, "run", "info", r"DEBUG BUILD"),
    ("debug-listing", "debug", DEBUG, '&DEBUG ! comment\n  GPU_Fault = "upd",\n/\n', {}, "run", "info",
     r"(?s)DEBUG BUILD.*Debug namelist\s*: debug.*gpu_fault\s*= upd"),
    ("debug-default-file", "debug", DEBUG, "@Debug_default", {}, "run", "info", r"(?s)DEBUG BUILD.*Debug namelist\s*: debug"),
    ("debug-unknown-name", "debug", DEBUG, '&DEBUG\ngpu_fualt = upd\n/\n', {}, "stop", "all",
     r"debug namelist debug, line 2: unknown setting gpu_fualt \(known: .*gpu_fault"),
    ("debug-bad-value", "debug", DEBUG, '&DEBUG\nreplay = bogus\n/\n', {}, "stop", "all",
     r"replay = bogus is invalid \(record or replay\)"),
    ("debug-no-group", "debug", DEBUG, 'replay = record\n', {}, "stop", "all", r"must start with &DEBUG"),
    ("debug-missing-file", "debug", 'Debug_file = "no_such_file"', None, {}, "stop", "all",
     r"cannot open the debug namelist no_such_file"),
    ("env-replay-moved", "any", None, None, {"ALF_REPLAY": "record"}, "stop", "all",
     r"ALF_REPLAY moved to the debug namelist: set replay = \"record\" there"),
    ("env-fault-moved", "any", None, None, {"ALF_CGR_FAULT": "det"}, "stop", "all",
     r"ALF_CGR_FAULT moved to the debug namelist"),
    ("env-gpu-debug-removed", "any", None, None, {"ALF_GPU_DEBUG": "1"}, "stop", "all",
     r"ALF_GPU_DEBUG was removed: configure a debug build"),
]

SHORT = {"NSweep": "2", "NBin": "1", "Ltau": "0"}


def parameters_text(alf, extra):
    with open(os.path.join(alf, "Scripts_and_Parameters_files", "Start", "parameters")) as f:
        text = f.read()
    for k, v in SHORT.items():
        text, n = re.subn(r"(?im)^(\s*%s\s*=\s*)[^!\n]*" % k, lambda m: m.group(1) + v + " ", text)
        assert n == 1, k
    if extra:  # "key = value": replaces the key's line, else is added to &VAR_QMC
        key = extra.split("=")[0].strip()
        text, n = re.subn(r"(?im)^\s*%s\s*=.*$" % key, lambda m: extra, text)
        if n == 0:
            text, n = re.subn(r"(?im)^(\s*&VAR_QMC\b.*)$", lambda m: m.group(1) + "\n" + extra, text)
        assert n == 1
    return text


def run_case(alf, exe, work, mpiexec, case, debug_text=None, env=None, where="all"):
    name, extra, accel, expect, regex = case
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(d, "parameters"), "w") as f:
        f.write(parameters_text(alf, extra))
    shutil.copy(os.path.join(alf, "Scripts_and_Parameters_files", "Start", "seeds"), d)
    if accel is not None:
        with open(os.path.join(d, "accel"), "w") as f:
            f.write(accel)
    if debug_text is not None:
        if debug_text.startswith("@"):      # a file next to the job scripts
            debug_text = open(os.path.join(alf, "Scripts_and_Parameters_files", debug_text[1:])).read()
        with open(os.path.join(d, "debug"), "w") as f:
            f.write(debug_text)
    e = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_GPU_", "ALF_CGR_", "ALF_REPLAY"))}
    e.update(env or {})
    p = subprocess.run(mpiexec + [exe], cwd=d, capture_output=True, text=True, timeout=300, env=e)
    text = p.stdout + p.stderr if where != "info" else ""
    info = os.path.join(d, "info")
    if os.path.exists(info) and where != "stdout":
        with open(info, errors="replace") as f:
            text += f.read()
    stopped = p.returncode != 0
    ok = (stopped == (expect == "stop")) and re.search(regex, text) is not None
    why = "" if ok else " (rc %d, expected %s, message %s)" % (p.returncode, expect,
                                                                "found" if re.search(regex, text) else "missing")
    print("%-20s %s%s" % (name, "ok" if ok else "FAIL", why))
    if not ok:
        print("  ---- output (last 15 lines) ----\n  " + "\n  ".join(text.strip().splitlines()[-15:]))
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("alf")
    ap.add_argument("exe")
    ap.add_argument("work")
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--only", default="")
    ap.add_argument("--debug-build", action="store_true", help="the binary is a debug build (configure.sh DEBUG)")
    a = ap.parse_args()
    only = set(a.only.split(",")) if a.only else None
    # every machine file next to the job scripts must pass the start-up checks
    machine = [("machine-" + os.path.basename(f)[len("Accel_"):], ACCEL, open(f).read(), "run",
                r"(?s)GPU INFO.*Sequential_scheme\s*= \w+\s+\(file\)")
               for f in sorted(glob.glob(os.path.join(a.alf, "Scripts_and_Parameters_files", "Accel_*")))]
    cases = [c for c in CASES + machine if only is None or c[0] in only]
    os.makedirs(a.work, exist_ok=True)
    alf, exe, mpi = os.path.abspath(a.alf), os.path.abspath(a.exe), shlex.split(a.mpiexec)
    failed = sum(not run_case(alf, exe, a.work, mpi, c) for c in cases)
    for name, build, extra, dtext, env, expect, where, regex in DEBUG_CASES:
        if (only is not None and name not in only) or build == ("prod" if a.debug_build else "debug"):
            continue
        failed += not run_case(alf, exe, a.work, mpi, (name, extra, None, expect, regex), dtext, env, where)
    print("FAILED: %d" % failed)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
