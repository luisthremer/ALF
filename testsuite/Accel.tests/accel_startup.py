#!/usr/bin/env python3
"""Seam S4, start-up decision on the acceleration file (ticket luisthremer/ALF#15, ADR 0004).

Each case starts ALF.out on the small Scripts_and_Parameters_files/Start run (2 sweeps, 1 bin) with one acceleration
file, then checks the outcome: a bad file must stop the run (exit status != 0) with its message; a good file must run
and show every setting with its source in the GPU INFO box of the info file.

Usage: accel_startup.py ALF_DIR ALF_EXE WORK_DIR [--mpiexec "mpiexec -n 1"] [--only CASE,CASE]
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


def run_case(alf, exe, work, mpiexec, case):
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
    p = subprocess.run(mpiexec + [exe], cwd=d, capture_output=True, text=True, timeout=300)
    text = p.stdout + p.stderr
    info = os.path.join(d, "info")
    if os.path.exists(info):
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
    a = ap.parse_args()
    only = set(a.only.split(",")) if a.only else None
    # every machine file next to the job scripts must pass the start-up checks
    machine = [("machine-" + os.path.basename(f)[len("Accel_"):], ACCEL, open(f).read(), "run",
                r"(?s)GPU INFO.*Sequential_scheme\s*= \w+\s+\(file\)")
               for f in sorted(glob.glob(os.path.join(a.alf, "Scripts_and_Parameters_files", "Accel_*")))]
    cases = [c for c in CASES + machine if only is None or c[0] in only]
    os.makedirs(a.work, exist_ok=True)
    failed = sum(not run_case(os.path.abspath(a.alf), os.path.abspath(a.exe), a.work, shlex.split(a.mpiexec), c)
                 for c in cases)
    print("FAILED: %d" % failed)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
