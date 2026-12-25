#!/usr/bin/env python3
"""The gaps of the variant registry (luisthremer/ALF#507, ADR 0018), checked against slot_gaps.txt.

One short run of ALF.out writes the SLOT KINDS box (every slot with the kinds it has variants of). Rules:
  1. every slot of SLOTS is in the box, and no other (written here, independent of the program);
  2. every slot has a CPU default, and in a GPU build an offload default (vendor builds: a device variant), or
     slot_gaps.txt lists the gap with its issue number;
  3. a listed gap that has closed, seen in a GPU build with the generic backend, fails as well;
  4. every Accel_declare_limit of a backend (a refusal) names "issue #n" in its reason or is listed with a number.
The rules are first run on planted violations; one that passes fails the test.

Usage: slot_gaps.py ALF_DIR ALF_EXE WORK_DIR [--mpiexec "mpiexec -n 1"]
"""
import argparse
import glob
import os
import re
import shlex
import subprocess
import sys

from coverage_matrix import prepare

HERE = os.path.dirname(os.path.abspath(__file__))
SLOTS = ("propagate_slice", "measure", "Sequential_scheme", "walker_sync", "langevin_forces", "time_displaced",
         "stab_scheme", "cgr_phase")


def read_gaps(text):
    """(slot gaps {(slot, kind): issue}, refusals {(backend, feature): issue}, errors)"""
    gaps, refusals, errors = {}, {}, []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = [x.strip() for x in line.split("|")]
        if len(f) != 4 or f[0] not in ("slot", "refusal") or not re.fullmatch(r"#\d+", f[3]):
            errors.append("line without an issue number or of another form: " + line)
        else:
            (gaps if f[0] == "slot" else refusals)[(f[1], f[2])] = f[3]
    return gaps, refusals, errors


def parse_box(info):
    """(header, {slot: set of kinds}) of the SLOT KINDS box, or None"""
    m = re.search(r"-+ SLOT KINDS -+\n(.*?)\n -{20,}", info, re.S)
    if not m:
        return None
    lines = m.group(1).splitlines()
    slots = {}
    for line in lines[1:]:
        name, rest = line.split("kinds:")
        slots[name.strip()] = set(rest.split("missing default:")[0].split())
    return lines[0].strip(), slots


def slot_errors(header, slots, gaps):
    gpu = header.startswith("GPU build")
    generic = header.split()[-1] in ("HOST", "OMP")
    errors = ["slot %s is not in the report" % s for s in SLOTS if s not in slots]
    errors += ["slot %s is new: add it to SLOTS" % s for s in slots if s not in SLOTS]
    for slot, kinds in slots.items():
        for kind, have in (("cpu", {"cpu"}), ("offload", {"offload", "vendor"})):
            if kind == "offload" and not gpu:
                continue
            listed = (slot, kind) in gaps
            if not kinds & have and not listed:
                errors.append("slot %s has no %s default and no issue number in slot_gaps.txt" % (slot, kind))
            if gpu and generic and kind in kinds and listed:
                errors.append("slot %s has a %s default now: remove its line from slot_gaps.txt" % (slot, kind))
    return errors


def refusals_of(sources):
    """[(backend, feature, statement)] of the Accel_declare_limit calls in {backend: Fortran text}"""
    out = []
    for backend, text in sources.items():
        joined = re.sub(r"&[ \t]*\n\s*&?", "", text)
        for m in re.finditer(r"(?mi)^\s*call\s+Accel_declare_limit\(\s*'(\w+)'(.*)$", joined):
            out.append((backend, m.group(1), m.group(2)))
    return out


def refusal_errors(found, listed):
    errors = ["refusal %s of backend %s has no issue number" % (f, b) for b, f, s in found
              if not re.search(r"issue #\d+", s) and (b, f) not in listed]
    names = {(b, f) for b, f, _ in found}
    errors += ["slot_gaps.txt lists refusal %s of backend %s, which no backend declares" % (f, b)
               for b, f in listed if (b, f) not in names]
    return errors


def planted_errors():
    """every planted violation must be reported"""
    full = {s: {"cpu", "offload"} for s in SLOTS}
    head = "GPU build, backend OMP"
    plants = {
        "no CPU default": slot_errors(head, dict(full, measure={"offload"}), {}),
        "lost offload default": slot_errors(head, dict(full, measure={"cpu"}), {}),
        "lost device default, vendor build": slot_errors("GPU build, backend CUDA", dict(full, measure={"cpu"}), {}),
        "closed gap still listed": slot_errors(head, full, {("measure", "offload"): "#1"}),
        "slot gone": slot_errors(head, {s: k for s, k in full.items() if s != "measure"}, {}),
        "gap without issue number": read_gaps("slot | measure | offload | later")[2],
        "refusal without issue number": refusal_errors(
            refusals_of({"x": "    call Accel_declare_limit('f', &\n         & 'no')\n"}), {}),
    }
    return ["planted violation not seen: " + k for k, v in plants.items() if not v]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("alf")
    p.add_argument("exe")
    p.add_argument("work")
    p.add_argument("--mpiexec", default="")
    a = p.parse_args()
    errors = planted_errors()
    gaps, listed, bad = read_gaps(open(os.path.join(HERE, "slot_gaps.txt")).read())
    errors += bad
    sources = {os.path.basename(os.path.dirname(f)): open(f).read()
               for f in glob.glob(os.path.join(a.alf, "Libraries", "accelerate", "backends", "*", "accel_backend_*.F90"))}
    found = refusals_of(sources)
    if not found:
        errors.append("no Accel_declare_limit found in the backends")
    errors += refusal_errors(found, listed)

    d = os.path.abspath(a.work)
    prepare(a.alf, d, "Hubbard", 1)
    run = subprocess.run(shlex.split(a.mpiexec) + [os.path.abspath(a.exe)], cwd=d, capture_output=True, text=True,
                         timeout=240)
    info = os.path.join(d, "info")
    box = parse_box(open(info).read()) if run.returncode == 0 and os.path.exists(info) else None
    if box is None:
        errors.append("no SLOT KINDS box (ALF.out exit %d)\n%s" % (run.returncode, (run.stdout + run.stderr)[-2000:]))
    else:
        print(box[0])
        for slot, kinds in box[1].items():
            print("  %-18s %s" % (slot, " ".join(sorted(kinds))))
        errors += slot_errors(box[0], box[1], gaps)
    for e in errors:
        print("ERROR: " + e)
    print("FAILED: %d" % len(errors))
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
