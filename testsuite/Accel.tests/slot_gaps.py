#!/usr/bin/env python3
"""The gaps of the variant registry (luisthremer/ALF#507, ADR 0018) in the build under test, checked against slot_gaps.txt.

One short run of ALF.out writes the SLOT KINDS box (every slot with the kinds it has variants of). Rules:
  1. every slot of SLOTS is in the box, and no other; exactly the slots of SELECTIONS select a method (no host/device
     meaning, nothing to miss); both lists are written here, independent of the program;
  2. every other slot has, in a build without GPU, a CPU default and, in a GPU build (no host variants), a generic offload
     default (a vendor kernel alone is not one), or a line of slot_gaps.txt that applies to this build lists the gap with its issue number;
  3. a line that applies to this build and whose gap has closed fails;
  4. every Accel_declare_limit of a backend (a refusal) names "issue #n" in its text.
The test cannot ask GitHub: whether the issues are open is checked by hand. The rules are first run on planted
violations; one that passes fails the test.

Usage: slot_gaps.py ALF_DIR ALF_EXE WORK_DIR [--flags="-DSTAB1 ..."] [--mpiexec "mpiexec -n 1"]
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
SLOTS = ("propagate_slice", "measure", "Sequential_scheme", "langevin_forces", "time_displaced",
         "stab_scheme", "cgr_phase")
SELECTIONS = ("cgr_phase",)


def read_gaps(text):
    """([(slot, kind, issue, builds)], errors)"""
    gaps, errors = [], []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = [x.strip() for x in line.split("|")]
        if (len(f) != 5 or f[0] != "slot" or f[1] not in SLOTS or f[2] not in ("cpu", "offload")
                or not re.fullmatch(r"#\d+", f[3]) or not re.fullmatch(r"\*|\w+([+,]\w+)*", f[4])):
            errors.append("malformed line (slot | known slot | cpu or offload | #issue | builds): " + line)
        else:
            gaps.append(tuple(f[1:]))
    return gaps, errors


def applies(builds, flags):
    """does a line's builds field match the -D flags of this build?"""
    defines = set(re.findall(r"-D(\w+)", flags))
    return builds == "*" or any(set(alt.split("+")) <= defines for alt in builds.split(","))


def parse_box(info):
    """(header, {slot: set of kinds, or None for a method selection}) of the SLOT KINDS box, or None"""
    m = re.search(r"-+ SLOT KINDS -+\n(.*?)\n -{20,}", info, re.S)
    if not m:
        return None
    lines = m.group(1).splitlines()
    slots = {}
    for line in lines[1:]:
        if line.rstrip().endswith("selects a method"):
            slots[line.split()[0]] = None
            continue
        name, rest = line.split("kinds:")
        slots[name.strip()] = set(rest.split("missing default:")[0].split())
    return lines[0].strip(), slots


def slot_errors(header, slots, gaps, flags):
    gpu = header.startswith("GPU build")
    listed = {(s, k) for s, k, _, builds in gaps if applies(builds, flags) and k == ("offload" if gpu else "cpu")}
    errors = ["slot %s is not in the report" % s for s in SLOTS if s not in slots]
    errors += ["slot %s is new: add it to SLOTS" % s for s in slots if s not in SLOTS]
    for slot, kinds in slots.items():
        if (kinds is None) != (slot in SELECTIONS):
            errors.append("slot %s: method selection and placement do not agree with SELECTIONS" % slot)
        if kinds is None:
            errors += ["slot %s selects a method: remove its %s line" % (s, k) for s, k in listed if s == slot]
            continue
        for kind in ("offload",) if gpu else ("cpu",):
            if kind not in kinds and (slot, kind) not in listed:
                errors.append("slot %s has no %s default and no line in slot_gaps.txt" % (slot, kind))
            if kind in kinds and (slot, kind) in listed:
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


def refusal_errors(found):
    return ["refusal %s of backend %s has no issue number in its text" % (f, b) for b, f, st in found
            if not re.search(r"issue #\d+", st)]


def planted_errors():
    """every planted violation must be reported"""
    full = {s: None if s in SELECTIONS else {"cpu", "offload"} for s in SLOTS}
    head = "GPU build, backend X"
    line = [("measure", "offload", "#1", "STAB1,STAB2")]
    plants = {
        "no CPU default": slot_errors("Host build", dict(full, measure={"offload"}), [], ""),
        "lost offload default": slot_errors(head, dict(full, measure={"cpu"}), [], ""),
        "vendor kernel only": slot_errors(head, dict(full, measure={"cpu", "vendor"}), [], ""),
        "line of another build": slot_errors(head, dict(full, measure={"cpu"}), line, "-DSTAB3"),
        "closed gap still listed": slot_errors(head, full, line, "-DALF_GPU -DSTAB2"),
        "placement taken for a selection": slot_errors(head, dict(full, measure=None), [], ""),
        "slot gone": slot_errors(head, {s: k for s, k in full.items() if s != "measure"}, [], ""),
        "gap without issue number": read_gaps("slot | measure | offload | later | *")[1],
        "unknown slot": read_gaps("slot | nosuch | offload | #1 | *")[1],
        "refusal without issue number": refusal_errors(
            refusals_of({"x": "    call Accel_declare_limit('f', &\n         & 'no')\n"})),
    }
    errors = ["planted violation not seen: " + k for k, v in plants.items() if not v]
    if slot_errors(head, dict(full, measure={"cpu"}), line, "-DSTAB1"):
        errors.append("a listed gap of this build is reported")
    return errors


def main():
    p = argparse.ArgumentParser()
    p.add_argument("alf")
    p.add_argument("exe")
    p.add_argument("work")
    p.add_argument("--mpiexec", default="")
    p.add_argument("--flags", default="")
    a = p.parse_args()
    errors = planted_errors()
    gaps, bad = read_gaps(open(os.path.join(HERE, "slot_gaps.txt")).read())
    errors += bad
    sources = {os.path.basename(os.path.dirname(f)): open(f).read()
               for f in glob.glob(os.path.join(a.alf, "Libraries", "accelerate", "backends", "*", "accel_backend_*.F90"))}
    found = refusals_of(sources)         # no backend refuses anything today; rule 4 still holds for a new refusal
    errors += refusal_errors(found)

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
            print("  %-18s %s" % (slot, "selects a method" if kinds is None else " ".join(sorted(kinds))))
        errors += slot_errors(box[0], box[1], gaps, a.flags)
    for e in errors:
        print("ERROR: " + e)
    print("FAILED: %d" % len(errors))
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
