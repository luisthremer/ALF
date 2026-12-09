#!/usr/bin/env python3
"""Every reduction variable of a combined target construct is mapped back to the host (ticket luisthremer/ALF#108,
KNOWN_ISSUES G13).

OpenMP 4.5 makes a scalar on a target construct firstprivate; only OpenMP 5.0 maps a reduction variable of a combined
`target ... reduction(...)` construct tofrom. GCC 11 follows 4.5: the reduced value never reaches the host, the variable
keeps its value from before the construct (0 for the device scalar observables, G13). Rule: on a `!$omp target` directive
(continuation lines included) every variable of a reduction clause also appears in a map(tofrom: ...) or map(from: ...)
clause of the same directive.
Usage: check_target_reduction.py [repo-root]. Prints the findings and exits 1 if there is one.
"""
import os
import re
import sys

FOLDERS = ("Prog", "Libraries", "testsuite")
OMP = re.compile(r"^\s*!\$omp&?\s*(.*)$", re.I)
REDUCTION = re.compile(r"\breduction\s*\(\s*[^:()]+:([^)]*)\)", re.I)
MAP_BACK = re.compile(r"\bmap\s*\(\s*(?:always\s*,\s*)?(?:tofrom|from)\s*:([^)]*)\)", re.I)


def fortran_files(root):
    for folder in FOLDERS:
        for d, _, files in os.walk(os.path.join(root, folder)):
            for n in sorted(files):
                if n.lower().endswith((".f90", ".f")):
                    yield os.path.relpath(os.path.join(d, n), root).replace(os.sep, "/")


def directives(lines):
    """(line number, directive text with its continuation lines joined) of every !$omp directive"""
    i = 0
    while i < len(lines):
        m = OMP.match(lines[i])
        if not m:
            i += 1
            continue
        start, text = i + 1, m.group(1).rstrip()
        while text.endswith("&") and i + 1 < len(lines) and OMP.match(lines[i + 1]):
            i += 1
            text = text[:-1] + " " + OMP.match(lines[i]).group(1).lstrip("&").rstrip()
        yield start, text
        i += 1


def names(lst):
    return {n.strip().lower() for n in lst.split(",") if n.strip()}


def findings(root):
    out = []
    for rel in fortran_files(root):
        with open(os.path.join(root, rel), errors="replace") as f:
            lines = f.read().split("\n")
        for ln, text in directives(lines):
            if not re.match(r"target\b", text, re.I) or re.match(r"target\s+(update|enter|exit|data)\b", text, re.I):
                continue
            red = set().union(*[names(m) for m in REDUCTION.findall(text)]) if REDUCTION.search(text) else set()
            back = set().union(*[names(m) for m in MAP_BACK.findall(text)]) if MAP_BACK.search(text) else set()
            missing = sorted(red - back)
            if missing:
                out.append("%s:%d: reduction variable(s) %s not in map(tofrom: ...) (KNOWN_ISSUES G13)"
                           % (rel, ln, ", ".join(missing)))
    return out


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    r = findings(os.path.abspath(root))
    for x in r:
        print(x)
    sys.exit(1 if r else 0)
