#!/usr/bin/env python3
"""GPU code knows no model (ticket luisthremer/ALF#28): the device variant of the slot measure evaluates the plan of
Predefined_Obs helper calls a model records; no file of the device code names a model or an observable layout.

Scanned: the algorithm and every device variant (Prog/init, Prog/montecarlo, Prog/observables, Prog/debug; the GPU modules
of the former Prog/gpu sit there since #30) and Libraries/accelerate/ (Fortran, C, C++, HIP, CUDA sources), code only
(comments are skipped). Prog/model and Prog/Hamiltonians are the models' own place and are not scanned.
Findings:
  1. a model name in a string literal (Hubbard, Kondo, tV, LRC, Z2_Matter, Spin_Peierls, Hubbard_Plain_Vanilla, any case),
     or a use of a model module (Hamiltonian_<name>_smod / _mod);
  2. an observable layout: an observable array indexed by a literal (Obs_scal(1), owner%eq(3), ...), or a string literal that is
     the name of an observable file (Green, SpinZ, Ener, ...);
  3. a model parameter (an identifier ham_*; not a type-bound procedure ham%Ham_*, not the run-time key ham_name).
ALLOW lists the known exceptions (path, text of the line, tracking issue); an entry that no longer matches is reported too.
Usage: check_gpu_model_free.py [repo-root]. Prints the findings and exits 1 if there is one.
"""
import os
import re
import sys

FOLDERS = ("Prog/init", "Prog/montecarlo", "Prog/observables", "Prog/debug", "Libraries/accelerate")
SUFFIX = (".f90", ".f", ".c", ".cpp", ".h", ".hpp", ".cu", ".cuh", ".hip")
MODELS = ("hubbard", "kondo", "tv", "lrc", "z2_matter", "spin_peierls", "hubbard_plain_vanilla", "plain_vanilla")
OBS_FILES = ("green", "spinz", "spinxy", "spint", "den", "ener", "kin", "pot", "part", "dimer", "constraint", "cotunneling",
             "phi", "spinden", "parity")
STRING = re.compile(r"'([^']*)'|\"([^\"]*)\"")
MODEL_USE = re.compile(r"\bHamiltonian_(?!main\b|base\b)\w+?_s?mod\b", re.I)
OBS_INDEX = re.compile(r"(?:\bObs_|%\s*)(scal|eq|tau|local)\s*\(\s*\d", re.I)
HAM_PARAM = re.compile(r"(?<!%)(?<!%\s)\bham_(?!name\b)\w+", re.I)

# (path, text the line contains, owner): known exceptions, each with the issue that removes it
ALLOW = [
    # debug-only negative control of ticket #40 (ALF_GPU_FAULT=ownloop): imitates a model that reads G in a loop of its own
    ("Prog/observables/gpu_measure_mod.F90", "probe%scal(1)%Obs_vec(1) = probe%scal(1)%Obs_vec(1) + G(1,2,1)", "luisthremer/ALF#40"),
]


def strip_comment(line, fortran):
    """the code part of a line (strings kept)"""
    out, quote, i = "", None, 0
    while i < len(line):
        c = line[i]
        if quote:
            if c == quote:
                quote = None
        elif c in "'\"":
            quote = c
        elif fortran and c == "!":
            break
        elif not fortran and line.startswith("//", i):
            break
        out += c
        i += 1
    return out


def source_files(root):
    for folder in FOLDERS:
        for d, _, files in os.walk(os.path.join(root, folder)):
            for n in sorted(files):
                if n.lower().endswith(SUFFIX):
                    yield os.path.relpath(os.path.join(d, n), root).replace(os.sep, "/")


def line_findings(code):
    out = []
    for m in STRING.finditer(code):
        s = (m.group(1) if m.group(1) is not None else m.group(2)).strip().lower()
        if s in MODELS:
            out.append("model name %r in a string" % s)
        elif s in OBS_FILES:
            out.append("observable file name %r in a string" % s)
    nostr = STRING.sub("''", code)
    if MODEL_USE.search(nostr):
        out.append("model module %s" % MODEL_USE.search(nostr).group(0))
    if OBS_INDEX.search(nostr):
        out.append("observable layout %s...)" % OBS_INDEX.search(nostr).group(0))
    if HAM_PARAM.search(nostr):
        out.append("model parameter %s" % HAM_PARAM.search(nostr).group(0))
    return out


def findings(root, allow=ALLOW):
    out, used = [], set()
    for rel in source_files(root):
        fortran = rel.lower().endswith((".f90", ".f"))
        with open(os.path.join(root, rel), errors="replace") as f:
            lines = f.read().split("\n")
        in_block = False
        for no, line in enumerate(lines, 1):
            if not fortran:                       # /* ... */ blocks of C and C++
                if in_block:
                    if "*/" not in line:
                        continue
                    line, in_block = line.split("*/", 1)[1], False
                line = re.sub(r"/\*.*?\*/", "", line)
                if "/*" in line:
                    line, in_block = line.split("/*", 1)[0], True
            code = strip_comment(line, fortran)
            for what in line_findings(code):
                hit = [k for k, (p, text, _) in enumerate(allow) if p == rel and text in line]
                if hit:
                    used.update(hit)
                else:
                    out.append("%s:%d: %s: %s" % (rel, no, what, line.strip()))
    for k, (p, text, owner) in enumerate(allow):
        if k not in used:
            out.append("%s: allow-list entry no longer matches (%s): %s" % (p, owner, text))
    return out


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    found = findings(os.path.abspath(root))
    for line in found:
        print(line)
    sys.exit(1 if found else 0)


if __name__ == "__main__":
    main()
