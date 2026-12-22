#!/usr/bin/env python3
"""Check the dependency direction of the library tree (ticket luisthremer/ALF#6, ADR 0003).

Direction: common <- linalg <- accelerate <- simulation; Analysis <- linalg (ticket #7: Analysis uses only common, io,
lattice, linalg and itself). Rules:
  1. nothing in Libraries/linalg/ or Analysis/ uses a module defined in Libraries/accelerate/; Analysis/ also uses none
     of Libraries/parallel/ or Prog/ (listed exceptions below);
  2. nothing in Libraries/common/ uses a module defined in Libraries/linalg/ or Libraries/accelerate/;
  3. vendor sources (.cu, .c, .cpp, .h) sit only under Libraries/accelerate/backends/<technology>/ (Libraries/HDF5/ is
     skipped: it holds the local HDF5 installation of configure.sh, third-party build output, not ALF source). One named
     exception: Libraries/io/alf_fs.c, plain POSIX with no vendor code (folder listing and fsync of fs_mod, #373);
  4. Libraries/linalg/ has no GPU preprocessor switch (ALF_GPU, ALF_LA_*): the device variants of la_* are installed at
     run time by the accelerate layer (ticket #19), so linalg and Analysis build and link without a GPU SDK.
Usage: check_library_layers.py [repo-root]. Prints the violations and exits 1 if there is one.
"""
import os
import re
import sys

# Files exempt from rules 1-2. Empty since ticket #19 (linalg_mod no longer selects vendor code); do not add to this set.
ALLOW = set()

# Analysis programs take the OpenMP thread check from parallel/ and compile the lattice module Predefined_Lattices
# (Prog/model/) themselves; listed, do not add to this set.
ANALYSIS_ALLOW = {"check_omp_num_threads_mod", "predefined_lattices"}

USE = re.compile(r"^\s*use\b[\s,]*(?:,\s*(?:non_)?intrinsic\s*)?(?:::)?\s*(\w+)", re.I)
MODULE = re.compile(r"^\s*module\s+(\w+)\s*$", re.I)
VENDOR_EXT = (".cu", ".c", ".cpp", ".h")
# Not vendor code: the POSIX side of Libraries/io/fs_mod.F90. Exact paths only.
POSIX_SOURCES = {"Libraries/io/alf_fs.c"}
GPU_SWITCH = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif)\b.*\b(ALF_GPU|ALF_LA_\w+)\b")


def fortran_files(root, folder):
    for d, _, names in os.walk(os.path.join(root, folder)):
        for n in sorted(names):
            if n.lower().endswith((".f90", ".f")):
                yield os.path.join(d, n)


def modules_in(root, folder):
    found = set()
    for p in fortran_files(root, folder):
        with open(p, errors="replace") as f:
            for line in f:
                m = MODULE.match(line.split("!")[0])
                if m and m.group(1).lower() not in ("procedure",):
                    found.add(m.group(1).lower())
    return found


def uses_in(path):
    with open(path, errors="replace") as f:
        for no, line in enumerate(f, 1):
            m = USE.match(line.split("!")[0])
            if m:
                yield no, m.group(1).lower()


def violations(root, allow=ALLOW):
    root = os.path.abspath(root)
    accelerate = modules_in(root, "Libraries/accelerate")
    linalg = modules_in(root, "Libraries/linalg")
    not_analysis = (accelerate | modules_in(root, "Libraries/parallel") | modules_in(root, "Prog")) - ANALYSIS_ALLOW
    rules = [("Libraries/linalg", accelerate, "accelerate"), ("Analysis", not_analysis, "parallel, accelerate or the simulation"),
             ("Libraries/common", accelerate | linalg, "linalg or accelerate")]
    out = []
    for folder, forbidden, what in rules:
        for p in fortran_files(root, folder):
            rel = os.path.relpath(p, root)
            if rel in allow:
                continue
            for no, mod in uses_in(p):
                if mod in forbidden:
                    out.append("%s:%d: uses %s, a module of %s (direction: common <- linalg <- accelerate)"
                               % (rel, no, mod, what))
    for p in fortran_files(root, "Libraries/linalg"):
        with open(p, errors="replace") as f:
            for no, line in enumerate(f, 1):
                if GPU_SWITCH.match(line):
                    out.append("%s:%d: GPU switch in linalg (device variants belong to accelerate/backends/)"
                               % (os.path.relpath(p, root), no))
    lib = os.path.join(root, "Libraries")
    for d, _, names in os.walk(lib):
        rel_d = os.path.relpath(d, root)
        if rel_d.startswith("Libraries/accelerate/backends/") or (rel_d + "/").startswith("Libraries/HDF5/"):
            continue
        for n in sorted(names):
            if n.lower().endswith(VENDOR_EXT) and os.path.join(rel_d, n) not in POSIX_SOURCES:
                out.append("%s: vendor source outside Libraries/accelerate/backends/<technology>/"
                           % os.path.join(rel_d, n))
    return out


if __name__ == "__main__":
    bad = violations(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", ".."))
    for b in bad:
        print(b)
    sys.exit(1 if bad else 0)
