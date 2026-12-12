#!/usr/bin/env python3
"""Vendor-specific code stays in the backends (ticket luisthremer/ALF#30, spec #2 stories 32 and 35, design principles 7
and 14, ADR 0002 and 0007).

Scanned: Prog/ and Libraries/accelerate/ without backends/
(Fortran, C, C++, CUDA, HIP sources). Code only: comments are skipped, string literals are scanned.
Findings, counted per file and kind:
  word <w>     a vendor, machine, vendor library or vendor compiler name as a word or a part of an identifier
               (nvidia, amd, intel, cuda, hip, sycl, onemkl, rocm, helma, supermuc, a30, mi210, ...);
  switch <m>   a preprocessor test of a technology or compiler macro (ALF_LA_*, __PGI, __NVCOMPILER, __INTEL*, ...);
  switch ALF_GPU  a preprocessor test of ALF_GPU in Prog outside the device-variant modules (DEVICE_MODULES);
  module <m>   a use of a module of a vendor backend (Libraries/accelerate/backends/{cuda,hip,sycl_onemkl}; not
               accel_backend_mod, the interface every backend implements).
A line counts once per kind.
The machine files (Scripts_and_Parameters_files/Accel_<machine>) and the backends are not scanned.

ALLOW is the ratchet: (path, kind, count, owner). A file may have at most `count` findings of that kind; a count that
is now too high must be lowered (reported too), an entry that matches nothing is reported. The list may only shrink:
luisthremer/ALF#2 is done when it is empty or each entry left has an accepted reason.
Usage: check_vendor_names.py [repo-root]. Prints the findings and exits 1 if there is one.
"""
import collections
import os
import re
import sys

FOLDERS = ("Prog", "Libraries/accelerate")
SKIP_FOLDER = "Libraries/accelerate/backends/"
# Generated at build time from the branch name (git.h, git_status.h, .gitignore): not source, a branch name may hold a vendor word
GENERATED = ("Prog/git.h", "Prog/git_status.h")
VENDOR_BACKENDS = ("cuda", "hip", "sycl_onemkl")
SUFFIX = (".f90", ".f", ".c", ".cpp", ".h", ".hpp", ".cu", ".cuh", ".hip")

# Device-variant modules (the code of the variants on_device = .true. and the program variant device_path_mod): the
# only files of Prog that may test ALF_GPU (ADR 0007).
DEVICE_MODULES = {
    "Prog/montecarlo/device_path_mod.F90",
    "Prog/montecarlo/gpu_state_mod.F90",
    "Prog/debug/gpu_uprof_mod.F90",
    "Prog/montecarlo/propagation/gpu_wrap_mod.F90",
    "Prog/montecarlo/update/local/gpu_update_mod.F90",
    "Prog/montecarlo/update/local/gpu_lowrank_mod.F90",
    "Prog/montecarlo/update/local/gpu_vxblock_mod.F90",
    "Prog/montecarlo/stabilisation/householder_qr/gpu_stab_mod.F90",
    "Prog/montecarlo/stabilisation/householder_qr/householder_qr_device_mod.F90",
    "Prog/observables/gpu_measure_mod.F90",
    "Prog/montecarlo/time_displaced/gpu_tau_mod.F90",
    "Prog/montecarlo/update/continuous/gpu_langevin_mod.F90",
}

# vendors, their libraries and compilers, machines (lower case; matched against the parts of a word split at "_")
WORDS = ("nvidia", "amd", "amdgcn", "intel", "cuda", "cublas", "cusolver", "hip", "hipblas", "hipsolver", "rocm",
         "rocblas", "rocsolver", "sycl", "onemkl", "mkl", "dpcpp", "pgi", "nvhpc", "nvfortran", "ifx", "ifort", "icpx",
         "aomp", "helma", "supermuc", "lrz", "a30", "a100", "h100", "mi210", "mi250", "pvc", "melmac", "nividia")
WORD = re.compile(r"[A-Za-z0-9_]+")
SWITCH_LINE = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif)\b(.*)")
MACRO = re.compile(r"\b(ALF_LA_\w+|ALF_HIP\w*|ALF_CUDA\w*|ALF_SYCL\w*|ALF_ONEMKL\w*|__PGI\w*|__NVCOMPILER\w*|__INTEL\w*|"
                   r"__GFORTRAN__|_OPENACC|__CUDACC__|__HIP\w*|__SYCL\w*|ALF_GPU)\b")
USE = re.compile(r"^\s*use\s*(?:,\s*\w+\s*)?(?:::)?\s*(\w+)", re.I)

# (path, kind, count, owner): each entry is a step of luisthremer/ALF#35 "Device kernels into the backends" unless the
# entry says otherwise.
NEW = "luisthremer/ALF#35"
PGI = ("compiler work-around: nvfortran rejects ALLOCATE of PROTECTED module arrays in submodules (seen with "
       "nvfortran 26.11, commit 06544936)")
ALLOW = [
    # compiler work-arounds of the host code (not vendor code of a device path); accepted on luisthremer/ALF#35
    ("Prog/model/Hamiltonian_main_mod.F90", "switch __PGI", 1, PGI),
    ("Prog/model/Hamiltonian_main_mod.F90", "switch __NVCOMPILER", 1, PGI),
    ("Prog/montecarlo/stabilisation/udv_state_mod.F90", "switch __INTEL_COMPILER_BUILD_DATE", 1,
     "compiler work-around: ifort 19.3-19.5 break ASSIGNMENT(=) of UDV_State unless it is IMPURE ELEMENTAL "
     "(build dates 20190206, 20190416, 20190815)"),
]
ALLOW += [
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
                rel = os.path.relpath(os.path.join(d, n), root).replace(os.sep, "/")
                if rel.startswith(SKIP_FOLDER) or rel in GENERATED:
                    continue
                if n.lower().endswith(SUFFIX):
                    yield rel


def backend_modules(root):
    mods = set()
    for b in VENDOR_BACKENDS:
        d = os.path.join(root, SKIP_FOLDER, b)
        for n in sorted(os.listdir(d)) if os.path.isdir(d) else []:
            if n.lower().endswith((".f90", ".f")):
                with open(os.path.join(d, n), errors="replace") as f:
                    for line in f:
                        m = re.match(r"^\s*module\s+(\w+)\s*$", line, re.I)
                        if m:
                            mods.add(m.group(1).lower())
    return mods - {"accel_backend_mod"}          # the one interface every backend implements (accelerate_mod uses it)


def line_kinds(rel, line, code, mods):
    out = []
    m = SWITCH_LINE.match(line)
    if m:
        for macro in MACRO.findall(m.group(2)):
            if macro == "ALF_GPU":
                if rel.startswith("Prog/") and rel not in DEVICE_MODULES:   # Libraries adapters may test it (ADR 0007)
                    out.append("switch ALF_GPU")
            else:
                out.append("switch " + macro)
        return out
    words = set()
    for w in WORD.findall(code):
        for part in w.lower().split("_"):
            if part in WORDS:
                words.add(part)
    out += ["word " + w for w in sorted(words)]
    u = USE.match(code)
    if u and u.group(1).lower() in mods:
        out.append("module " + u.group(1).lower())
    return out


def counts(root):
    mods = backend_modules(root)
    found = collections.OrderedDict()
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
            code = line if SWITCH_LINE.match(line) else strip_comment(line, fortran)
            for kind in sorted(set(line_kinds(rel, line, code, mods))):
                found.setdefault((rel, kind), []).append("%s:%d: %s: %s" % (rel, no, kind, line.strip()))
    return found


def findings(root, allow=None):
    allow = ALLOW if allow is None else allow
    found = counts(root)
    limit = {(p, k): (n, o) for p, k, n, o in allow}
    out = []
    for key, hits in found.items():
        if key not in limit:
            out += hits
        elif len(hits) > limit[key][0]:
            out += ["%s (allowed %d by %s)" % (h, limit[key][0], limit[key][1]) for h in hits]
    for (p, k), (n, o) in limit.items():
        have = len(found.get((p, k), []))
        if have < n:
            out.append("%s: allow-list entry '%s' allows %d, found %d: lower it (%s)" % (p, k, n, have, o))
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    root = os.path.abspath(args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    if "--print-allow" in sys.argv:
        for (p, k), hits in counts(root).items():
            print('    ("%s", "%s", %d, NEW),' % (p, k, len(hits)))
        return
    found = findings(root)
    for line in found:
        print(line)
    sys.exit(1 if found else 0)


if __name__ == "__main__":
    main()
