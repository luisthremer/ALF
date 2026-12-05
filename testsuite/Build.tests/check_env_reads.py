#!/usr/bin/env python3
"""No environment variable is read outside the config part of the accelerate layer (ticket luisthremer/ALF#18, ADR 0004,
design principle 21).

Every run-time switch lives in the parameters file, the acceleration file or the debug namelist; only
Libraries/accelerate/config/ may look at the environment (to refuse a variable that moved). Scanned: the program sources
(Prog, Libraries, Analysis, HDF5 and the top-level helper sources); a read is get_environment_variable, getenv /
secure_getenv, Python os.environ / os.getenv. Not scanned: build-time variables of configure.sh and the Makefiles, the
testsuite, scripts and documentation.
Listed exception (EXCEPTIONS): OMP_NUM_THREADS, the OpenMP runtime's own variable, read by the thread check that the
Analysis programs share (they may not use the accelerate layer, ticket #6).
Usage: check_env_reads.py [repo-root]. Prints the reads and exits 1 if there is one.
"""
import os
import re
import sys

CONFIG = "Libraries/accelerate/config/"
# file -> the only variable it may read
EXCEPTIONS = {"Libraries/parallel/check_omp_num_threads_mod.F90": "OMP_NUM_THREADS"}
FOLDERS = ("Prog", "Libraries", "Analysis", "HDF5")
FORTRAN = (".f90", ".f")
C_LIKE = (".c", ".cc", ".cpp", ".cu", ".h", ".hpp", ".hip")
SOURCE = FORTRAN + C_LIKE + (".py",)
READ = re.compile(r"\b(get_environment_variable|secure_getenv|getenv)\b|\bos\s*\.\s*(environ|getenv)\b", re.I)
NAME = re.compile(r"""['"](\w+)['"]""")


def strip_comment(line, path):
    """The code part of a line: Fortran ! comments, C++ // comments, Python # comments (string-aware)."""
    low = path.lower()
    mark = "!" if low.endswith(FORTRAN) else "#" if low.endswith(".py") else "//"
    out, quote, i = [], None, 0
    while i < len(line):
        c = line[i]
        if quote:
            if c == quote:
                quote = None
        elif c in "'\"":
            quote = c
        elif line.startswith(mark, i):
            break
        out.append(c)
        i += 1
    return "".join(out)


def source_files(root):
    for n in sorted(os.listdir(root)):
        if n.lower().endswith(SOURCE) and os.path.isfile(os.path.join(root, n)):
            yield n
    for folder in FOLDERS:
        for d, _, names in os.walk(os.path.join(root, folder)):
            for n in sorted(names):
                if n.lower().endswith(SOURCE):
                    yield os.path.relpath(os.path.join(d, n), root)


def reads(root):
    """['file:line: text'] of every environment read outside the config folder (and the listed exception)."""
    found = []
    for rel in source_files(root):
        rel = rel.replace(os.sep, "/")
        if rel.startswith(CONFIG):
            continue
        in_block = False
        with open(os.path.join(root, rel), errors="replace") as f:
            for no, line in enumerate(f, 1):
                if rel.lower().endswith(C_LIKE):        # /* ... */ comments, whole or partial lines
                    if in_block:
                        if "*/" not in line:
                            continue
                        line = line.split("*/", 1)[1]
                        in_block = False
                    line = re.sub(r"/\*.*?\*/", " ", line)
                    if "/*" in line:
                        line = line.split("/*", 1)[0]
                        in_block = True
                code = strip_comment(line, rel)
                if READ.search(code):
                    if EXCEPTIONS.get(rel) and NAME.findall(code) == [EXCEPTIONS[rel]]:
                        continue
                    found.append("%s:%d: environment read outside %s: %s" % (rel, no, CONFIG, code.strip()))
    return found


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    found = reads(os.path.abspath(root))
    for line in found:
        print(line)
    sys.exit(1 if found else 0)


if __name__ == "__main__":
    main()
