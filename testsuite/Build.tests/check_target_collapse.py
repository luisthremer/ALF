#!/usr/bin/env python3
"""collapse only on a combined target construct (ticket luisthremer/ALF#110, KNOWN_ISSUES QCF3).

ifx (2025.0.4 and 2025.3.0, on the Max 1550 and in the host fallback, with 1 thread too) runs a worksharing loop with
`collapse(2)` that is nested inside a target region wrongly when its bounds depend on a variable that changes inside the
region: `do j` in a `target parallel` region with `!$omp do collapse(2)` over `q = j, 4; p = j, 4` does 5-j iterations
instead of (5-j)**2; a `!$omp parallel do collapse(2)` inside `target teams distribute` with bounds from the distribute
index does none. That made the blocked device Cholesky dev_potrf of production-QCF-pinning-cholqr3 wrong; its single/do
barriers are kept (the earlier diagnosis of QCF3). The combined form (`!$omp target teams distribute parallel do
collapse(2)`, bounds from host values) is correct.
Rule: in a file with a target compute construct, a collapse clause stands only on a directive that begins with `target`.
Usage: check_target_collapse.py [repo-root]. Prints the findings and exits 1 if there is one.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_target_reduction import directives, fortran_files  # noqa: E402

COMPUTE_TARGET = re.compile(r"target\b(?!\s+(update|enter|exit|data)\b)", re.I)
COLLAPSE = re.compile(r"\bcollapse\s*\(", re.I)


def findings(root):
    out = []
    for rel in fortran_files(root):
        with open(os.path.join(root, rel), errors="replace") as f:
            dirs = list(directives(f.read().split("\n")))
        if not any(COMPUTE_TARGET.match(t) for _, t in dirs):
            continue
        for ln, text in dirs:
            if COLLAPSE.search(text) and not COMPUTE_TARGET.match(text):
                out.append("%s:%d: collapse on a construct nested in a target region; use a combined "
                           "'target ... collapse' kernel or drop collapse (KNOWN_ISSUES QCF3)" % (rel, ln))
    return out


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    r = findings(os.path.abspath(root))
    for x in r:
        print(x)
    sys.exit(1 if r else 0)
