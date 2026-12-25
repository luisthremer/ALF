#!/usr/bin/env python3
"""The rules of a local update stand in one file, Libraries/common/vertex_rules.inc (luisthremer/ALF#407, ADR 0018).

Scanned: Prog/ and Libraries/ (Fortran, C, C++, CUDA, HIP sources, includes), comments skipped, one source line at a time.
Reported, per line and kind:
  decision   an acceptance comparison: `weight > x`, or `x > draw`, `x > ranf...`, `x > comparison`;
  weight     the acceptance weight |Re(phase R)/Re(phase)|, with real() or dble() and any names (without the modulus it is the
             force of a Langevin step);
  phase      the phase after an accepted move, phase * R / sqrt(R conj(R)) or phase * R / abs(R);
  power      any power ** N_SUN, ** dble(N_SUN), ** real(N_SUN...): the total ratio, or the phase of a recomputed determinant.
Not scanned: stabilisation/householder_qr for `phase` (determinant phases), model/predefined_obs for `power` (observables).
The rule file is the only place for them. A copy in a file of FINISHED, whose code calls the rule file, is an error. In the
other files the copies are only listed, until every caller uses the rule file (milestone M5).
Limits: a search for these spellings, not a proof. A decision is found by the names weight, draw, ranf, comparison, the phase by
phase or phs, the power by N_SUN. A copy with other names, another formula (exp, log, a loop) or spread over lines passes.
Usage: check_vertex_rules.py [--strict] [repo-root]. Prints the copies; exit 1 if one is in a file of FINISHED, with
--strict if there is any; otherwise exit 0.
"""
import os
import re
import sys

FOLDERS = ("Prog", "Libraries")
RULE_FILE = "Libraries/common/vertex_rules.inc"
DETERMINANT = "Prog/montecarlo/stabilisation/householder_qr/"
ELSEWHERE = {("phase", DETERMINANT), ("power", "Prog/model/predefined_obs/")}   # (kind, folder): not the rule
FINISHED = ("Prog/montecarlo/update/local/upgrade_mod.F90",)
FORTRAN = (".f90", ".f", ".inc")
SUFFIX = FORTRAN + (".c", ".cpp", ".h", ".hpp", ".cu", ".cuh", ".hip")

KINDS = (
    ("decision", re.compile(r"\bweight\s*(?:>|\.gt\.)|(?:>|\.gt\.)\s*(?:ranf\w*|draw|comparison)\b|"
                            r"(?:<|\.lt\.)\s*weight\b|\b(?:ranf\w*|draw|comparison)\s*(?:<|\.lt\.)", re.I)),
    ("weight", re.compile(r"\babs\s*\(\s*(?:real|dble)\s*\([^/]*\*[^/]*/\s*(?:real|dble)\s*\(|/\s*phs\.x\b", re.I)),
    ("phase", re.compile(r"\bphase\w*\s*\*\s*(\w+)\s*/\s*sqrt\s*\(\s*\1\s*\*\s*conjg\s*\(\s*\1\s*\)|"
                         r"\bphase\w*\s*\*\s*\(?\s*(\w+(?:\(\w+\))?)\s*/\s*abs\s*\(\s*\2\s*\)|"
                         r"\bphs\s*=\s*phs\s*\*.*/", re.I)),
    ("power", re.compile(r"\*\*\s*\(?\s*(?:(?:dble|real)\s*\(\s*)?n_sun\b", re.I)),
)


def code(line, fortran):
    """the line without its comment (a comment sign inside a string ends the line too: no rule stands in a string)"""
    return line.split("!" if fortran else "//")[0]


def copies(root):
    out = []
    for folder in FOLDERS:
        for d, _, names in os.walk(os.path.join(root, folder)):
            for n in names:
                rel = os.path.relpath(os.path.join(d, n), root).replace(os.sep, "/")
                if not n.lower().endswith(SUFFIX) or rel == RULE_FILE or rel.startswith("Libraries/HDF5/"):
                    continue
                with open(os.path.join(root, rel), errors="replace") as f:
                    for no, line in enumerate(f, 1):
                        text = code(line, n.lower().endswith(FORTRAN))
                        out += [(rel, no, kind) for kind, pattern in KINDS
                                if pattern.search(text) and not any(kind == k and rel.startswith(d) for k, d in ELSEWHERE)]
    return sorted(out)


def main(argv):
    strict = "--strict" in argv
    args = [a for a in argv if a != "--strict"]
    root = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    found = copies(os.path.abspath(root))
    for rel, no, kind in found:
        print("%s:%d: %s" % (rel, no, kind))
    print("check_vertex_rules: %d copies of a rule outside %s" % (len(found), RULE_FILE))
    back = [c for c in found if c[0] in FINISHED]
    if back:
        print("check_vertex_rules: %d of them in a file that calls the rule file; use its procedures" % len(back))
    return 1 if back or (strict and found) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
