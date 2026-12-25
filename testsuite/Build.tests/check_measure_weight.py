#!/usr/bin/env python3
"""The weight, the sign and the count of a measurement have one home (ADR 0018 clause 3, luisthremer/ALF#458).

Obs_weights and Obs_count_sign (Prog/observables/observables_mod.F90, for models through Predefined_Obs) hold the rule.
A model that writes the formula again can drift from it without any test noticing.
Findings in the code (comments skipped, continuation lines joined) of every Fortran file under Prog/Hamiltonians/:
  weight  Real(Phase ...): the ratio Phase/Re(Phase) or the sign Re(Phase)/|Re(Phase)| computed in the model;
  count   an assignment to %Ave_sign: a measurement counted by hand.
SKIP holds the template: it still has the formula (luisthremer/ALF#458, a later package); an entry that has no finding
any more is reported, so that it is removed.
Usage: check_measure_weight.py [repo-root]. Prints the findings and exits 1 if there is one.
"""
import os
import re
import sys

FOLDER = "Prog/Hamiltonians"
SKIP = ("Hamiltonian_##NAME##_smod.F90",)
RULES = (
    (re.compile(r"\breal\s*\(\s*phase\b", re.I), "weight", "Call Obs_weights(Phase, Mc_step_weight, ZP, ZS)"),
    (re.compile(r"%\s*ave_sign\s*=(?!=)", re.I), "count", "Call Obs_count_sign(<observables>, ZS [, NT])"),
)


def statements(text):
    """(first line number, statement) without comments, continuation lines joined. Strings with '!' are not expected."""
    start, held = 0, ""
    for ln, line in enumerate(text.split("\n"), 1):
        code = line.split("!", 1)[0].strip()
        if not code:
            continue
        if held:
            code = code.lstrip("&").lstrip()
        else:
            start = ln
        if code.endswith("&"):
            held += code[:-1]
            continue
        yield start, held + code
        held = ""
    if held:
        yield start, held


def findings(root):
    out = []
    folder = os.path.join(root, FOLDER)
    for name in sorted(os.listdir(folder)):
        if not name.lower().endswith(".f90"):
            continue
        with open(os.path.join(folder, name), errors="replace") as f:
            found = [(ln, kind, use) for ln, code in statements(f.read()) for rx, kind, use in RULES if rx.search(code)]
        if name in SKIP:
            if not found:
                out.append("%s/%s: no finding any more, remove it from SKIP" % (FOLDER, name))
            continue
        out += ["%s/%s:%d: %s of a measurement written in the model; use '%s'" % (FOLDER, name, ln, kind, use)
                for ln, kind, use in found]
    return out


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    r = findings(os.path.abspath(root))
    for x in r:
        print(x)
    sys.exit(1 if r else 0)
