#!/usr/bin/env python3
"""Every declared acceleration setting is read by some code (ticket luisthremer/ALF#15, ADR 0004, design principle 20).

A setting is declared with Accel_declare_slot('<name>', ...), Accel_declare_flag / _number / _real / _text('<name>', ...) or
Accel_declare_int(<slot>, <variant>, '<name>', ...) and read with Accel_get_<type>('<name>'), both in Prog/ or Libraries/ (names case-insensitive). A declared name that no
Accel_get_* reads is a dead setting.
Usage: check_accel_settings.py [repo-root]. Prints the dead settings and exits 1 if there is one.
"""
import os
import re
import sys

LITERAL = re.compile(r"""['"](\w+)['"]""")
DECLARE = re.compile(r"\bAccel_declare_(slot|int|flag|number|real|text)\s*\((.*?)\)", re.I)
READ = re.compile(r"""\bAccel_get_\w+\s*\(\s*['"](\w+)['"]""", re.I)


def statements(path):
    """Fortran statements of a file: comments dropped, continuation lines joined."""
    out, cur = [], ""
    with open(path, errors="replace") as f:
        for line in f:
            code = re.sub(r"""!(?=(?:[^'"]|'[^']*'|"[^"]*")*$).*""", "", line).rstrip()
            code = code.lstrip()
            if code.startswith("&"):
                code = code[1:]
            if code.endswith("&"):
                cur += code[:-1] + " "
                continue
            out.append(cur + code)
            cur = ""
    return out


def dead_settings(root):
    declared, read = {}, set()
    for folder in ("Prog", "Libraries"):
        for d, _, names in os.walk(os.path.join(root, folder)):
            for n in sorted(names):
                if not n.lower().endswith(".f90"):
                    continue
                p = os.path.join(d, n)
                for st in statements(p):
                    for kind, args in DECLARE.findall(st):
                        lits = LITERAL.findall(args)
                        if lits:
                            name = lits[-1] if kind.lower() == "int" else lits[0]     # int: (slot, variant, name, ...)
                            declared.setdefault(name.lower(), (os.path.relpath(p, root), name))
                    read.update(m.lower() for m in READ.findall(st))
    return ["%s: setting %s is declared but read by no Accel_get_*" % where_name
            for key, where_name in sorted(declared.items()) if key not in read]


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    dead = dead_settings(root)
    for line in dead:
        print(line)
    sys.exit(1 if dead else 0)


if __name__ == "__main__":
    main()
