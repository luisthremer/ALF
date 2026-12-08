#!/usr/bin/env python3
"""Every directory under testsuite/ has a row in testsuite/AUDIT.md, and every directory the table names exists
(luisthremer/ALF#103). A row names its directory in the first cell as `<path>/` (backticks, trailing slash, relative to
testsuite/); paths elsewhere in the file do not count. Skipped: the build tree testsuite/tests, __pycache__ and hidden
directories.
Usage: check_audit_table.py [ALF root]   (default: the repository of this script); exit 1 on a problem."""
import os
import re
import sys


def problems(root):
    ts = os.path.join(root, "testsuite")
    dirs = set()
    for d, subs, _ in os.walk(ts):
        subs[:] = [s for s in subs if not s.startswith(".") and s != "__pycache__" and not (d == ts and s == "tests")]
        if d != ts:
            dirs.add(os.path.relpath(d, ts).replace(os.sep, "/") + "/")
    with open(os.path.join(ts, "AUDIT.md")) as f:
        named = set(re.findall(r"(?m)^\| *`([\w.+-]+(?:/[\w.+-]+)*/)`", f.read()))
    return (["%s: test directory not in testsuite/AUDIT.md" % d for d in sorted(dirs - named)]
            + ["%s: row in testsuite/AUDIT.md, but no such directory" % d for d in sorted(named - dirs)])


if __name__ == "__main__":
    out = problems(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    for line in out:
        print(line)
    sys.exit(1 if out else 0)
