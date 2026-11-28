#!/usr/bin/env python3
"""P2.4 step 3: applies the e2e tolerance rule (testsuite/GPU.tests/gpu_e2e.py, tolerance_rule) to the 396 cells of tol/tol_*.tsv
(data: fork/rd/sim-campaign 828c3cbd) and lists the cells above it.  Run from this folder: python3 tol_rule_check.py > tol/rule_check.txt"""
import csv, glob, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "testsuite", "GPU.tests"))
from gpu_e2e import tolerance_rule
cells = []
for f in sorted(glob.glob("tol/tol_*.tsv")):
    if "_files" in f or "refused" in f:
        continue
    for r in csv.DictReader(open(f), delimiter="\t"):
        try:
            g, n = float(r["gpu_cpu_diff"]), float(r["null_nwrap"])
        except ValueError:
            continue
        m = re.search(r"PG gpu (\S+) cpu (\S+)", r[list(r)[-1]])
        cells.append(dict(machine=r["machine"], model=r["model"], scheme=r["scheme"], L=int(r["L"]), cls=r["class"], diff=g, null=n,
                          pg=float(m.group(2)) if m else 0.0))
bad = []
for c in cells:
    c["tol"] = tolerance_rule(c["pg"], c["null"])
    c["ratio"] = c["diff"] / c["tol"]
    if c["diff"] > c["tol"]:
        bad.append(c)
print("rule: tol = max(1e-11, 100 x PG_mean(CPU), 30 x null)    cells %d, above tol %d, worst diff/tol %.2f" %
      (len(cells), len(bad), max(c["ratio"] for c in cells)))
print("%-12s %-8s %-6s %3s %-5s %10s %10s %10s %9s %10s" % ("machine", "model", "scheme", "L", "class", "gpu-cpu", "null", "tol", "diff/tol", "diff/null"))
for c in sorted(bad, key=lambda c: (c["machine"], c["model"], c["L"], c["cls"], c["scheme"])):
    print("%-12s %-8s %-6s %3d %-5s %10.2e %10.2e %10.2e %9.2f %10.1f" % (c["machine"], c["model"], c["scheme"], c["L"], c["cls"], c["diff"],
                                                                         c["null"], c["tol"], c["ratio"], c["diff"] / c["null"]))
print("\nG9 groups (scheme-independent): machine model L class: sizes, worst diff/tol, diff/null range")
groups = {}
for c in bad:
    groups.setdefault((c["machine"], c["model"], c["L"], c["cls"]), []).append(c)
for k, v in sorted(groups.items()):
    print("%s %s L%d %s: %d schemes, diff %.1e, worst diff/tol %.2f, diff/null %.0f" % (k + (len(v), max(c["diff"] for c in v),
                                                                                         max(c["ratio"] for c in v), max(c["diff"] / c["null"] for c in v))))
