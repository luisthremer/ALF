#!/usr/bin/env python3
"""slotdiff.py RESULTS.jsonl : steady per-sweep slot times of UPROF runs by the difference method
(run with tag slot<v>B minus run slot<v>A, divided by the extra sweeps), for v in off, fast; plus the per-rep timing lines."""
import json, re, sys, statistics as st
rs = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
for r in sorted(rs, key=lambda r: (r["cell"], r["layout"], r["tag"])):
    if "slot" in r["tag"]: continue
    xs = [q["s_per_sweep"] for q in r["procs"]]
    print(r["cell"], r["layout"], r["tag"], "tile", r["tile"], "proc-median s/sweep %.4f" % st.median(xs), "tile-s/ws %.4f" % (st.median(xs) / len(xs)))
S = {}
for r in rs:
    if "slot" not in r["tag"]: continue
    d = {}
    for l in r["procs"][0]["slots"]:
        m = re.match(r"GPU (slot|update) timer:\s*(.*?)\s+total s\s+(\S+) calls (\d+) us/call\s+(\S+)", l)
        if m: d[m.group(2)] = (float(m.group(3)), int(m.group(4)))
    S[(r["cell"], r["tag"])] = (d, r["nbin"] * r["nsweep"])
for c in sorted({k[0] for k in S}):
    for v in ("off", "fast"):
        if (c, "slot" + v + "A") not in S: continue
        a, na = S[(c, "slot" + v + "A")]; b, nb = S[(c, "slot" + v + "B")]
        print("##", c, v, "sweeps", na, nb)
        for k in b:
            if k in a:
                dt = (b[k][0] - a[k][0]) / (nb - na); dc = (b[k][1] - a[k][1]) / (nb - na)
                if abs(dt) > 0.003: print("   %-45s %8.4f s/sweep  calls/sweep %9.1f  us/call %8.2f" % (k, dt, dc, 1e6 * dt / dc if dc else 0))
