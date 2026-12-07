#!/usr/bin/env python3
"""summarize.py RESULTS.jsonl [...] : table per (cell, layout, tag without _rN): reps, median s/sweep of one process, spread (max-min)/median,
tile-s per walker-sweep, acceptance, Precision Green max, nodes, jobs. Slot tables of UPROF runs: summarize.py --slots RESULTS.jsonl"""
import sys, json, re, statistics as st, collections
slots = "--slots" in sys.argv; files = [a for a in sys.argv[1:] if not a.startswith("--")]
rs = [json.loads(l) for f in files for l in open(f) if l.strip()]
if slots:
    for r in rs:
        if not any(q["slots"] for q in r["procs"]): continue
        q = r["procs"][0]; n = r["nbin"] * r["nsweep"]
        print("##", r["cell"], r["layout"], r["tag"], "job", r["job"], "node", r["node"], "tile", r["tile"], "sweeps", n, "s/sweep(steady, same run)", q["s_per_sweep"])
        tot = 0
        for l in q["slots"]:
            m = re.match(r"GPU (slot|update) timer:\s*(.*?)\s+total s\s+(\S+) calls (\d+) us/call\s+(\S+)", l)
            if m:
                kind, name, t, c, u = m.groups(); ps = float(t) / n
                if kind == "slot" and not name.startswith("sweep total"): tot += ps
                print("  %-6s %-40s %9.4f s/sweep  %8s calls  %10s us/call" % (kind, name, ps, c, u))
        if q["s_per_sweep"]: print("  slot sum %.4f s/sweep, unaccounted %.4f (%.1f %%)" % (tot, q["s_per_sweep"] - tot, 100 * (q["s_per_sweep"] - tot) / q["s_per_sweep"]))
    sys.exit()
g = collections.defaultdict(list)
for r in rs:
    key = (r["cell"], r["layout"], re.sub(r"_r\d+$", "", r["tag"]))
    g[key].append(r)
print("%-9s %-5s %-16s %3s %9s %7s %9s %7s %9s %s" % ("cell", "lay", "tag", "n", "s/sw med", "spread", "tile-s/ws", "acc", "PGmax", "node/job"))
for k, v in sorted(g.items()):
    xs = [q["s_per_sweep"] for r in v for q in r["procs"] if q["s_per_sweep"] and q["rc"] == 0]
    if not xs: print("%-9s %-5s %-16s  no result (rc %s)" % (*k, [q["rc"] for r in v for q in r["procs"]])); continue
    m = st.median(xs); W = int(k[1].split("x")[0])
    pg = max(q["prec_green_max"] or 0 for r in v for q in r["procs"]); acc = st.median([q["acc"] for r in v for q in r["procs"] if q["acc"]])
    print("%-9s %-5s %-16s %3d %9.4f %6.1f%% %9.4f %7.4f %9.2e %s" % (*k, len(xs), m, 100 * (max(xs) - min(xs)) / m, m / W, acc, pg,
          ",".join(sorted({r["node"] + "/" + r["job"] for r in v}))))
