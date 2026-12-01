#!/usr/bin/env python3
"""Per setting: s/sweep/chain from data.h5 mtime changes (first change = bin 1, start-up excluded), node throughput for 32 chains,
Precision Green max (worst chain), GPU observables line."""
import sys, os, re, statistics, collections
R, NS = sys.argv[1], int(sys.argv[2])
seen = collections.defaultdict(dict)            # run -> {mtime: first wall time seen}
for line in open(os.path.join(R, "watch.log")):
    t, d, m = line.split()
    seen[os.path.basename(d)].setdefault(m, float(t))
per = collections.defaultdict(list)
for d, m in seen.items():
    ts = sorted(m.values())
    if len(ts) >= 2:
        per[d.split("_t")[0]].append((ts[-1] - ts[0]) / ((len(ts) - 1) * NS))
labs = sorted({d.split("_t")[0] for d in os.listdir(R) if "_t" in d and os.path.isdir(os.path.join(R, d))})
for lab in labs:
    pg, obs = [], ""
    for d in os.listdir(R):
        f = os.path.join(R, d, "info")
        if d.startswith(lab + "_t") and os.path.exists(f):
            L = open(f, errors="replace").read().splitlines()
            for i, l in enumerate(L):
                if "Precision Green" in l:
                    nums = re.findall(r"[-+]?\d\.\d+E[-+]\d+", l + " " + (L[i+1] if i + 1 < len(L) else ""))
                    if len(nums) >= 2: pg.append(float(nums[1]))
                if "GPU observables" in l and not obs: obs = l.strip()[:70]
    p = per.get(lab, [])
    if p:
        s = statistics.mean(p)
        print(f"{lab:7s} s/sweep/chain {s:6.1f} (min {min(p):.1f} max {max(p):.1f}, n={len(p)})  node {32/s:.3f} sweeps/s  PrecGreen max {max(pg) if pg else float('nan'):.1e}  {obs}")
    else:
        print(f"{lab:7s} not enough bins  {obs}")
