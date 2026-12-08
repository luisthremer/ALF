#!/usr/bin/env python3
"""slot_diff.py RESULTS.jsonl TAG_A TAG_B : steady-state slot split from two UPROF runs of the same cell with different sweep counts
(slot totals include warm-up; the difference of the totals / difference of sweeps cancels it). Unaccounted = steady s/sweep (bins of the runs) - sum of exclusive slots."""
import sys, json, re, collections
f, ta, tb = sys.argv[1:4]; rs = [json.loads(l) for l in open(f)]
by = collections.defaultdict(dict)
for r in rs:
    if r["tag"] in (ta, tb): by[r["cell"]][r["tag"]] = r
def parse(q):
    d = collections.OrderedDict()
    for l in q["slots"]:
        m = re.match(r"GPU (slot|update) timer:\s*(.*?)\s+total s\s+(\S+) calls (\d+)", l)
        if m: d[(m.group(1), m.group(2).strip())] = (float(m.group(3)), int(m.group(4)))
    return d
out = {}
for c, v in by.items():
    if ta not in v or tb not in v: continue
    A, B = v[ta], v[tb]; nA, nB = A["nbin"] * A["nsweep"], B["nbin"] * B["nsweep"]
    a, b = parse(A["procs"][0]), parse(B["procs"][0])
    sps = (A["procs"][0]["s_per_sweep"] + B["procs"][0]["s_per_sweep"]) / 2
    print("## %s jobs %s node %s sweeps %d vs %d, steady s/sweep %.4f (A %.4f, B %.4f)" % (c, B["job"], B["node"], nA, nB, sps, A["procs"][0]["s_per_sweep"], B["procs"][0]["s_per_sweep"]))
    tot = 0; rows = []
    for k in b:
        if k not in a: continue
        t = (b[k][0] - a[k][0]) / (nB - nA); n = (b[k][1] - a[k][1]) / (nB - nA)
        rows.append((k, t, n))
        if k[0] == "slot" and not k[1].startswith("sweep total"): tot += t
    for (kind, name), t, n in rows:
        print("  %-6s %-40s %9.4f s/sweep %5.1f %%  %9.0f calls/sweep" % (kind, name, t, 100 * t / sps, n))
    print("  exclusive slot sum %.4f s/sweep (%.1f %%), unaccounted %.4f (%.1f %%)" % (tot, 100 * tot / sps, sps - tot, 100 * (sps - tot) / sps))
