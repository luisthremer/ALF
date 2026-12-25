#!/usr/bin/env python3
"""Host view of the regions from trace.csv (probe with trace = 1): per layout the share of the run in which both groups
are inside a region, and the mean time of a region by kind (1 product, 2 ratio, 3 gather, 4 rank-1 update, 5 taskwait)."""
import csv, collections
d = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(open("trace.csv")): d[r["layout"]][r["group"]].append((float(r["seconds"]), int(r["edge"]), r["kind"]))
for lay, gs in d.items():
    ev = []; dur = collections.defaultdict(list)
    for g, l in gs.items():
        t0 = None
        for t, e, k in l:
            ev.append((t, 1 if e == 0 else -1))
            if e == 0: t0 = t
            else: dur[k].append(t - t0)
    ev.sort(); act = 0; both = one = 0; last = ev[0][0]
    for t, s in ev:
        both += (t - last)*(act >= 2); one += (t - last)*(act >= 1); act += s; last = t
    print(f"{lay:4} span {1e3*(ev[-1][0]-ev[0][0]):8.2f} ms  in a region {1e3*one:8.2f}  both groups {1e3*both:8.2f} ({both/one:4.0%})  regions/group {len(dur['1'])+len(dur['2'])+len(dur['3'])+len(dur['4']):5d}/{len(gs)}  mean us: "
          + " ".join(f"{k}:{1e6*sum(v)/len(v):.1f}" for k, v in sorted(dur.items())))
