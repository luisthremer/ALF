#!/usr/bin/env python3
"""Device intervals of the probe from a rocprofv3 kernel trace: kernel_overlap.py <kernel_trace.csv> <layout> ...
One block of kernels per run, cut at the 'reset' kernel; the warm-up round is dropped. Layouts in command order, one repeat."""
import csv, sys, collections
rows = sorted(((int(r["Start_Timestamp"]), int(r["End_Timestamp"]), r["Queue_Id"], r["Kernel_Name"])
               for r in csv.DictReader(open(sys.argv[1]))), key=lambda r: r[0])
lay = sys.argv[2:]; runs = []
for r in rows:
    if "reset" in r[3]: runs.append([])
    elif runs: runs[-1].append(r)
n = len(lay); timed = runs[n:2*n]          # order of repeat 1 is rotated by one
print("layout kernels queues  span_ms  busy_ms  sum_ms  overlap_ms  overlap/busy  idle/span  mean_kernel_us by region line")
for m, run in enumerate(timed):
    name = lay[(m + 1) % n]
    ev = sorted([(a, 1) for a, b, *_ in run] + [(b, -1) for a, b, *_ in run])
    act = 0; busy = over = 0; last = ev[0][0]
    for t, d in ev:
        if act >= 1: busy += t - last
        if act >= 2: over += t - last
        act += d; last = t
    span = max(r[1] for r in run) - run[0][0]; tot = sum(b - a for a, b, *_ in run)
    k = collections.defaultdict(list)
    for a, b, q, nm in run: k[nm.rsplit("_l", 1)[1]].append(b - a)
    print(f"{name:6} {len(run):6} {len({r[2] for r in run}):4} {span/1e6:9.2f} {busy/1e6:8.2f} {tot/1e6:8.2f} {over/1e6:9.2f}"
          f" {over/busy:10.2f} {1-busy/span:10.2f}   " + " ".join(f"l{l}:{sum(v)/len(v)/1e3:.1f}" for l, v in sorted(k.items(), key=lambda x: int(x[0]))))
