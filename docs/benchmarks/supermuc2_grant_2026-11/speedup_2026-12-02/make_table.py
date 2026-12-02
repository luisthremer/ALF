#!/usr/bin/env python3
"""table.md: GPU node (build ede8f1fa, speed-ups P2.11 + P2.13) against the CPU node and against the earlier GPU build 9ed9918c.
CPU and old-GPU values: cpu_reference_sng2_results.csv (SuperMUC-NG Phase 2, 2026-12-01); new GPU: results_gpu_ede8f1fa.csv. Node throughput, sweeps/h."""
import csv, re, sys
ref = list(csv.DictReader(open("cpu_reference_sng2_results.csv")))
new = list(csv.DictReader(open("results_gpu_ede8f1fa.csv")))
def key(r):
    m = re.match(r"(kondo|tv|hub)_lt(\d)", r["tag"]); return (m.group(1), int(m.group(2)), int(r["L"])) if m else None
cpu, old = {}, {}
for r in ref:
    k = key(r)
    if not k: continue
    thr = float(r["throughput_node_h"]); d = cpu if r["side"] == "cpu" else old
    if k not in d or thr > d[k][0]: d[k] = (thr, r["tag"])
nw = {key(r): float(r["throughput_node_h"]) for r in new if key(r)}
out = ["| Model | Ltau | L | CPU node [sweeps/h] | old GPU 9ed9918c [sweeps/h] | new GPU ede8f1fa [sweeps/h] | speedup old | speedup new | new/old |", "|---|---|---|---|---|---|---|---|---|"]
for m, nm in (("kondo", "Kondo"), ("tv", "t-V")):
    for lt in (0, 1):
        for L in sorted({k[2] for k in nw if k[0] == m and k[1] == lt} | {k[2] for k in old if k[0] == m and k[1] == lt}):
            k = (m, lt, L); c = cpu.get(k); o = old.get(k); n = nw.get(k)
            f = lambda x: f"{x:.0f}" if x else "not measured"
            sp = lambda a: f"{a/c[0]:.2f}" if (a and c) else "-"
            ratio = f"{n/o[0]:.1f}" if (n and o) else "-"
            out.append(f"| {nm} | {lt} | {L} | {f(c[0]) if c else 'not measured'} | {f(o[0]) if o else 'not measured'} | {f(n)} | {sp(o[0]) if o else '-'} | {sp(n)} | {ratio} |")
open("table.md", "w").write("\n".join(out) + "\n"); print("\n".join(out))
