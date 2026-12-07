#!/usr/bin/env python3
"""slot_a30.py logs/slots.log : A30 steady slot shares from the two UPROF runs (m and 3m sweeps) of every cell, as slot_table.py
of the Max harness (difference of the totals over the difference of the sweeps; every slot exclusive, the sum is the timed sweep)."""
import re, sys, collections
P = re.compile(r"GPU (slot|update) timer:\s*(.*?)\s+total s\s+(\S+) calls (\d+)")
runs = collections.defaultdict(list); cur = None
for l in open(sys.argv[1]):
    m = re.match(r"== (\S+) ltau (\d) slots n (\d+)", l)
    if m: cur = (m.group(1), int(m.group(2)), int(m.group(3))); continue
    m = re.match(r"run dir (\S+)", l)
    if m and cur: runs[cur[:2]].append((cur[2], m.group(1)))
def parse(d): return {(m.group(1), m.group(2).strip()): float(m.group(3)) for l in open(d + "/info") for m in [P.search(l)] if m}
G = {"wrap+update": ["wrap+update (Wrap_slice, excl.)"], "stab": ["stab_begin", "stab B-propagation (excl. decompose)", "stab decompose",
     "stab exchange", "stab CGR", "stabilise other (guard, phase)"], "prop": ["stab B-propagation (excl. decompose)"], "dec": ["stab decompose"],
     "cgr": ["stab CGR"], "measure": ["walker_sync_g", "measure (excl. sync)"], "tau": ["tau_m pass (all inside)", "tau_p pass (all inside)"]}
TP = ["tau hopping (mmthr/l)", "tau op segments Vslice", "tau CGR2_2 (dev_cgr22)"]
print("| cell | Ltau | s/sweep (timed) | wrap+update | stab (B-propagation / decompose / CGR) | measure | tau pass (hopping / op segments / CGR2_2) | rest |")
print("|---|---|---|---|---|---|---|---|")
for k, v in runs.items():
    if len(v) < 2: continue
    (nA, dA), (nB, dB) = sorted(v)[:2]; a, b = parse(dA), parse(dB)
    d = {n: (b.get(("slot", n), 0) - a.get(("slot", n), 0)) / (nB - nA) for (t, n) in b if t == "slot"}
    u = {n: (b.get(("update", n), 0) - a.get(("update", n), 0)) / (nB - nA) for (t, n) in b if t == "update"}
    sps = sum(d.values()); g = {x: sum(d.get(n, 0) for n in G[x]) for x in G}
    pc = lambda x: "%.0f %%" % (100 * x / sps)
    tau = "-" if g["tau"] <= 0 else "%s (%s)" % (pc(g["tau"]), " / ".join("%.0f" % (100 * u.get(n, 0) / g["tau"]) for n in TP))
    rest = sps - g["wrap+update"] - g["stab"] - g["measure"] - g["tau"]
    print("| %s | %d | %.3f | %s | %s (%s / %s / %s) | %s | %s | %s |" % (k[0], k[1], sps, pc(g["wrap+update"]), pc(g["stab"]), pc(g["prop"]),
          pc(g["dec"]), pc(g["cgr"]), pc(g["measure"]), tau, pc(rest)))
