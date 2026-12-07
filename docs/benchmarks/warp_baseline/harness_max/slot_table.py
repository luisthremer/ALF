#!/usr/bin/env python3
"""slot_table.py RESULTS.jsonl : steady slot shares per (cell, Ltau) from the two UPROF runs slotA_lt<k> / slotB_lt<k>
(difference of the totals over the difference of the sweeps; warm-up cancels). Groups: wrap+update; stab = stab_begin +
B-propagation + decompose + exchange + CGR + other; measure = walker_sync_g + measure; tau = tau_m + tau_p pass; rest = the exclusive
remainder of "sweep total" (loop control between the slots). The timed sweep is the sum of all slots. Tau parts (update timers inside the tau pass) as % of the tau pass."""
import sys, json, re, collections
rs = [json.loads(l) for l in open(sys.argv[1])]
by = collections.defaultdict(dict)
for r in rs:
    m = re.match(r"slot([AB])_lt(\d)", r["tag"])
    if m: by[(r["cell"], int(m.group(2)))][m.group(1)] = r
P = re.compile(r"GPU (slot|update) timer:\s*(.*?)\s+total s\s+(\S+) calls (\d+)")
def parse(r): return {(m.group(1), m.group(2).strip()): float(m.group(3)) for l in r["procs"][0]["slots"] for m in [P.match(l)] if m}
G = {"wrap+update": ["wrap+update (Wrap_slice, excl.)"], "stab": ["stab_begin", "stab B-propagation (excl. decompose)", "stab decompose",
     "stab exchange", "stab CGR", "stabilise other (guard, phase)"], "prop": ["stab B-propagation (excl. decompose)"], "dec": ["stab decompose"], "cgr": ["stab CGR"],
     "measure": ["walker_sync_g", "measure (excl. sync)"], "tau": ["tau_m pass (all inside)", "tau_p pass (all inside)"]}
TP = ["tau hopping (mmthr/l)", "tau op segments Vslice", "tau CGR2_2 (dev_cgr22)"]
order = ["hub", "pv", "tv", "kondo", "sp", "z2", "lrc"]
def key(k): m, L = k[0].rsplit("_", 1); return (order.index(m), int(L), k[1])
print("| cell | Ltau | s/sweep (timed) | wrap+update | stab (B-propagation / decompose / CGR) | measure | tau pass (hopping / op segments / CGR2_2) | rest |")
print("|---|---|---|---|---|---|---|---|")
for k in sorted(by, key=key):
    if len(by[k]) < 2: continue
    A, B = by[k]["A"], by[k]["B"]; nA, nB = A["nbin"] * A["nsweep"], B["nbin"] * B["nsweep"]
    a, b = parse(A), parse(B)
    d = {n: (b.get(("slot", n), 0) - a.get(("slot", n), 0)) / (nB - nA) for (t, n) in b if t == "slot"}
    u = {n: (b.get(("update", n), 0) - a.get(("update", n), 0)) / (nB - nA) for (t, n) in b if t == "update"}
    sps = sum(d.values())   # every slot is exclusive (sweep total keeps only its own rest), so the sum is the timed sweep
    g = {x: sum(d.get(n, 0) for n in G[x]) for x in G}
    tot = g["wrap+update"] + g["stab"] + g["measure"] + g["tau"]
    pc = lambda x: "%.0f %%" % (100 * x / sps)
    tau = "-"
    if g["tau"] > 0:
        tau = "%s (%s)" % (pc(g["tau"]), " / ".join("%.0f" % (100 * u.get(n, 0) / g["tau"]) for n in TP))
    print("| %s | %d | %.3f | %s | %s (%s / %s / %s) | %s | %s | %s |" % (k[0], k[1], sps, pc(g["wrap+update"]), pc(g["stab"]), pc(g["prop"]), pc(g["dec"]), pc(g["cgr"]),
          pc(g["measure"]), tau, pc(sps - tot)))
