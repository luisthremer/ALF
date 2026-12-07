#!/usr/bin/env python3
"""cellstat.py info <info_file>            -> prints: cputime acc precG_max precP_max nsweep wall
   cellstat.py slots <info_file> <nsweep>  -> slot table, seconds per sweep
   cellstat.py med v1 v2 ...              -> median and (max-min)/median"""
import re, sys, statistics as st
def num(s): return float(s.replace("D", "E").replace("d", "e"))
if sys.argv[1] == "info":
    t = open(sys.argv[2]).read()
    cpu = num(re.search(r"CPU Time\s*:\s*(\S+)", t).group(1))
    acc = num(re.search(r"^\s*Acceptance\s*:\s*(\S+)", t, re.M).group(1))
    m = re.search(r"Precision Green\s+Mean, Max :\s*(\S+)\s+(\S+)", t)
    pg = num(m.group(2))
    pp = num(re.search(r"Precision Phase, Max\s*:\s*(\S+)", t).group(1))
    ns = int(re.search(r"^\s*Sweeps\s*:\s*(\d+)", t, re.M).group(1))
    print(cpu, acc, pg, pp, ns)
elif sys.argv[1] == "slots":
    t = open(sys.argv[2]).read(); ns = int(sys.argv[3])
    pat = re.compile(r"GPU (slot|update) timer: (.{24,34}?)\s+total s\s+(\S+)\s+calls\s+(\d+)\s+us/call\s*(\S+)")
    rows = [(k, n.strip(), float(s), int(c), float(u) if '*' not in u else float('nan')) for k, n, s, c, u in pat.findall(t)]
    slots = [r for r in rows if r[0] == "slot"]
    ups = [r for r in rows if r[0] == "update"]
    # exclusive timers: the slot named 'sweep total (Sweep_up/down)' holds the time inside Sweep_up/down that no other slot covers
    # (walker select/release, loop overhead): it is the unaccounted remainder. Total = sum of all exclusive slots.
    tot = sum(r[2] for r in slots) / ns
    rem = sum(r[2] for r in slots if r[1].startswith("sweep total")) / ns
    print("slot (exclusive)                       s/sweep   %sweep   calls/sweep  us/call")
    acc = 0.0
    for k, n, s, c, u in slots:
        if n.startswith("sweep total"): continue
        if n.startswith(("tau_m", "tau_p")): n += " (own, incl. its stab calls)"
        acc += s / ns
        print("%-38s %8.4f %7.1f %12.1f %9.1f" % (n, s / ns, 100 * s / ns / tot, c / ns, u))
    print("%-38s %8.4f %7.1f" % ("unaccounted (inside sweep loops)", rem, 100 * rem / tot))
    print("%-38s %8.4f" % ("sweep total (sum of slots)", tot))
    if ups:
        print("-- inside 'wrap+update' (UPROF phases, nested, device-synced, may overlap each other):")
        for k, n, s, c, u in ups:
            print("   %-35s %8.4f %7.1f %12.1f %9.1f" % (n, s / ns, 100 * s / ns / tot, c / ns, u))
elif sys.argv[1] == "med":
    v = [float(x) for x in sys.argv[2:]]
    m = st.median(v); print("%.6g %.4f" % (m, (max(v) - min(v)) / m if m else float("nan")))
