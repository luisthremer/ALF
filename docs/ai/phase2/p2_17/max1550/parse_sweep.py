#!/usr/bin/env python3
"""P2.17 item 2: per-sweep numbers from runs/sweep/<name>_nsw<1|3>/ (copied from the cluster, scrubbed of paths).
usage: parse_sweep.py SWEEP_DIR > sweep_per_sweep.tsv
per-sweep value = (NSweep 3 - NSweep 1) / 2 for wall time, ALF CPU Time and every uprof timer (total s and calls)."""
import glob, os, re, sys
from collections import defaultdict

top = sys.argv[1]
TIMER = re.compile(r"GPU update timer: (.+?)\s+total s\s+([\d.]+)\s+calls\s+(\d+)")
runs = defaultdict(dict)
for d in sorted(glob.glob(os.path.join(top, "*_nsw[13]"))):
    name, nsw = os.path.basename(d).rsplit("_nsw", 1)
    r = {}
    for line in open(os.path.join(d, "meta.txt")):
        for tok in line.split():
            if "=" in tok:
                k, v = tok.split("=", 1); r[k] = v
    info = next((p for p in (os.path.join(d, "info"), os.path.join(d, "Temp_0", "info")) if os.path.exists(p)), None)
    txt = open(info).read() if info else ""
    m = re.search(r"CPU Time\s*:\s*([\d.E+-]+)", txt); r["cpu"] = float(m.group(1)) if m else float("nan")
    m = re.search(r"Acceptance\s*:\s*([\d.]+)", txt); r["acc"] = m.group(1) if m else ""
    m = re.search(r"Precision Green\s+Mean, Max :\s*(\S+)\s+(\S+)", txt); r["green_max"] = m.group(2) if m else ""
    r["kernel"] = "native" if "native block kernel" in txt else ("OpenMP" if "OpenMP block kernel" in txt else "none")
    r["timers"] = {t.strip(): (float(s), int(c)) for t, s, c in TIMER.findall(txt)}
    r["seq"] = "STANDARD" if "AUTO -> STANDARD" in txt else ("DELAYED" if "AUTO -> DELAYED" in txt else "")
    runs[name][int(nsw)] = r

cols = ["case", "model", "L", "ltau", "xtra", "envx", "kernel", "seq", "wall_s_per_sweep", "cpu_s_per_sweep", "acc", "green_max_nsw3",
        "rc_nsw1", "rc_nsw3"]
tcols = {}
out = []
for name in sorted(runs):
    a, b = runs[name].get(1, {}), runs[name].get(3, {})
    if not a or not b:
        print(f"# {name}: missing NSweep 1 or 3", file=sys.stderr); continue
    row = dict(case=name, model=b["model"], L=b["L"], ltau=b["ltau"], xtra=b.get("xtra", "-"), envx=b.get("envx", "-"),
               kernel=b["kernel"], seq=b["seq"], wall_s_per_sweep=f"{(float(b['wall_s'])-float(a['wall_s']))/2:.3f}",
               cpu_s_per_sweep=f"{(b['cpu']-a['cpu'])/2:.3f}", acc=b["acc"], green_max_nsw3=b["green_max"], rc_nsw1=a["rc"], rc_nsw3=b["rc"])
    for t in sorted(set(a["timers"]) | set(b["timers"])):
        sa, ca = a["timers"].get(t, (0.0, 0)); sb, cb = b["timers"].get(t, (0.0, 0))
        tcols.setdefault(t, None)
        row[f"T[{t}] s/sweep"] = f"{(sb-sa)/2:.4f}"
        row[f"T[{t}] calls/sweep"] = f"{(cb-ca)/2:.1f}"
    out.append(row)
allcols = cols + [f"T[{t}] {k}" for t in sorted(tcols) for k in ("s/sweep", "calls/sweep")]
print("\t".join(allcols))
for row in out:
    print("\t".join(str(row.get(c, "")) for c in allcols))
