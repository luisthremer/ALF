#!/usr/bin/env python3
"""mklist.py MODE BUILD [PROBE.jsonl] > list   (#42 warp-baseline). Cells: 7 models x 3 sizes x Ltau 0/1.
probe : one run per cell, NBIN 2 NSWEEP 1, 8 per round.
timing: REPS (default 3) runs per cell, NBIN 4, NSWEEP = clamp(round(8 s / probe s/sweep), 1, 40); rep r in its own rounds, tiles rotated.
slots : two UPROF runs per cell (tags slotA / slotB), NBIN 2, NSWEEP n and 3n with n = clamp(round(3 s / s), 1, 13).
CELLS=a,b,... (env) restricts to these cell_ltau names. Cells are packed into rounds of 8 by expected duration (longest first)."""
import sys, json, os
SIZES = {"hub": [16, 24, 32], "pv": [16, 24, 32], "tv": [16, 24, 32], "kondo": [12, 16, 24], "sp": [12, 16, 24], "z2": [8, 12, 16], "lrc": [8, 12, 16]}
CELLS = [(f"{m}_{L}", lt) for m in SIZES for L in SIZES[m] for lt in (0, 1)]
mode, bd = sys.argv[1], sys.argv[2]
if os.environ.get("CELLS"):
    keep = set(os.environ["CELLS"].split(",")); CELLS = [c for c in CELLS if "%s_lt%d" % c in keep]
if mode == "probe":
    for i, (c, lt) in enumerate(CELLS):
        print(i // 8 + 1, i % 8, bd, c, 1, "1x3", "NBIN=2", f"LTAU={lt}", f"TAG=probe_lt{lt}")
    sys.exit()
sps = {}
for l in open(sys.argv[3]):
    r = json.loads(l); q = r["procs"][0]
    if q["s_per_sweep"]: sps[(r["cell"], int(r["tokens"]["LTAU"]))] = q["s_per_sweep"]
runs = []   # (duration, rep, cell, lt, nsweep, nbin, tag)
reps = int(os.environ.get("REPS", "3"))
for c, lt in CELLS:
    s = sps.get((c, lt))
    if s is None: print("# no probe for", c, lt, file=sys.stderr); continue
    if mode == "timing":
        n = max(1, min(40, round(8.0 / s)))
        for r in range(1, reps + 1): runs.append((4 * n * s, r, c, lt, n, 4, f"t_lt{lt}_r{r}"))
    else:
        n = max(1, min(13, round(3.0 / s)))
        runs.append((2 * n * s, 1, c, lt, n, 2, f"slotA_lt{lt}")); runs.append((6 * n * s, 2, c, lt, 3 * n, 2, f"slotB_lt{lt}"))
rnd = 0; tot = 0
for rep in sorted(set(x[1] for x in runs)):
    rr = sorted([x for x in runs if x[1] == rep], reverse=True)
    for i in range(0, len(rr), 8):
        rnd += 1; chunk = rr[i:i + 8]; tot += chunk[0][0]
        for j, (d, r, c, lt, n, nb, tag) in enumerate(chunk):
            extra = " UPROF=1" if mode == "slots" else ""
            print(rnd, (j + rep) % 8, bd, c, n, "1x3", f"NBIN={nb}", f"LTAU={lt}", f"TAG={tag}" + extra)
print(f"# rounds {rnd}, estimated steady time {tot/60:.1f} min (plus start-up)", file=sys.stderr)
