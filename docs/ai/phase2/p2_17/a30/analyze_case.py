#!/usr/bin/env python3
"""analyze_case.py RUNDIR LABEL NSWEEP MODE RC > metrics.tsv  (one header line + one data line)
Reads RUNDIR/info (ALF) and RUNDIR/prof.sqlite (nsys export). Times in seconds, bytes in bytes.
GPU-idle definition (wall window): window = [T0, T0 + wall], T0 = first kernel/memcpy start, wall = info 'CPU Time';
busy = union of kernel and memcpy intervals clipped to the window; idle = 1 - busy / wall.
idle_span uses window = [T0, last kernel/memcpy end]."""
import os, re, sqlite3, sys

rundir, label, nsw, mode, rc = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
info = {"GPU_STATE": "NA", "GPU_REASON": "", "TAU": "NA", "TAU_REASON": "", "OBS": "NA", "OBS_REASON": "", "WALL": "nan", "SWEEPS": "nan"}
try:
    for line in open(os.path.join(rundir, "info"), errors="replace"):
        s = line.strip()
        if s.startswith("GPU path (gpu_state):"):
            if "ACTIVE" in s and "INACTIVE" not in s:
                info["GPU_STATE"] = "ACTIVE"
            elif "INACTIVE" in s:
                info["GPU_STATE"] = "INACTIVE"; info["GPU_REASON"] = s.split("reason:", 1)[-1].strip()
        elif s.startswith("GPU tau pass (step"):
            m = re.match(r"GPU tau pass[^:]*:\s*(\w+)", s)
            info["TAU"] = m.group(1) if m else "NA"
            if info["TAU"] != "ACTIVE" and "reason:" in s:
                info["TAU_REASON"] = s.split("reason:", 1)[-1].strip()
            elif info["TAU"] != "ACTIVE" and "OFF (" in s:
                info["TAU_REASON"] = s.split("OFF (", 1)[-1].split(")")[0]
        elif s.startswith("GPU observables"):
            m = re.match(r"GPU observables[^:]*:\s*(\w+)", s)
            info["OBS"] = m.group(1) if m else "NA"
            if info["OBS"] != "DEVICE" and "reason:" in s:
                info["OBS_REASON"] = s.split("reason:", 1)[-1].strip()
        elif s.startswith("CPU Time"):
            info["WALL"] = s.split(":", 1)[1].strip()
except OSError:
    pass
try:
    txt = open(os.path.join(rundir, "parameters")).read()
    nsweep = int(re.search(r"^NSweep\s*=\s*(\d+)", txt, re.M).group(1)); nbin = int(re.search(r"^NBin\s*=\s*(\d+)", txt, re.M).group(1))
    info["SWEEPS"] = str(nsweep * nbin)
except Exception:
    pass

zero = dict(n_htod=0, n_dtoh=0, b_htod=0, b_dtoh=0, t_memcpy=0.0, t_kernel=0.0, n_kernel=0, n_sync=0, t_sync=0.0,
            n_sync_dev=0, t_sync_dev=0.0, n_api=0, t_api=0.0, busy=0.0, idle=float("nan"), idle_span=float("nan"), span=0.0)
m = dict(zero)
db = os.path.join(rundir, "prof.sqlite")
if os.path.exists(db):
    con = sqlite3.connect(db)
    tabs = {r[0] for r in con.execute("select name from sqlite_master where type='table'")}
    names = dict(con.execute("select id, value from StringIds")) if "StringIds" in tabs else {}
    kern = list(con.execute("select start, end from CUPTI_ACTIVITY_KIND_KERNEL")) if "CUPTI_ACTIVITY_KIND_KERNEL" in tabs else []
    mc = list(con.execute("select start, end, copyKind, bytes from CUPTI_ACTIVITY_KIND_MEMCPY")) if "CUPTI_ACTIVITY_KIND_MEMCPY" in tabs else []
    rt = list(con.execute("select start, end, nameId from CUPTI_ACTIVITY_KIND_RUNTIME")) if "CUPTI_ACTIVITY_KIND_RUNTIME" in tabs else []
    m["n_kernel"] = len(kern); m["t_kernel"] = sum(e - s for s, e in kern) * 1e-9
    for s, e, k, b in mc:
        if k == 1: m["n_htod"] += 1; m["b_htod"] += b or 0
        elif k == 2: m["n_dtoh"] += 1; m["b_dtoh"] += b or 0
        m["t_memcpy"] += (e - s) * 1e-9
    for s, e, nid in rt:
        m["n_api"] += 1; m["t_api"] += (e - s) * 1e-9
    if "CUPTI_ACTIVITY_KIND_SYNCHRONIZATION" in tabs:   # syncType 1 event, 3 stream, 4 context (device); the OpenMP runtime syncs via the driver API
        for s, e, st in con.execute("select start, end, syncType from CUPTI_ACTIVITY_KIND_SYNCHRONIZATION"):
            if st == 4:
                m["n_sync_dev"] += 1; m["t_sync_dev"] += (e - s) * 1e-9
            elif st in (1, 3):
                m["n_sync"] += 1; m["t_sync"] += (e - s) * 1e-9
    con.close()
    iv = sorted([(s, e) for s, e in kern] + [(s, e) for s, e, _, _ in mc])
    if iv:
        t0 = iv[0][0]; tend = max(e for _, e in iv)
        def union(lo, hi):
            tot, cur_s, cur_e = 0.0, None, None
            for s, e in iv:
                s, e = max(s, lo), min(e, hi)
                if e <= s: continue
                if cur_e is None or s > cur_e:
                    if cur_e is not None: tot += cur_e - cur_s
                    cur_s, cur_e = s, e
                else:
                    cur_e = max(cur_e, e)
            if cur_e is not None: tot += cur_e - cur_s
            return tot * 1e-9
        wall = float(info["WALL"]) if info["WALL"] != "nan" else float("nan")
        m["span"] = (tend - t0) * 1e-9
        if wall == wall and wall > 0:
            m["busy"] = union(t0, t0 + wall * 1e9); m["idle"] = 1.0 - m["busy"] / wall
        m["idle_span"] = 1.0 - union(t0, tend) / m["span"] if m["span"] > 0 else float("nan")

cols = ["label", "mode", "nsw", "rc", "gpu_state", "gpu_reason", "tau_pass", "tau_reason", "obs", "obs_reason", "wall_s", "sweeps_total",
        "n_htod", "n_dtoh", "b_htod", "b_dtoh", "t_memcpy_s", "t_kernel_s", "n_kernel", "n_sync_stream_event", "t_sync_stream_event_s",
        "n_sync_device", "t_sync_device_s", "n_api", "t_api_s", "busy_in_wall_s", "gpu_span_s", "idle_wall", "idle_span"]
vals = [label, mode, nsw, rc, info["GPU_STATE"], info["GPU_REASON"], info["TAU"], info["TAU_REASON"], info["OBS"], info["OBS_REASON"],
        info["WALL"], info["SWEEPS"], m["n_htod"], m["n_dtoh"], m["b_htod"], m["b_dtoh"], "%.6f" % m["t_memcpy"], "%.6f" % m["t_kernel"],
        m["n_kernel"], m["n_sync"], "%.6f" % m["t_sync"], m["n_sync_dev"], "%.6f" % m["t_sync_dev"], m["n_api"], "%.6f" % m["t_api"],
        "%.6f" % m["busy"], "%.6f" % m["span"], "%.4f" % m["idle"], "%.4f" % m["idle_span"]]
vals = [str(v).replace("\t", " ").replace("\n", " ") for v in vals]
print("\t".join(cols)); print("\t".join(vals))
