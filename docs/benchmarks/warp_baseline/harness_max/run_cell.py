#!/usr/bin/env python3
"""run_cell.py BUILD_DIR CELL NSWEEP LAYOUT [TOKEN ...]       (normally called through run_cell.sh)
CELL: H256 H576 H1024 H1024tau T1024 T576 K1152 S576 (gen_cell.py).  NSWEEP = sweeps per bin.  LAYOUT = WxT: W processes on ONE tile, T host threads each.
Tile = env TILE (default 0).  Output root = env RUNROOT (default BUILD_DIR/runs).
NOTE: ALFSH_* env switches are errors in this code (moved to the accel file: ACCEL=sycl_blkfuse=5 ...); defaults already equal the tuned values.
TOKENS: NBIN=4  TAG=name  BETA=4.d0  NWRAP=10  LTAU=0  ACCEL=key=val (repeatable; &ACCEL line)  NOACCEL=1 (Accel_file empty = built-in defaults)
        THR=<Unstable_threshold>   UPROF=1 (debug namelist gpu_uprof; needs a DEBUG build)   SEED=<int>
        PROD=0 sets all four of the following to 0 (default 1), each can be set alone:  STAGE (LIBOMPTARGET_LEVEL_ZERO_STAGING_BUFFER_SIZE=1048576)
        BIND (OMP_PROC_BIND=close OMP_PLACES=cores)  PIN (numactl core pinning)  CCS (ZEX_NUMBER_OF_CCS)
        MKLT=<n>  MKL_NUM_THREADS (default = T)
        any other NAME=value  is exported into the environment of ALF.out.
Timing: every process writes data.h5 once per bin (NBIN bins of NSWEEP sweeps). The launcher polls the mtime of data.h5 (5 ms), groups changes closer than 300 ms
into bursts (a Ltau>0 bin is several bursts); the last NBIN bursts are the bins, and s/sweep = (time of last bin burst - time of first bin burst) / ((NBIN-1)*NSWEEP): start-up and the first bin are excluded.
Pinning (PIN=1): tile t -> socket t//4, the 14 cores c0=56*(t//4)+14*(t%4) ... c0+13 (+ hyperthreads +112) as in sng2 pin.sh; process j takes its own
slice of T cores if W*T <= 14, else all 14.  ZEX_NUMBER_OF_CCS = min(W,4) compute engines on every tile (as sng2 run_set.sh).
Prints one line  RESULT {json}  and appends it to RUNROOT/results.jsonl."""
import os, sys, time, json, re, subprocess, threading, statistics
here = os.path.dirname(os.path.abspath(__file__))
bd = os.path.abspath(sys.argv[1]); cell, nsw, layout = sys.argv[2], int(sys.argv[3]), sys.argv[4]
W, T = [int(x) for x in layout.lower().split("x")]
tok = {"NBIN": "4", "TAG": "run", "PROD": "1"}; accel = []; extra = {}
for t in sys.argv[5:]:
    k, v = t.split("=", 1)
    if k == "ACCEL": accel += v.split(",")
    elif k in ("CORE0","NBIN","TAG","BETA","NWRAP","LTAU","NOACCEL","THR","UPROF","SEED","PROD","PIN","CCS","STAGE","BIND","MKLT"): tok[k] = v
    else: extra[k] = v
for k_ in ("PIN", "CCS", "STAGE", "BIND"): tok.setdefault(k_, tok["PROD"])
tile = int(os.environ.get("TILE", "0")); nbin = int(tok["NBIN"])
root = os.environ.get("RUNROOT", os.path.join(bd, "runs"))
job = os.environ.get("SLURM_JOB_ID", "nojob")
label = f"{cell}_{layout}_{tok['TAG']}_j{job}_tile{tile}"
rdir = os.path.join(root, label); os.makedirs(rdir, exist_ok=True)
env = dict(os.environ)
env.update(OMP_NUM_THREADS=str(T), MKL_NUM_THREADS=tok.get("MKLT", str(T)))
if "CORE0" not in tok: env.update(OMP_TARGET_OFFLOAD="MANDATORY", ZE_FLAT_DEVICE_HIERARCHY="FLAT", ZE_AFFINITY_MASK=str(tile))
if tok["STAGE"] == "1": env["LIBOMPTARGET_LEVEL_ZERO_STAGING_BUFFER_SIZE"] = "1048576"
if tok["BIND"] == "1": env.update(OMP_PROC_BIND="close", OMP_PLACES="cores")
if tok["CCS"] == "1":
    env["ZEX_NUMBER_OF_CCS"] = ",".join("%d:%d" % (t, min(W, 4)) for t in range(8))
env.update(extra)
s = tile // 4; c0 = 56 * s + 14 * (tile % 4)
procs = []
for j in range(W):
    d = os.path.join(rdir, "p%d" % j); os.makedirs(d, exist_ok=True)
    g = [sys.executable, os.path.join(here, "gen_cell.py"), bd, cell, d, str(nsw), "--nbin", str(nbin)]
    if "BETA" in tok: g += ["--beta", tok["BETA"]]
    if "NWRAP" in tok: g += ["--nwrap", tok["NWRAP"]]
    if "LTAU" in tok: g += ["--ltau", tok["LTAU"]]
    if "THR" in tok: g += ["--thr", tok["THR"]]
    if tok.get("UPROF") == "1": g += ["--uprof"]
    if "NOACCEL" in tok: g += ["--noaccel"]
    if "SEED" in tok: g += ["--seed", tok["SEED"]]
    g += ["--seedoff", str(j)]   # process j of a multi-process layout gets its own chain (seed + j); j=0 keeps the earlier single-process seed
    for a in accel: g += ["--accel", a]
    subprocess.check_call(g)
    cmd = [os.path.join(bd, "Prog", "ALF.out")]
    if "CORE0" in tok:   # CPU reference (#42): process j alone on core CORE0 + j*T .. +T-1, memory on its socket
        a0 = int(tok["CORE0"]) + j * T; a1 = a0 + T - 1
        cmd = ["numactl", "--physcpubind=%d-%d" % (a0, a1), "--membind=%d" % (a0 // 56)] + cmd
    elif tok["PIN"] == "1":
        a0 = c0 + (j * T if W * T <= 14 else 0); a1 = a0 + (T if W * T <= 14 else 14) - 1
        cmd = ["numactl", "--physcpubind=%d-%d,%d-%d" % (a0, a1, a0 + 112, a1 + 112), "--membind=%d" % s] + cmd
    procs.append(dict(j=j, d=d, cmd=cmd, ch=[], t0=None, t1=None, rc=None))
def watch(p):
    last = {}; fs = [os.path.join(p["d"], n) for n in ("data.h5", "Ener_scal")]   # HDF5 build / plain-text build (one line per bin)
    while p["rc"] is None:
        for f in fs:
            try:
                st = os.stat(f); cur = (st.st_mtime_ns, st.st_size)
                if cur != last.get(f): p["ch"].append(time.time()); last[f] = cur
            except FileNotFoundError: pass
        time.sleep(0.005)
def run(p):
    p["t0"] = time.time()
    with open(os.path.join(p["d"], "stdout"), "w") as so:
        pr = subprocess.Popen(p["cmd"], cwd=p["d"], env=env, stdout=so, stderr=subprocess.STDOUT)
        pr.wait()
    p["t1"] = time.time(); p["rc"] = pr.returncode
th = []
for p in procs:
    th += [threading.Thread(target=run, args=(p,)), threading.Thread(target=watch, args=(p,))]
t_start = time.strftime("%Y-%m-%dT%H:%M:%S")
for x in th: x.start()
for x in th: x.join()
def bursts(ch):
    b = []
    for t in ch:
        if b and t - b[-1][1] < 0.3: b[-1][1] = t
        else: b.append([t, t])
    return [x[1] for x in b]
def grab(info, pat):
    m = re.findall(pat, info); return m
res = dict(cell=cell, layout=layout, tag=tok["TAG"], build=bd, tile=tile, job=job, node=os.uname().nodename, start=t_start, nsweep=nsw, nbin=nbin,
           env_prod=tok["PROD"], pin=tok["PIN"], accel=accel, tokens={k: v for k, v in tok.items()}, extra=extra, procs=[])
for p in procs:
    info = open(os.path.join(p["d"], "info")).read() if os.path.exists(os.path.join(p["d"], "info")) else ""
    b = bursts(p["ch"]); rel = [round(x - p["t0"], 3) for x in b]
    bins = b[-nbin:] if len(b) >= nbin else []   # last NBIN clusters (an init write may or may not be seen)
    sps = (bins[-1] - bins[0]) / ((nbin - 1) * nsw) if len(bins) == nbin and nbin > 1 else None
    cpu = grab(info, r"CPU Time\s*:\s*([0-9.Ee+-]+)")
    pg = grab(info, r"Precision Green\s+Mean, Max\s*:\s*(\S+)\s+(\S+)")
    acc = grab(info, r"Acceptance\s*:\s*(\S+)")
    slots = [l.strip() for l in info.splitlines() if "GPU slot timer" in l or "GPU update timer" in l or "update timer" in l.lower()]
    sched = grab(info, r"(Sequential scheme:[^\n]*)")
    res["procs"].append(dict(j=p["j"], rc=p["rc"], wall=round(p["t1"] - p["t0"], 2), bursts=rel, s_per_sweep=sps, cpu_time=float(cpu[0]) if cpu else None,
        cpu_per_sweep_incl_startup=float(cpu[0]) / (nbin * nsw) if cpu else None, acc=float(acc[-1]) if acc else None,
        prec_green_mean=float(pg[0][0]) if pg else None, prec_green_max=float(pg[0][1]) if pg else None, scheme=sched[:1], slots=slots, dir=p["d"]))
sp = [q["s_per_sweep"] for q in res["procs"] if q["s_per_sweep"]]
res["s_per_sweep_proc_median"] = statistics.median(sp) if sp else None
res["tile_s_per_walker_sweep"] = res["s_per_sweep_proc_median"] / W if sp else None
os.makedirs(root, exist_ok=True)
open(os.path.join(root, "results.jsonl"), "a").write(json.dumps(res) + "\n")
print("RESULT", json.dumps(res))
