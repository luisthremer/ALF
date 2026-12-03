#!/usr/bin/env python3
"""shares.py DATADIR > shares.csv : time shares per case from host stack samples (eu-stack, main thread of 2 ranks), bin times from watch.txt, EU activity from xpu.txt."""
import re, glob, os, sys, time, collections, csv, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stk import bursts, samples, window
CATS = ["update", "wrap", "flush", "stab", "tau_prop", "tau_stab", "tau_meas_dev", "tau_host_obs", "tau_host", "meas_dev", "meas_flush", "meas_host",
        "reduce_mpi", "io_hdf5", "host_other"]
SYNC = re.compile(r"synch|urEventWait|sched_yield|zeEvent|ur_queue|kmp.*wait|hyper_barrier", re.I)
def classify(fr):
    al = [f for f in reversed(fr)]  # root -> leaf
    s = " ".join(al)
    if "pr_obs_base" in s:
        return "reduce_mpi" if re.search(r"comm_|MPI|mpi", s) else "io_hdf5"
    if re.search(r"fields_out|fields_write|h5d|alf_hdf5", s): return "io_hdf5"
    if "gpu_obs_flush" in s: return "meas_flush"
    if "lr_flush" in s or "ab_drain" in s: return "flush"
    if "gpu_tau_pass" in s:
        if "gpu_obs_tau_measure" in s: return "tau_meas_dev"
        if "gpu_stab" in s or "tau_stab" in s: return "tau_stab"
        if "hamiltonian_main" in s: return "tau_host_obs"
        return "tau_prop"
    if "tau_p_mod" in s: return "tau_host"
    if "gpu_stab" in s: return "stab"
    if "gpu_obs_mod" in s: return "meas_dev"
    if re.search(r"gpu_vxb|site_update|gpu_lowrank|blk_|gpu_lr_", s): return "update"
    if re.search(r"gpu_wrap|site_wrap|gpu_update_mod", s): return "wrap"
    if "hamiltonian_main" in s and "sweep" in s: return "meas_host"
    return "host_other"
def xpu(d, t0, t1):
    rows = []
    for l in open(d + "/xpu.txt"):
        p = [x.strip() for x in l.split(",")]
        if len(p) == 7 and re.match(r"\d\d:\d\d:\d\d", p[0]):
            hh, mm, ss = p[0].split(":")[0:3]
            rows.append((int(hh) * 3600 + int(mm) * 60 + float(ss), float(p[2]), float(p[4]), float(p[5]), float(p[6])))
    lt = time.localtime(t0); base = lt.tm_hour * 3600 + lt.tm_min * 60 + lt.tm_sec
    a, b = base, base + (t1 - t0)
    sel = [r for r in rows if a <= r[0] <= b]
    if not sel: return [float("nan")] * 4
    return [statistics.mean(r[i] for r in sel) for i in (1, 2, 3, 4)]
out = csv.writer(sys.stdout)
out.writerow(["case", "L", "model", "ltau", "nbin_timed", "t_comp_s", "t_io_s", "nsamp", "sync_pct"] + CATS + ["gpu_util", "eu_active", "eu_stall", "eu_idle"])
for d in sorted(glob.glob(sys.argv[1] + "/*tsA*")):
    m = re.match(r".*gpu_L(\d+)_(\w+)_lt(\d)_", d)
    L, model, lt = m.groups()
    b = bursts(d); t0, t1 = window(d)
    tc = [(b[k][0] - b[k - 1][1]) / 1e9 for k in range(2, len(b))]
    tio = [(b[k][1] - b[k][0]) / 1e9 for k in range(2, len(b))]
    cnt = collections.Counter(); sync = 0; n = 0
    for t, pid, fr in samples(d):
        if not (t0 <= t <= t1) or not fr: continue
        if any("sigsuspend" in f for f in fr[:1]): continue   # launcher sampled by mistake in the first cases
        c = classify(fr); cnt[c] += 1; n += 1
        if any(SYNC.search(f) for f in fr): sync += 1
    x = xpu(d, t0, t1)
    out.writerow([os.path.basename(d)[:-7], L, model, lt, len(tc), "%.2f" % statistics.mean(tc), "%.2f" % statistics.mean(tio), n, "%.0f" % (100 * sync / max(n, 1))] +
                 ["%.1f" % (100 * cnt[c] / max(n, 1)) for c in CATS] + ["%.1f" % v for v in x])
