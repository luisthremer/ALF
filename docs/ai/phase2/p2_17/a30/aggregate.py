#!/usr/bin/env python3
"""aggregate.py RUNS_DIR CASES_TSV > results.tsv : per case, per-sweep values = (run NSweep=4 - run NSweep=2) / 2 (NBin = 1)."""
import csv, os, sys
runs, cases = sys.argv[1], sys.argv[2]
def read(path):
    if not os.path.exists(path): return None
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]
    if len(rows) < 2: return None
    return dict(zip(rows[0], rows[1]))
F = lambda d, k: float(d[k]) if d and d.get(k) not in (None, "", "nan") else float("nan")
out = ["case\tfamily\tgpu_state\ttau_pass\ttau_reason\tobs\tobs_reason\trc2\trc4\twall_s_run2\twall_s_run4\ts_per_sweep\tMB_HtoD_per_sweep\tMB_DtoH_per_sweep\t"
       "copies_HtoD_per_sweep\tcopies_DtoH_per_sweep\tsyncs_per_sweep\tsync_time_per_sweep_s\tmemcpy_time_per_sweep_s\tkernel_time_per_sweep_s\t"
       "kernel_launches_per_sweep\tapi_calls_per_sweep\tgpu_idle_wall\tgpu_idle_span\tgpu_busy_over_wall\tsync_dev_per_sweep"]
for line in open(cases):
    if not line.strip() or line.startswith("#"): continue
    lab, fam = line.split("\t")[0], line.split("\t")[1]
    r2 = read(os.path.join(runs, lab, "nsw2", "metrics.tsv")); r4 = read(os.path.join(runs, lab, "nsw4", "metrics.tsv"))
    if r2 is None or r4 is None:
        out.append("\t".join([lab, fam, "MISSING"] + [""] * 23)); continue
    d = lambda k: (F(r4, k) - F(r2, k)) / 2.0
    busy_over_wall = F(r4, "busy_in_wall_s") / F(r4, "wall_s")
    rowv = [lab, fam, r4["gpu_state"], r4["tau_pass"], r4["tau_reason"], r4["obs"], r4["obs_reason"], r2["rc"], r4["rc"],
            r2["wall_s"], r4["wall_s"], "%.4f" % d("wall_s"), "%.4f" % (d("b_htod") / 1e6), "%.4f" % (d("b_dtoh") / 1e6),
            "%.2f" % d("n_htod"), "%.2f" % d("n_dtoh"), "%.2f" % d("n_sync_stream_event"), "%.4f" % d("t_sync_stream_event_s"),
            "%.4f" % d("t_memcpy_s"), "%.4f" % d("t_kernel_s"), "%.1f" % d("n_kernel"), "%.1f" % d("n_api"),
            r4["idle_wall"], r4["idle_span"], "%.4f" % busy_over_wall, "%.2f" % d("n_sync_device")]
    out.append("\t".join(rowv))
print("\n".join(out))
