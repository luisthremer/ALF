#!/usr/bin/env python3
"""Side-by-side table Phase 1 (SNG1, 48 cores) vs Phase 2 CPU host (112 cores), beta = 4. usage: make_table.py > README_table.md"""
import csv, glob, re, math
def rd(f): return {(int(r['L']), r['tag']): r for r in csv.DictReader(open(f)) if r['side'] == 'cpu'}
p1, p2 = rd('results.csv'), rd('phase2_results_beta4.csv')
tags = ['t1', 't2', 't4', 't6', 't8']
# extrapolation for L40 t1, t2: L40/L36 ratio from the measured t4, t6, t8 (same threads), applied to the measured L36 t1, t2
ratio = sum(float(p1[(40, t)]['t_sweep_s']) / float(p1[(36, t)]['t_sweep_s']) for t in ['t4', 't6', 't8']) / 3
ext = {(40, t): float(p1[(36, t)]['t_sweep_s']) * ratio for t in ['t1', 't2']}
ranks = {'t1': 48, 't2': 24, 't4': 12, 't6': 8, 't8': 6}
def thr(t, s): return ranks[t] * 3600 / s
out = []
out.append("### s/sweep, beta = 4 (Phase 1: 48 ranks x 1 thread ... 6 x 8; Phase 2: 112 x 1 ... 14 x 8)\n")
out.append("| L | threads/rank | Phase 1 SNG1 [s] | Phase 2 CPU [s] | P1/P2 time | P1 node [sweeps/h] | P2 node [sweeps/h] | P1/P2 node throughput |")
out.append("|---|---|---|---|---|---|---|---|")
best = {}
for L in [16, 24, 32, 36, 40]:
    for t in tags:
        m = p1.get((L, t)); s = None; flag = ''
        if m: s = float(m['t_sweep_s'])
        elif (L, t) in ext: s = ext[(L, t)]; flag = ' (extrapolated)'
        q = p2.get((L, t))
        if s is None: continue
        s2 = float(q['t_sweep_s']) if q else None
        th1 = thr(t, s); th2 = float(q['throughput_node_h']) if q else None
        out.append(f"| {L} | {t[1:]} | {s:.2f}{flag} | {s2:.2f} | {s/s2:.2f} | {th1:.0f} | {th2:.0f} | {th1/th2:.2f} |" if q else
                   f"| {L} | {t[1:]} | {s:.2f}{flag} | - | - | {th1:.0f} | - | - |")
        b = best.get(L)
        if b is None or th1 > b[1]: best[L] = (t, th1, flag)
out.append("\n### Best layout per L (node throughput)\n")
out.append("| L | P1 best (threads) | P1 [sweeps/h] | P2 best (threads) | P2 [sweeps/h] | P2/P1 |")
out.append("|---|---|---|---|---|---|")
for L in [16, 24, 32, 36, 40]:
    c = [(float(r['throughput_node_h']), t) for (l, t), r in p2.items() if l == L]
    b2 = max(c)
    out.append(f"| {L} | {best[L][0][1:]}{best[L][2]} | {best[L][1]:.0f} | {b2[1][1:]} | {b2[0]:.0f} | {b2[0]/best[L][1]:.2f} |")
out.append(f"\nExtrapolation: L=40 t1/t2 = measured L=36 t1/t2 x {ratio:.3f}, the mean of the measured L40/L36 time ratios at 4, 6, 8 threads (1.944, 1.932, 1.961).")
print("\n".join(out))
