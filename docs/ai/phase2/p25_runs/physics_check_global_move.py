#!/usr/bin/env python3
"""Physics check of the Hubbard Global_move for discrete fields (feature rf-intel2, commit a4abb9f4): GPU=none (CPU) build.
(1) on/off: the same Hubbard case with Global_moves = .F. and = .T. (N_Global = 1 and 4), same sweeps, independent bins; Ener, Pot
    (double occupancy), SpinZ_eq at R = (0,0), (1,0) and S(pi,pi), Den_eq, one tau observable (SpinZ_tau at tau = beta/2, k = (pi,pi))
    must agree within 2 sigma (z = |a - b| / sqrt(ea^2 + eb^2)).  Also the acceptance of the global move.
(2) test_vs_ed chain (testsuite/test_vs_ed hubbard_finT_chain: 4 sites, U = 4, beta = 2, ED energy -1.47261997): dtau = 0.05 .. 0.2 with the move on,
    extrapolation E(dtau) = E0 + a dtau^2 against ED (the criteria of testsuite/test_vs_ed/analysis.py: |delta| < 0.001 and < 3 sigma).
usage: physics_check_global_move.py <ALF src dir with Prog/ALF.out and Analysis/ana.out (GPU=none)> <work dir> [nbin]
"""
import os, re, shutil, subprocess, sys, math
from concurrent.futures import ThreadPoolExecutor
ONLY = os.environ.get("PC_ONLY", ""); SEED0 = int(os.environ.get("PC_SEED0", "0"))   # PC_ONLY=su2: only the type-2 pair; PC_SEED0: other random streams
SRC = os.path.abspath(sys.argv[1]); WORK = os.path.abspath(sys.argv[2]); NBIN = int(sys.argv[3]) if len(sys.argv) > 3 else 400
START = os.path.join(SRC, "Scripts_and_Parameters_files", "Start")
def edit(path, edits):
    t = open(path).read()
    for k, v in edits.items():
        t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(k), r"\g<1>%s" % v, t)
        if n == 0: t, n = re.subn(r"(?m)^(Ltau\s*=)", "%s = %s\n\\g<1>" % (k, v), t, count=1)
        assert n, k
    open(path, "w").write(t)
def run(label, edits, seed_shift=0):
    d = os.path.join(WORK, label); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    shutil.copy(os.path.join(START, "parameters"), d); shutil.copy(os.path.join(START, "seeds"), d)
    edit(os.path.join(d, "parameters"), edits)
    if seed_shift:   # different random stream for each case
        s = open(os.path.join(d, "seeds")).read().split(); open(os.path.join(d, "seeds"), "w").write(" ".join(str(int(x) + seed_shift) for x in s) + "\n")
    subprocess.run([os.path.join(SRC, "Prog", "ALF.out")], cwd=d, stdout=open(os.path.join(d, "out.txt"), "w"), stderr=subprocess.STDOUT, check=True)
    obs = ["Ener_scal", "Pot_scal", "Den_eq", "SpinZ_eq"] + (["SpinZ_tau"] if edits.get("Ltau") == "1" else [])
    subprocess.run([os.path.join(SRC, "Analysis", "ana.out")] + obs, cwd=d, stdout=open(os.path.join(d, "ana.txt"), "w"), stderr=subprocess.STDOUT, check=True)
    return d
def scal(d, name):   # Ener_scalJ: "1 mean err"
    l = [x.split() for x in open(os.path.join(d, name + "J")) if x.strip() and len(x.split()) == 3]
    return float(l[0][1]), float(l[0][2])
def jr(d, name, rx, ry):   # real-space correlation at R = (rx, ry): header "x y", then "orb orb re err im err"
    L = open(os.path.join(d, name + "JR")).read().splitlines()
    for i in range(0, len(L) - 1, 2):
        x, y = map(float, L[i].split())
        if abs(x - rx) < 1e-9 and abs(y - ry) < 1e-9:
            f = L[i + 1].split(); return float(f[2]), float(f[3])
def jk(d, name, kx, ky):
    L = open(os.path.join(d, name + "JK")).read().splitlines()
    for i in range(0, len(L) - 1, 2):
        x, y = map(float, L[i].split())
        if abs(x - kx) < 1e-6 and abs(y - ky) < 1e-6:
            f = L[i + 1].split(); return float(f[2]), float(f[3])
def tau_pipi(d, name, L):   # <name>JK of a tau observable: "kx ky v1 e1 v2 e2" per k (ana.out fit of the tau decay); k = (pi,pi)
    for l in open(os.path.join(d, name + "JK")):
        f = l.split()
        if len(f) == 6 and abs(float(f[0]) - math.pi) < 1e-6 and abs(float(f[1]) - math.pi) < 1e-6:
            return (float(f[2]), float(f[3])), (float(f[4]), float(f[5]))
def acc(d):
    t = open(os.path.join(d, "info")).read()
    m = re.search(r"Glob Acceptance\s*:\s*([0-9.Ee+-]+)", t); return float(m.group(1)) if m else float("nan")
def observables(d, L):
    o = {"Ener": scal(d, "Ener_scal"), "Pot": scal(d, "Pot_scal")}
    o["Den(0)"] = jr(d, "Den_eq", 0, 0); o["SpinZ(0,0)"] = jr(d, "SpinZ_eq", 0, 0); o["SpinZ(1,0)"] = jr(d, "SpinZ_eq", 1, 0)
    o["S(pi,pi)"] = jk(d, "SpinZ_eq", math.pi, math.pi) or jk(d, "SpinZ_eq", math.pi * 2 / L * (L // 2), math.pi * 2 / L * (L // 2))
    if os.path.exists(os.path.join(d, "SpinZ_tauJK")):
        o["SpinZ_tau(pi,pi)"] = tau_pipi(d, "SpinZ_tau", L)[0]   # real part (the imaginary part is 0 +- 0)
    return o
def pair(tag, base, L, ng_list=(1, 4), seed0=0):
    jobs = {"off": dict(base, Global_moves=".F.")}
    for n in ng_list: jobs["on%d" % n] = dict(base, Global_moves=".T.", N_Global=str(n))
    with ThreadPoolExecutor(max_workers=len(jobs)) as ex:
        futs = {k: ex.submit(run, "%s_%s" % (tag, k), v, seed0 + 1000 * (i + 1)) for i, (k, v) in enumerate(jobs.items())}
        dirs = {k: f.result() for k, f in futs.items()}
    res = {k: observables(d, L) for k, d in dirs.items()}
    rows, worst = [], 0.0
    for name in res["off"]:
        row = [name, "%.5f +- %.5f" % res["off"][name]]
        for n in ng_list:
            a, b = res["off"][name], res["on%d" % n][name]
            z = abs(a[0] - b[0]) / math.sqrt(a[1] ** 2 + b[1] ** 2); worst = max(worst, z)
            row += ["%.5f +- %.5f" % b, "%.2f" % z]
        rows.append(row)
    return rows, {n: acc(dirs["on%d" % n]) for n in ng_list}, worst
BASE = dict(Lattice_type='"Square"', L1="4", L2="4", Mz=".T.", ham_U="4.d0", Beta="4.d0", Dtau="0.1d0", Nwrap="10", NSweep="100", NBin=str(NBIN),
            Ltau="0", Sequential=".T.", Checkerboard=".F.", Symm=".T.")
out = []
def show(title, rows, accs, worst, ng_list=(1, 4)):
    out.append("\n### %s\n" % title)
    out.append("| observable | off | " + " | ".join("on N_Global=%d | z" % n for n in ng_list) + " |"); out.append("|---|---|" + "---|---|" * len(ng_list))
    for r in rows: out.append("| " + " | ".join(r) + " |")
    out.append("\nacceptance of the global move: " + ", ".join("N_Global=%d: %.4f" % (n, a) for n, a in accs.items()) + "; largest z = %.2f %s" % (worst, "(OK, < 2)" if worst < 2 else "(**ABOVE 2 sigma**)"))
    print("\n".join(out[-len(rows) - 4:])); sys.stdout.flush()
allworst = {}
for tag, edits, title in [("mz4x4", {}, "Hubbard 4x4, Mz = T (type-1 fields), U = 4, beta = 4, dtau = 0.1"),
                          ("mz4x4_tau", {"Ltau": "1", "NSweep": "50"}, "Hubbard 4x4, Mz = T, as above with Ltau = 1 (NSweep = 50): time-displaced SpinZ_tau"),
                          ("su2_4x4", {"Mz": ".F."}, "Hubbard 4x4, Mz = F (type-2 fields), U = 4, beta = 4, dtau = 0.1")]:
    if ONLY and ONLY not in tag: continue
    rows, accs, w = pair(tag, dict(BASE, **edits), 4, seed0=SEED0); show(title, rows, accs, w); allworst[tag] = w
if ONLY:
    open(os.path.join(WORK, 'result_%s.md' % ONLY), 'w').write('\n'.join(out) + '\n'); sys.exit(0)
# (2) chain vs ED
CH = dict(Lattice_type='"N_leg_ladder"', L1="4", L2="1", Checkerboard=".F.", Symm=".T.", ham_T="1.d0", ham_U="4.d0", ham_Tperp="0.d0", Beta="2.d0", Ltau="0",
          NSweep="200", NBin=str(max(NBIN, 500)), Mz=".T.", Global_moves=".T.", N_Global="1")
dts = [(0.05, 25), (0.1, 15), (0.14285714285714285, 10), (0.18181818181818182, 8), (0.2, 5)]
with ThreadPoolExecutor(max_workers=5) as ex:
    futs = [ex.submit(run, "chain_dt%.3f" % dt, dict(CH, Dtau="%.10fd0" % dt, Nwrap=str(nw)), 77 * (i + 1)) for i, (dt, nw) in enumerate(dts)]
    dd = [f.result() for f in futs]
xs = [dt ** 2 for dt, _ in dts]; ys = []; es = []
for d in dd: m, e = scal(d, "Ener_scal"); ys.append(m); es.append(e)
w = [1 / e ** 2 for e in es]; S = sum(w); Sx = sum(wi * x for wi, x in zip(w, xs)); Sy = sum(wi * y for wi, y in zip(w, ys))
Sxx = sum(wi * x * x for wi, x in zip(w, xs)); Sxy = sum(wi * x * y for wi, x, y in zip(w, xs, ys)); D = S * Sxx - Sx ** 2
y0 = (Sxx * Sy - Sx * Sxy) / D; ey0 = math.sqrt(Sxx / D); ED = -1.47261997
out.append("\n### Chain vs ED (testsuite/test_vs_ed hubbard_finT_chain, Global_moves = T, N_Global = 1)\n")
out.append("| dtau | Ener |\n|---|---|")
for (dt, nw), y, e in zip(dts, ys, es): out.append("| %.4f | %.5f +- %.5f |" % (dt, y, e))
delta = y0 - ED; sig = abs(delta) / ey0
out.append("\nextrapolated E0 = %.5f +- %.5f, ED = %.8f, delta = %.5f (%.2f sigma); criteria |delta| < 0.001, < 3 sigma: %s" % (y0, ey0, ED, delta, sig, "OK" if abs(delta) < 0.001 and sig < 3 else "**FAILED**"))
print("\n".join(out[-9:]))
open(os.path.join(WORK, "result.md"), "w").write("\n".join(out) + "\n")
