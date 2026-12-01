#!/usr/bin/env python3
"""Identity gate of the walker batching work (Jakob's model: N_FL = 2, Mz = .F., Beta = L, N_Phi = L^2/2, h0 in {0, 1},
Checkerboard, submatrix N_delay, Ltau 0): N walkers in one process give the same chains as N separate single-walker runs.
Chain c of a run with N walkers reads seeds line N - c (see walker_gate.py); the separate run for chain c has a one-line seeds file.
Compared: confout (fields + RNG state) byte-identical; all observable files byte-identical (same arithmetic per chain) EXCEPT that a
bin of the walker run averages over the walkers, so the observables are compared as the mean of the single runs to rounding
(max relative difference printed, gated at --tol).
usage: jakob_gate.py <repo> <ALF.out> <workdir> [--nw 1,2,4,8] [--cases symm1_h1,symm0_h1,symm1_h0,symm0_h0] [--L 4] [--scheme submatrix]"""
import argparse, filecmp, os, re, shutil, subprocess, sys

def setkv(text, kv):
    for k, v in kv.items():
        text, n = re.subn(r"(?mi)^(\s*%s\s*=\s*)[^!\n]*" % re.escape(k), lambda m: m.group(1) + str(v) + " ", text, count=1)
        if n != 1:
            text, n = re.subn(r"(?mi)^(\s*&VAR_QMC\b.*\n)", lambda m: m.group(1) + "%s = %s\n" % (k, v), text, count=1)
            assert n == 1, k
    return text

def run(exe, d, text, seeds):
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    open(os.path.join(d, "parameters"), "w").write(text)
    open(os.path.join(d, "seeds"), "w").write("\n".join(seeds) + "\n")
    with open(os.path.join(d, "stdout"), "w") as f:
        rc = subprocess.call([os.path.abspath(exe)], cwd=d, stdout=f, stderr=subprocess.STDOUT)
    return rc

def numbers(path):
    out = []
    for l in open(path, errors="replace"):
        for t in re.findall(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?|[-+]?\d+[EeDd][-+]?\d+", l):
            out.append(float(t.replace("D", "E")))
    return out

def obs_files(d):
    return sorted(f for f in os.listdir(d) if re.search(r"_(scal|eq|tau)$", f) or re.search(r"_localtau", f))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("repo"); ap.add_argument("exe"); ap.add_argument("work")
    ap.add_argument("--nw", default="1,2,4,8"); ap.add_argument("--L", type=int, default=4)
    ap.add_argument("--cases", default="symm1_h1,symm0_h1,symm1_h0,symm0_h0")
    ap.add_argument("--scheme", default="submatrix"); ap.add_argument("--ndelay", default="8")
    ap.add_argument("--nsweep", type=int, default=3); ap.add_argument("--nbin", type=int, default=2)
    ap.add_argument("--tol", type=float, default=1e-12)
    a = ap.parse_args()
    start = os.path.join(a.repo, "Scripts_and_Parameters_files/Start")
    template = open(os.path.join(start, "parameters")).read()
    allseeds = open(os.path.join(start, "seeds")).read().split()
    L = a.L
    bad = 0
    for case in a.cases.split(","):
        m = re.match(r"symm(\d)_h(\d)", case); symm, h0 = m.group(1) == "1", m.group(2) == "1"
        kv = dict(L1=L, L2=L, Beta="%d.d0" % L, N_Phi=L * L // 2, N_FL=2, Mz=".F.", ham_h0="1.d0" if h0 else "0.d0",
                  ham_U="5.25d0", Nwrap=4, Ltau=0, Checkerboard=".T.", Symm=".T." if symm else ".F.",
                  NSweep=a.nsweep, NBin=a.nbin, N_walkers=1)
        if a.scheme != "std":
            kv.update(Sequential_scheme='"%s"' % a.scheme, N_delay=a.ndelay)
        base = setkv(template, kv)
        for nw in [int(x) for x in a.nw.split(",")]:
            d0 = os.path.join(a.work, case, "N%d" % nw)
            seeds = allseeds[:nw]
            fails = []
            rc = run(a.exe, os.path.join(d0, "W"), setkv(base, {"N_walkers": nw}), seeds)
            if rc: fails.append("W rc=%d" % rc)
            sums = None
            for c in range(nw):
                rc = run(a.exe, os.path.join(d0, "S%d" % c), base, [seeds[nw - 1 - c]])
                if rc: fails.append("S%d rc=%d" % (c, rc))
                fw, fs = os.path.join(d0, "W", "confout_%d" % c), os.path.join(d0, "S%d" % c, "confout_0")
                if not (os.path.exists(fw) and os.path.exists(fs) and filecmp.cmp(fw, fs, shallow=False)):
                    fails.append("confout c%d" % c)
            # observables: bin b of W = mean over chains of bin b of S_c
            worst = 0.0
            for f in obs_files(os.path.join(d0, "W")):
                w = numbers(os.path.join(d0, "W", f))
                ss = [numbers(os.path.join(d0, "S%d" % c, f)) for c in range(nw)]
                if any(len(s) != len(w) for s in ss):
                    fails.append("obs length " + f); continue
                scale = max([abs(x) for x in w] + [1e-30])   # difference relative to the largest number of the file (roundoff-level entries)
                for i in range(len(w)):
                    mean = sum(s[i] for s in ss) / nw
                    worst = max(worst, abs(w[i] - mean) / scale)
            if worst > a.tol: fails.append("obs %.1e > tol" % worst)
            print("%-4s %-9s N=%d obs max |diff|/max|file| %.1e %s" % ("OK" if not fails else "FAIL", case, nw, worst, " ".join(fails)), flush=True)
            bad += bool(fails)
    sys.exit(1 if bad else 0)

if __name__ == "__main__":
    main()
