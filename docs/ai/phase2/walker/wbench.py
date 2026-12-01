#!/usr/bin/env python3
"""Layout benchmark on one SuperMUC-NG Phase 2 node (Jakob's parameters, HDF5 build).
usage: wbench.py EXE WORKDIR START_DIR L TILES PROCS_PER_TILE WALKERS NSWEEP NBIN [key=value ...]
Starts PROCS_PER_TILE processes on each of the first TILES tiles at the same time (ZE_AFFINITY_MASK, ZEX_NUMBER_OF_CCS,
14 cores per tile as in JobfileSuperMUC-NG-Phase2.sh), each with WALKERS walkers. Prints wall time of every process
and sweeps per s per node = TILES*PROCS*WALKERS*NSWEEP*NBIN / (wall - startup), startup from a run with NBIN=0 is not
available, so the caller runs the script twice (NBIN a and b) and takes the difference (see wjob.sh)."""
import os, re, shutil, subprocess, sys, time
exe, work, start, L, tiles, ppt, nw, nsw, nbin = sys.argv[1:10]
extra = sys.argv[10:]
L, tiles, ppt, nw, nsw, nbin = map(int, (L, tiles, ppt, nw, nsw, nbin))
kv = dict(L1=L, L2=L, Beta="%d.d0" % L, N_Phi=L * L // 2, N_FL=2, Mz=".F.", ham_h0="1.d0", ham_U="5.25d0", Nwrap=10,
          Ltau=0, Sequential_scheme='"submatrix"', N_delay=32, NSweep=nsw, NBin=nbin, N_walkers=nw, Checkerboard=".T.", Symm=".T.")
for a in extra:
    k, v = a.split("=", 1); kv[k] = v
text = open(os.path.join(start, "parameters")).read()
for k, v in kv.items():
    text, n = re.subn(r"(?mi)^(\s*%s\s*=\s*)[^!\n]*" % re.escape(k), lambda m: m.group(1) + str(v) + " ", text, count=1)
    if n != 1:
        text, n = re.subn(r"(?mi)^(\s*&VAR_QMC\b.*\n)", lambda m: m.group(1) + "%s = %s\n" % (k, v), text, count=1)
        assert n == 1, k
seeds = open(os.path.join(start, "seeds")).read().split("\n")
procs = []
t0 = time.time()
for t in range(tiles):
    for p in range(ppt):
        d = os.path.join(work, "t%d_p%d" % (t, p)); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        open(os.path.join(d, "parameters"), "w").write(text)
        # distinct seed lines per process: processes share the file layout of a rank, take nw lines starting at (t*ppt+p)*nw
        i0 = 1 + (t * ppt + p) * nw
        open(os.path.join(d, "seeds"), "w").write("\n".join(seeds[i0:i0 + nw]) + "\n")
        s = t // 4; c0 = s * 56 + (t % 4) * 14; c1 = c0 + 13
        env = dict(os.environ, ZE_AFFINITY_MASK=str(t), OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "3"))
        cmd = ["numactl", "--physcpubind=%d-%d,%d-%d" % (c0, c1, c0 + 112, c1 + 112), "--membind=%d" % s, os.path.abspath(exe)]
        if os.environ.get("PERF") and t == 0 and p == 0:
            cmd = ["perf", "record", "-D", os.environ.get("PERF_DELAY_MS", "0"), "-F", os.environ.get("PERF_F","199")] + os.environ.get("PERF_CG","-g").split() + ["-o", os.path.join(d, "perf.data"), "--"] + cmd
        f = open(os.path.join(d, "stdout"), "w")
        procs.append((d, subprocess.Popen(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT, env=env)))
rc = [p.wait() for d, p in procs]
wall = time.time() - t0
print("RESULT tiles=%d ppt=%d walkers=%d L=%d NSweep=%d NBin=%d wall=%.1f rc=%s" % (tiles, ppt, nw, L, nsw, nbin, wall, set(rc)))
