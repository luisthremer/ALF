#!/usr/bin/env python3
"""KNOWN_ISSUES QCF1: a GPU=host run with more than one OpenMP thread must finish and give the same output as with one.

macOS libgomp hangs at random in a team barrier when the host fallback of a target region starts a parallel region with
two or more threads, many times in a row (16-line reproducer in the QCF1 row; Linux libgomp does not). A GPU=host build
therefore runs its target regions with one thread (thread_limit, omp_capabilities.inc). Before that fix the Start run
below hung with OMP_NUM_THREADS=2 and with OMP_NUM_THREADS unset (libgomp's default: one thread per core) in 3 of 3 tries.

Runs of the same binary on the Start case (Hubbard 6x6): OMP_NUM_THREADS=1 (reference), =2, and unset. Each must end
with rc 0 within max(60 s, 10 x the reference time), and every output file except info must be byte-identical to the
reference (the target regions run with one thread whatever OMP_NUM_THREADS says).
usage: gpu_threads.py <ALF.out> <Start dir>"""
import filecmp, os, shutil, subprocess, sys, tempfile, time

exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
top = tempfile.mkdtemp(prefix="gpu_threads_")


def run(name, threads, timeout):
    d = os.path.join(top, name)
    os.mkdir(d)
    for f in ("parameters", "seeds"):
        shutil.copy(os.path.join(start, f), d)
    env = dict(os.environ)
    env.pop("OMP_NUM_THREADS", None)
    if threads is not None:
        env["OMP_NUM_THREADS"] = threads
    t0 = time.time()
    try:
        r = subprocess.run([exe], cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        sys.exit("FAIL: %s (OMP_NUM_THREADS=%s) did not end within %.0f s (hang, KNOWN_ISSUES QCF1)" % (name, threads, timeout))
    if r.returncode != 0:
        print(r.stdout[-1500:])
        sys.exit("FAIL: %s (OMP_NUM_THREADS=%s) ended with rc %d" % (name, threads, r.returncode))
    return d, time.time() - t0


try:
    ref, t_ref = run("t1", "1", 600)
    limit = max(60.0, 10.0 * t_ref)
    print("reference OMP_NUM_THREADS=1: %.1f s; limit for the other runs %.0f s" % (t_ref, limit))
    outs = sorted(f for f in os.listdir(ref) if f not in ("parameters", "seeds", "info", "RUNNING"))
    if not any(f.endswith("_scal") for f in outs):
        sys.exit("FAIL: the reference run wrote no observable file")
    for name, threads in (("t2", "2"), ("tunset", None)):
        d, t = run(name, threads, limit)
        bad = [f for f in outs if not os.path.exists(os.path.join(d, f)) or not filecmp.cmp(os.path.join(ref, f), os.path.join(d, f), shallow=False)]
        if bad:
            sys.exit("FAIL: OMP_NUM_THREADS=%s: files differ from the one-thread run: %s" % (threads, bad))
        print("OMP_NUM_THREADS=%s: ended in %.1f s, %d files byte-identical to the one-thread run" % (threads, t, len(outs)))
    print("PASS: GPU=host runs with 2 and the default number of threads end and match the one-thread run")
finally:
    shutil.rmtree(top, ignore_errors=True)
