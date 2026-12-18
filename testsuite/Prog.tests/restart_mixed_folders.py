#!/usr/bin/env python3
"""#176: a TEMPERING / PARALLEL_PARAMS restart where only some parameter-set folders have confin_0 (typically a newly added Temp_<n>/) must
stop with a message naming the folders, never hang. Before, world rank 0 (set 0, with confin_0) sent no seeds and the ranks of the set
without confin_0 waited for ever in comm_recv.
Two MPI processes = two parameter sets of one process each (4x4 Hubbard, 1 sweep, 2 bins), started with the given MPI launcher.
  1. fresh start in both folders: rc 0, confout_0 in both
  2. control: confin_0 in both folders: restart runs, rc 0 (so the stop below is the mixed state, not the restart itself)
  3. confin_0 only in Temp_0: stops (rc != 0, within the time limit) with the message, names Temp_0/ and Temp_1/
  4. confin_0 only in Temp_1: the same (rank 0 starts fresh and would send seeds nobody receives)
The time limit of a run (HANG_LIMIT s) is the negative control: a hang is a FAIL here, and the ctest TIMEOUT catches a launcher that does not return.
usage: restart_mixed_folders.py <ALF.out> <Start_Tempering dir> <mpiexec with its process-count flag, one string>"""
import os, re, shutil, subprocess, sys, tempfile

exe, start, mpiexec = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3].split()
HANG_LIMIT = 90
MSG = "confin_0 exists in some parameter-set folders but not in others"
d = tempfile.mkdtemp(prefix="restart_mixed_")

def fail(text, out=""):
    print(out[-2500:])
    print("FAIL: " + text)
    sys.exit(1)

def run(label, stops=False):
    for g in ("", "Temp_0", "Temp_1"):          # a stopped run leaves its RUNNING lock
        f = os.path.join(d, g, "RUNNING")
        if os.path.exists(f):
            os.remove(f)
    # T19-2: MPI_Abort can interrupt the launcher's output forwarding. Each
    # expected stop gets a new directory so no previous message can satisfy it.
    prog = [exe]
    if stops:
        captures = tempfile.mkdtemp(dir=d)
        prog = ["sh", "-c", 'exec "$0" > "$1/stdout.$$" 2>&1', exe, captures]
    try:
        r = subprocess.run(mpiexec + ["2"] + prog, cwd=d, env=dict(os.environ, OMP_NUM_THREADS="1"), stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True, timeout=HANG_LIMIT)
    except subprocess.TimeoutExpired as e:
        fail("%s: no end within %d s (hang)" % (label, HANG_LIMIT), (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or ""))
    out = r.stdout
    if stops:
        for name in sorted(os.listdir(captures)):
            with open(os.path.join(captures, name), errors="replace") as stream:
                out += "\n---- " + name + "\n" + stream.read()
    return r.returncode, out

try:
    shutil.copy(os.path.join(start, "seeds"), d)
    # Plain TEMPERING reads the root QMC and model name namelists. PP reads
    # them in each Temp_<g>. Both builds read VAR_TEMP at the root.
    for folder in ("", "Temp_0", "Temp_1"):
        source = "Temp_0" if folder else ""
        with open(os.path.join(start, source, "parameters")) as stream:
            template = stream.read()
        settings = {"L1": "4", "L2": "4", "NSweep": "1", "NBin": "2", "mpi_per_parameter_set": "1"}
        if not folder:
            settings.update(N_exchange_steps="0", N_Tempering_frequency="10", Tempering_calc_det=".T.")
        for k, v in settings.items():
            template, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % k, r"\g<1>%s" % v, template)
            assert n, k
        if folder:
            os.mkdir(os.path.join(d, folder))
        with open(os.path.join(d, folder, "parameters"), "w") as stream:
            stream.write(template)

    rc, out = run("fresh start")
    if rc != 0 or not all(os.path.exists(os.path.join(d, "Temp_%d" % g, "confout_0")) for g in (0, 1)):
        fail("fresh start (rc %d)" % rc, out)

    def set_conf(have):
        for g in (0, 1):
            c = os.path.join(d, "Temp_%d" % g, "confin_0")
            if os.path.exists(c):
                os.remove(c)
            if g in have:
                shutil.copy(os.path.join(d, "Temp_%d" % g, "confout_0"), c)

    set_conf((0, 1))
    rc, out = run("control restart")
    if rc != 0 or MSG in out:
        fail("control: restart with confin_0 in both folders (rc %d)" % rc, out)

    for have, other in (((0,), 1), ((1,), 0)):
        set_conf(have)
        rc, out = run("confin_0 only in Temp_%d" % have[0], stops=True)
        if rc == 0 or MSG not in out:
            fail("confin_0 only in Temp_%d: no stop with the message (rc %d)" % (have[0], rc), out)
        if ("Temp_%d/' has confin_0" % have[0]) not in out or ("Temp_%d/' has NO confin_0" % other) not in out:
            fail("the message does not name both folders", out)
    print("PASS: restart with confin_0 in some parameter-set folders only stops with the message")
finally:
    shutil.rmtree(d, ignore_errors=True)
