#!/usr/bin/env python3
"""L6: a confin_0 with a field value 0 must stop the run on the GPU path (GPU=host build) with the H4 message of Fields_test, before any
device mirror is built; it used to run on with finite wrong numbers (device factor of field 0 = 1).
Steps: (1) short run -> confout_0; (2) control: confin_0 = confout_0 restarts and ends with rc 0 (so the stop below is the zero field, nothing
else); (3) confin_0 with every field 0: rc /= 0, the message "does not fit to type" on the output, and no observable file is written.
usage: gpu_confin_zero.py <ALF.out> <Start dir>"""
import os, re, shutil, subprocess, sys, tempfile

exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
d = tempfile.mkdtemp(prefix="gpu_confin0_")
env = dict(os.environ, OMP_NUM_THREADS="1")

def run():
    r = subprocess.run([exe], cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return r.returncode, r.stdout

try:
    for f in ("parameters", "seeds"):
        shutil.copy(os.path.join(start, f), d)
    t = open(os.path.join(d, "parameters")).read()
    t = re.sub(r"(?m)^(NSweep\s*=\s*)\S+", r"\g<1>2", t); t = re.sub(r"(?m)^(NBin\s*=\s*)\S+", r"\g<1>2", t)
    open(os.path.join(d, "parameters"), "w").write(t)
    rc, out = run()
    if rc != 0 or not os.path.exists(os.path.join(d, "confout_0")):
        print(out[-1500:]); sys.exit("step 1 (reference run) failed")
    lines = open(os.path.join(d, "confout_0")).read().split("\n")
    # control: the unchanged configuration restarts
    shutil.copy(os.path.join(d, "confout_0"), os.path.join(d, "confin_0"))
    for f in os.listdir(d):
        if f.endswith("_scal") or f.endswith("_eq") or f.endswith("_tau") or f == "RUNNING":
            os.remove(os.path.join(d, f))
    rc, out = run()
    if rc != 0:
        print(out[-1500:]); sys.exit("control: restart from the unchanged confout_0 failed")
    # all fields 0 (first line holds the random number generator state)
    # the random number generator state is on the leading lines (one line with gfortran, several with nvfortran); the fields are one value (+-1, +-2) per line
    zero = ["           0" if re.fullmatch(r"\s*-?[12]\s*", l) else l for l in lines]
    if zero == lines:
        sys.exit("could not find the field lines of confout_0")
    open(os.path.join(d, "confin_0"), "w").write("\n".join(zero) + "\n")      # final newline: nvfortran reads past the end of file without it
    for f in os.listdir(d):
        if f.endswith("_scal") or f.endswith("_eq") or f.endswith("_tau") or f in ("RUNNING", "info"):
            os.remove(os.path.join(d, f))
    rc, out = run()
    if rc == 0:
        sys.exit("FAIL: the run with confin_0 = 0 ended with rc 0")
    if "does not fit to type" not in out:
        print(out[-1500:]); sys.exit("FAIL: stopped, but not with the field check message")
    wrote = [f for f in os.listdir(d) if f.endswith("_scal") or f.endswith("_eq") or f.endswith("_tau")]
    if wrote:
        sys.exit("FAIL: observable files were written: %s" % wrote)
    print("PASS: confin_0 with zero fields stops with the field check message (rc %d)" % rc)
finally:
    shutil.rmtree(d, ignore_errors=True)
