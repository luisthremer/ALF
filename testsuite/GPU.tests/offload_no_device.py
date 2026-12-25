#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A GPU=offload program without an offload device stops at the start (M5.07, issue #495).

The OpenMP runtime runs target regions on the host without a message when the driver of the card is missing;
OMP_TARGET_OFFLOAD=DISABLED makes the same situation on every machine. Three runs of the Start case:
  plain            must stop with the message and write no observable;
  generic_kernels  the debug key that skips the backend's own kernels must not skip the check (debug builds only);
  gpu_disable      a run on the host asked for in the acceleration file must finish.
usage: offload_no_device.py <ALF.out> <Start dir>"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

MESSAGE = re.compile(r"found no offload device: its target regions run on the host \(issue #495\)")
FAILED = []


def run(exe, start, accel="", debug=""):
    with tempfile.TemporaryDirectory(prefix="offload_no_device_") as d:
        shutil.copy(os.path.join(start, "seeds"), d)
        with open(os.path.join(start, "parameters")) as f:
            text = f.read()
        for key, value, name, group in (("Accel_file", accel, "accel", "ACCEL"), ("Debug_file", debug, "debug", "DEBUG")):
            text = re.sub(r"(?mi)^\s*%s\s*=.*\n" % key, "", text)
            if value:
                text = re.sub(r"(?mi)^(\s*&VAR_QMC.*\n)", r'\1%s = "%s"' % (key, name) + "\n", text)
                with open(os.path.join(d, name), "w") as f:
                    f.write("&%s\n%s\n/\n" % (group, value))
        text = re.sub(r"(?mi)^\s*(NBin|NSweep)\s*=.*$", r"\1 = 1", text)
        with open(os.path.join(d, "parameters"), "w") as f:
            f.write(text)
        p = subprocess.run([exe], cwd=d, env=dict(os.environ, OMP_TARGET_OFFLOAD="DISABLED", OMP_NUM_THREADS="1"),
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=250)
        return p.returncode, p.stdout.decode(errors="replace"), os.path.exists(os.path.join(d, "Ener_scal"))


def check(name, ok, out):
    print("%-16s %s" % (name, "ok" if ok else "FAIL\n" + out[-1500:]))
    if not ok:
        FAILED.append(name)


exe, start = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
rc, out, wrote = run(exe, start)
check("plain", rc != 0 and MESSAGE.search(out) and not wrote, out)
if "DEBUG BUILD" in out:
    rc, out, wrote = run(exe, start, debug="generic_kernels = .true.")
    check("generic_kernels", rc != 0 and MESSAGE.search(out) and not wrote, out)
rc, out, wrote = run(exe, start, accel="gpu_disable = .true.")
check("gpu_disable", rc == 0 and wrote and not MESSAGE.search(out), out)
sys.exit(1 if FAILED else 0)
