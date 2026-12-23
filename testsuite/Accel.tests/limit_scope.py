#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""RULE: a backend limit that holds for some builds or updates only stops exactly those, with the backend's reason.

Two modes. Default: a GPU=host ALF executable with the test-only backend limits_backend.F90, which declares the limits
a case names in ALF_TEST_LIMITS (reason `test backend limit <name>`). --backend: the build's own ALF.out, whose
backend declares the limits itself (GPU=intel); the cases then run on its device.
The registration says from the build flags whether this build is one the limit leaves open:
  --philox-build  open: no Tempering, parallel parameters, HDF5, STAB1/2/3 or LOG
"""
import argparse
import os
import shlex
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from accel_startup import ACCEL, run_case

PHILOX = '&ACCEL\nrng = "philox"\n/\n'
PHILOX_OFF = '&ACCEL\nrng = "philox"\ngpu_disable = .true.\n/\n'
RUNS = r"effective=philox"


def cases(a):
    """(name, parameters, acceleration file, expected end, message, limits of the test backend)."""
    def said(limit, own):
        return own if a.backend else r"test backend limit %s\b" % limit

    build = said("philox_builds", r"Philox is not tested with this GPU backend in this build")
    if a.philox_build == "open":
        scoped = [("philox-builds", ACCEL, PHILOX, "run", RUNS, "philox_builds"),
                  ("philox-builds-off", ACCEL, PHILOX_OFF, "run", RUNS, "philox_builds")]
    else:
        scoped = [("philox-builds", ACCEL, PHILOX, "stop", build, "philox_builds"),
                  ("philox-builds-off", ACCEL, PHILOX_OFF, "stop", build, "philox_builds")]
    if a.backend:
        return scoped
    two = ACCEL + "\nN_walkers = 2"
    scoped = scoped + [
        # Several walkers stop a Philox start before it is accepted (the generator's own error line), not only when
        # the device is set up: a continuation must not rename its restart set first.
        ("walkers-limit-philox", two, PHILOX, "stop", "ERROR: " + said("walkers", ""), "walkers")]
    plain = r"Philox on the device path is tested (with plain sequential sweeps at finite temperature|in serial builds) only"
    return scoped + [
        ("philox-limit", ACCEL, PHILOX, "stop", said("philox", ""), "philox"),
        # Without the limit philox_individual the walker draws on the host and every update kind runs.
        ("philox-individual", ACCEL + "\nPropose_S0 = .T.", PHILOX, "run", RUNS, ""),
        ("philox-individual-limit", ACCEL + "\nPropose_S0 = .T.", PHILOX, "stop", plain, "philox_individual"),
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("alf")
    ap.add_argument("exe")
    ap.add_argument("work")
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--backend", action="store_true", help="the backend of exe declares the limits itself")
    ap.add_argument("--philox-build", choices=("open", "refused"), required=True)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    alf, exe, mpi = os.path.abspath(a.alf), os.path.abspath(a.exe), shlex.split(a.mpiexec)
    failed = 0
    for name, extra, accel, expect, regex, limits in cases(a):
        env = None if a.backend else {"ALF_TEST_LIMITS": limits}
        failed += not run_case(alf, exe, a.work, mpi, (name, extra, accel, expect, regex), env=env)
    print("FAILED: %d" % failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
