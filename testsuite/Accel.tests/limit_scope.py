#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""RULE: a backend limit that holds for some builds or updates only stops exactly those, with the backend's reason.

Two modes. Default: a GPU=host ALF executable with the test-only backend limits_backend.F90, which declares the limits
a case names in ALF_TEST_LIMITS (reason `test backend limit <name>`). --backend: the build's own ALF.out, whose
backend declares the limits itself (GPU=intel); the cases then run on its device.
The registration says from the build flags whether this build is one the limit leaves open:
  --philox-build  open: no Tempering, parallel parameters, HDF5, STAB1/2/3 or LOG
  --walkers-build open: no MPI, HDF5, STAB1/2/3 or LOG
"""
import argparse
import os
import re
import shlex
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import accel_startup
from accel_startup import ACCEL, run_case

_one_key = accel_startup.parameters_text


def parameters_text(alf, extra):
    """As accel_startup, plus `@first:key = value` for a key several namelists have (the first is the generic model)."""
    lines = extra.split("\n")
    text = _one_key(alf, "\n".join(l for l in lines if not l.startswith("@first:")))
    for line in (l[len("@first:"):] for l in lines if l.startswith("@first:")):
        text, n = re.subn(r"(?im)^\s*%s\s*=.*$" % line.split("=")[0].strip(), lambda m: line, text, count=1)
        assert n == 1, line
    return text


accel_startup.parameters_text = parameters_text

PHILOX = '&ACCEL\nrng = "philox"\n/\n'
PHILOX_OFF = '&ACCEL\nrng = "philox"\ngpu_disable = .true.\n/\n'
RUNS = r"effective=philox"
TWO = ACCEL + "\nN_walkers = 2"
OFF = '&ACCEL\ngpu_disable = .true.\n/\n'
ON = '&ACCEL\n/\n'
RESIDENT = ('&ACCEL\nallow_experimental = .true.\ngpu_resident = .true.\nwalker_group_size = 2\n'
            'Sequential_scheme = "standard"\n/\n')
TWO_RUN = r"Walkers \(chains\) per process\s*:\s*2[\s\S]*FIN TIME:"
# Updates outside plain sequential sweeps at finite temperature that run with several walkers on the host backend.
UPDATES = {"propose-s0": "Propose_S0 = .T.", "projector": "@first:Projector = .T.\n@first:Theta = 0.5",
           "global-moves": "Global_moves = .T.\nN_Global = 2", "global-tau": "Global_tau_moves = .T.\nN_Global_tau = 2"}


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
    build = said("walkers_builds", r"N_walkers > 1 is not supported \(yet\) in GPU=amd/intel builds with MPI, HDF5, STAB1/2/3 or LOG")
    plain = said("walkers_plain", r"N_walkers > 1 is not supported \(yet\) in GPU=amd/intel builds with these updates")
    if a.walkers_build == "open":
        scoped += [("walkers-builds", TWO, ON, "run", TWO_RUN, "walkers_builds"),
                   ("walkers-builds-off", TWO, OFF, "run", TWO_RUN, "walkers_builds"),
                   # Plain sweeps with Philox pass the early check too (it reads the settings before they are final).
                   ("walkers-philox", TWO, PHILOX, "run", RUNS, "walkers_builds,walkers_plain"),
                   # The resident route keeps its own refusal: the limit must not answer first.
                   ("walkers-plain-resident", TWO + "\n" + UPDATES["propose-s0"], RESIDENT, "stop",
                    r"Resident group: local action requires finite temperature and plain proposals", "walkers_plain")]
    else:
        scoped += [("walkers-builds", TWO, ON, "stop", build, "walkers_builds"),
                   ("walkers-builds-off", TWO, OFF, "stop", build, "walkers_builds")]
        plain = said("walkers_plain", build)        # the real backend gives the reason of the build first
    scoped += [("walkers-plain-" + kind, TWO + "\n" + update, ON, "stop", plain, "walkers_plain")
               for kind, update in UPDATES.items()]
    scoped.append(("walkers-plain-off", TWO + "\n" + UPDATES["propose-s0"], OFF, "stop", plain, "walkers_plain"))
    # With Philox the same limit answers before the start is accepted (the generator's own error line), not only
    # when the device is set up: a continuation must not rename its restart set first.
    scoped.append(("walkers-plain-philox", TWO + "\n" + UPDATES["propose-s0"], PHILOX, "stop", "ERROR: (Error: )?" + plain,
                   "walkers_plain"))
    if a.backend:
        return scoped
    # Plain sweeps run with the limit walkers_plain alone; the limit walkers stops every run with several walkers.
    if a.walkers_build != "open":
        scoped.append(("walkers-philox", TWO, PHILOX, "run", RUNS, "walkers_plain"))
    scoped += [("walkers-plain", TWO, ON, "run", TWO_RUN, "walkers_plain"),
               ("walkers-limit", TWO, OFF, "stop", said("walkers", ""), "walkers"),
               ("walkers-limit-philox", TWO, PHILOX, "stop", "ERROR: " + said("walkers", ""), "walkers")]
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
    ap.add_argument("--walkers-build", choices=("open", "refused"), required=True)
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
