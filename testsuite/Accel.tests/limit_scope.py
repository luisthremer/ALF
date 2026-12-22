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
import shutil
import subprocess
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
# What the individual route with several walkers was not run with: the other schemes of the local update, continuous
# fields (type 3), operators on more than one site. (parameters, acceleration file)
UNCHECKED = {"delayed": ("", '&ACCEL\ngpu_disable = .true.\nSequential_scheme = "delayed"\n/\n'),
             "submatrix": ("", '&ACCEL\nSequential_scheme = "submatrix"\n/\n'),
             "auto": ("", '&ACCEL\nSequential_scheme = "auto"\n/\n'),
             "continuous": ("\nContinuous = .T.", ON),
             "bonds": ('\nham_name = "Kondo"\nModel = "Kondo"\nLattice_type = "Bilayer_square"', ON)}
IMPORT = "\nRestart_import_configuration = .T."


def snapshot(d):
    """Every file of the run folder except the info files, as restart_philox.py compares folders."""
    found = {}
    for root, _, names in os.walk(d):
        for name in names:
            if name not in ("info", "info_git"):
                path = os.path.join(root, name)
                with open(path, "rb") as f:
                    found[os.path.relpath(path, d)] = f.read()
    return found


def launch(alf, exe, d, mpi, extra, accel, limits):
    with open(os.path.join(d, "parameters"), "w") as f:
        f.write(parameters_text(alf, extra))
    with open(os.path.join(d, "accel"), "w") as f:
        f.write(accel)
    e = dict(os.environ)
    if limits is not None:
        e["ALF_TEST_LIMITS"] = limits
    p = subprocess.run(mpi + [exe], cwd=d, capture_output=True, text=True, timeout=300, env=e)
    return p.returncode, p.stdout + p.stderr


def refused_start(alf, exe, work, mpi, a, kind, generator, regex):
    """A start the walker limit refuses changes no file: fresh, continuation of the run, import of its configuration.

    The refused run has two walkers and Propose_S0. With the test backend the first run has the same settings and no
    limit; a continuation then changes nothing but the limit. A backend with its own limits makes the first run
    with plain sweeps, so only the import, which may change settings, can follow it there.
    """
    name = "walkers-%s-%s" % (kind, generator)
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(alf, "Scripts_and_Parameters_files", "Start", "seeds")) as f:
        seeds = f.readlines()
    with open(os.path.join(d, "seeds"), "w") as f:
        f.writelines(seeds)
    accel = PHILOX if generator == "philox" else ON
    extra = TWO + "\n" + UPDATES["propose-s0"]
    why = []
    if kind != "fresh":
        # An import reads the set of a Philox run; a continuation goes on with the run of its own generator.
        rc, out = launch(alf, exe, d, mpi, TWO if a.backend else extra, PHILOX if kind == "import" else accel,
                         None if a.backend else "")
        if rc != 0:
            why.append("the first run failed, rc %d: %s" % (rc, " | ".join(out.strip().splitlines()[-3:])))
        if kind == "continuation" and generator == "fortran":      # plain checkpoints: what out_to_in.sh does
            for f in os.listdir(d):
                if f.startswith("confout_"):
                    os.rename(os.path.join(d, f), os.path.join(d, "confin_" + f[len("confout_"):]))
        if kind == "import":             # an import starts new statistics and new streams: no output, new seeds
            extra += IMPORT
            for f in os.listdir(d):
                if not f.startswith(("confout", "info")):
                    os.remove(os.path.join(d, f))
            with open(os.path.join(d, "seeds"), "w") as f:
                f.writelines(seeds[16:] + seeds[:16])
    with open(os.path.join(d, "parameters"), "w") as f:      # the inputs of the refused run are part of "before"
        f.write(parameters_text(alf, extra))
    with open(os.path.join(d, "accel"), "w") as f:
        f.write(accel)
    before = snapshot(d)
    if not why:
        rc, out = launch(alf, exe, d, mpi, extra, accel, None if a.backend else "walkers_plain")
        after = snapshot(d)
        if rc == 0 or not re.search(regex, out):
            why.append("rc %d, message %s: %s" % (rc, "found" if re.search(regex, out) else "missing",
                                                  " | ".join(l.strip() for l in out.strip().splitlines()
                                                             if "rror" in l or "limit" in l)[:200]))
        if after != before:
            changed = sorted(set(before) ^ set(after)) + sorted(n for n in before if n in after and before[n] != after[n])
            why.append("the refused run changed files: %s" % " ".join(changed[:8]))
    print("%-20s %s%s" % (name, "FAIL" if why else "ok", " (%s)" % "; ".join(why) if why else ""))
    return not why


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
    scoped += [("walkers-plain-" + kind, TWO + extra, accel, "stop", plain, "walkers_plain")
               for kind, (extra, accel) in UNCHECKED.items()]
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
    ap.add_argument("--mpiexec2", default="", help="launcher for two ranks: the starts that must change no file")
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
    # The walker limits answer before the start is accepted, for both generators: nothing is renamed, locked or written.
    # A backend that refuses several walkers in this build cannot make the first run: fresh starts only.
    refusal = r"ERROR: (Error: )?" + (r"N_walkers > 1 is not supported \(yet\) in GPU=amd/intel builds" if a.backend
                                      else r"test backend limit walkers_plain\b")
    kinds = ("fresh", "continuation", "import")
    if a.backend:
        kinds = ("fresh", "import") if a.walkers_build == "open" else ("fresh",)
    ranks = shlex.split(a.mpiexec2) if a.mpiexec2 and not a.backend else mpi
    for kind in kinds:
        for generator in ("fortran", "philox"):
            failed += not refused_start(alf, exe, a.work, ranks, a, kind, generator, refusal)
    print("FAILED: %d" % failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
