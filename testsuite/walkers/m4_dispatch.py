#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Manager dispatch. Run one workstation stage or write one Slurm script, never submit it."""
import argparse
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

import m4_machine as machine
import rng_guard
from science_plan import require

B14 = {"build": 30, "declare-device": 15, "trial": 20, "device": 180}
MINUTES = dict(rng_guard.MINUTES, **B14, probe=5)
# Limits of an xpu-smi machine that follow a time measured there (#376 addendum of 2026-12-23: twice the measured
# time). Build: one ifx build with all test programs took 13 min, the two of the stage 26 min (jobs 581009, 581020).
# Trial and device: the step limits of this machine (science_suite.limits): S5 + 300 s, and their sum + 1200 s, the
# margins the declared 20 and 180 min have over the declared step limits. S5 has only its 432 text launches there.
XPU = {"build": 55, "trial": 93, "device": 300}
B13 = "ddd7fa9a187dd9daa2e1aa6260f4c8764d7d886a"
SETUP = {"nividia": ". ~/alf-gpu/env/nvhpc26_11.sh", "maksim": ". ~/alf-gpu-check/env/nvhpc.sh",
         # The modules of the SuperMUCNG2 case of configure.sh: a job's default MKL is another release than the build's.
         # "|| true": under set -e an unload of a module that is not loaded must not end the job.
         "supermuc-ng2": "module load slurm_setup cmake/3.30.0 git/2.47.0\n"
                         "module load intel/2025.3.0 intel-mpi/2021.15.0\nmodule unload intel-mkl || true\n"
                         "module load intel-mkl/2025.3.0\n"
                         "export PATH=/lrz/sys/spack/release/sles15.5/24.5.0/views/python/3.10.12-extended/bin:$PATH\n"
                         "export ALF_INTEL_AOT=pvc ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0 ZES_ENABLE_SYSMAN=1 "
                         "OMP_TARGET_OFFLOAD=MANDATORY\nunset ONEAPI_DEVICE_SELECTOR OMP_DEFAULT_DEVICE"}


def commit():
    return subprocess.check_output(["git", "-C", Path(__file__).resolve().parents[2], "rev-parse", "HEAD"],
                                   timeout=10, text=True).strip()


def stage_command(a, sha, fc="nvfortran", module=None):
    stage, pins = a.stage, a.pins
    if stage not in B14:
        if stage == "prepare":
            require(len(pins) == 1 and re.fullmatch("[0-9a-f]{40}", pins[0]), "need B11 merge commit")
            pins = [sha, *pins, B13]
        else:
            require(pins and re.fullmatch("[0-9a-f]{64}", pins[0]), "need published declaration digest")
            require(set(rng_guard.pins(pins[1:])) <= {"correctness", "calibrate", "run", "repeat", "profile"},
                    "unknown stage pin")
        return shlex.join(["bash", "work/testsuite/walkers/rng_rtx.sh", stage, *pins])
    require(not a.hdf5 if module else a.hdf5 and Path(a.hdf5).is_absolute(),
            "this machine takes HDF5 from its module, not from --hdf5" if module else "need absolute installed HDF5 root")
    if stage == "build":
        require(not pins, "build takes no pins")
        builder = "python3 -B dev/testsuite/walkers/science_build.py"
        return f"{builder} dev {sha} --rtx && {builder} dh {sha} --rtx"
    require(len(pins) == (4 if stage == "declare-device" else 5) and
            all(re.fullmatch("[0-9a-f]{40}", p) for p in pins[:3]) and
            all(re.fullmatch("[0-9a-f]{64}", p) for p in pins[3:]), "need B11 B13 DECL FREEZE [RTX_SHA]")
    command = ["python3", "-Bu", "dev/testsuite/walkers/science_suite.py", stage, "--keep", "acquisition",
               "--commit", sha, "--require-merged", *pins[:2], "--declaration", pins[2], "--freeze", pins[3]]
    if len(pins) == 5:
        command.extend(["--device-sha256", pins[4]])
    return 'export OMP_TARGET_OFFLOAD=MANDATORY\n' + shlex.join(command) + f' --compiler "$({fc} --version)"'


def job_folder(a, m):
    return a.job.resolve().parent if a.job else machine.folder(m) / "jobs"


def script(a, m, sha):
    stage = a.stage
    intel = machine.query(m) == "xpu-smi"
    minutes = XPU.get(stage, MINUTES[stage]) if intel else MINUTES[stage]
    seconds = 60 * minutes
    batch = m["access"] == "batch"
    if stage == "profile":
        machine.profile_tool(m)
    lines = ["#!/bin/bash"]
    if batch:
        # The Phase 2 environment is fixed here. Every job has a whole node: 112 cores, no card request, no QOS.
        require(not a.setup if intel else a.setup and "\n" not in a.setup,
                "this cluster has a fixed setup" if intel else "batch requires one --setup line")
        for key in ("account", "partition") + (() if intel else ("qos",)):
            value = getattr(a, key)
            require(value and re.fullmatch(r"[a-zA-Z0-9_.-]+", value), f"need --{key}")
            lines.append(f"#SBATCH --{key}={value}")
        if stage in ("run", "repeat", "profile"):
            require(a.seconds is not None, "pass the published calibration seconds")
            seconds = rng_guard.bound(stage, {stage: a.seconds}, m)
        cpus = 3 if stage == "prepare" else 2 if stage in ("build", "correctness", "calibrate", "run", "repeat", "profile") else 1
        cpus, extra = (112, ["#SBATCH --export=NONE", "#SBATCH --get-user-env", "#SBATCH --no-requeue"]) if intel else (cpus, [])
        limit = minutes if seconds == 60 * minutes else f"{seconds//3600:02}:{seconds//60%60:02}:{seconds%60:02}"
        # Only run and repeat have whole-cell timing windows (B15 section 5).
        if stage in ("run", "repeat"):
            lines.append("#SBATCH --exclusive")
        gpu = "gpu:1" if stage == "probe" else f"gpu:{machine.model(m)}:1"
        output = job_folder(a, m) / stage
        require(not re.search(r"[\s%]", str(output)), "invalid Slurm output path")
        lines += ["#SBATCH --nodes=1", "#SBATCH --ntasks=1", f"#SBATCH --output={output}.%j.out",
                  *([] if intel else [f"#SBATCH --gres={gpu}"]), f"#SBATCH --cpus-per-task={cpus}",
                  f"#SBATCH --time={limit}", *extra]
    else:
        require(not a.job, "workstation declaration cannot write a batch job")
    package, tree = ("b14", "dev") if stage in B14 else ("b15", "work")
    folder = machine.folder(m) if intel else "$HOME/" + machine.folder(m).name
    setup = a.setup or SETUP.get(m["host"])
    module = machine.hdf5(m)
    if module and stage in B14:
        # configure.sh links this module into dh. The job stops if it set no library folder. Its tools go into the
        # PATH for the check of the build and for the readers.
        setup += (f'\nmodule load {module}\n: "${{HDF5_LIBDIR:?the HDF5 module set no HDF5_LIBDIR}}"\n'
                  'export PATH="$(dirname "$HDF5_LIBDIR")/bin:$PATH"')
    lines += ["set -eo pipefail", "umask 077", f'cd "{folder}/gate/{package}-{sha}"']
    tool = f"python3 -B {tree}/testsuite/walkers/m4_machine.py"
    check = "timeout 10 " + tool
    # On Phase 2 the setup brings the python and selects the tile, so it comes before the first tool call.
    if stage == "probe":
        return "\n".join([*lines, *([setup, check + " --slurm"] if intel else [check + " --slurm", setup]),
                          f"exec timeout 30 {tool} probe {m['host']}", ""])
    lines += ["export M4_MACHINE=" + shlex.quote(json.dumps(m)), f"export M4_SECONDS={seconds}",
              *([setup, check] if intel else [check, setup]), "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1",
              "export PYTHONDONTWRITEBYTECODE=1"]
    if stage in ("prepare", "build") and not intel:
        # PGI configure also calls pgfortran in a child /bin/sh. All probes must use the same SDK.
        lines += ['bindir=$(mktemp -d "$PWD/compiler.XXXXXXXX")',
                  r'''printf '%s\n' '#!/bin/sh' 'exec nvfortran "$@"' >"$bindir/pgfortran"''',
                  'chmod 700 "$bindir/pgfortran"', 'export PATH="$bindir:$PATH"']
    cmd = stage_command(a, sha, machine.BUILD[machine.query(m)][2], module)
    if stage in B14:
        lines += [*([] if module else ["export ALF_HDF5_DIR=" + shlex.quote(a.hdf5)]),
                  'export TMPDIR="$PWD/tmp"', 'mkdir -p "$TMPDIR"',
                  f"exec timeout {seconds} bash -ec " + shlex.quote(cmd)]
    else:
        lines += ["exec " + cmd]
    return "\n".join(lines) + "\n"


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--machine", type=Path)
    source.add_argument("--cluster", choices=("julia2", "helma", *machine.QUERY), help="probe before declaration")
    parser.add_argument("--job", type=Path)
    for name in ("account", "partition", "qos", "setup", "hdf5"):
        parser.add_argument("--" + name)
    parser.add_argument("--seconds", type=int)
    parser.add_argument("stage", choices=MINUTES)
    parser.add_argument("pins", nargs="*")
    a = parser.parse_args(argv)
    if a.stage == "probe":
        require(a.cluster and not a.pins, "probe needs --cluster and no pins")
        m = dict(host=a.cluster, access="batch", **({"query": machine.QUERY[a.cluster]} if a.cluster in machine.QUERY else {}))
    else:
        require(a.machine, "need --machine")
        m = json.loads(a.machine.read_text())
        machine.model(m)
    body = script(a, m, commit())
    if m["access"] == "batch":
        if a.job:
            stream = a.job.open("x")
        else:
            jobs = job_folder(a, m)
            jobs.mkdir(parents=True, exist_ok=True)
            stream = tempfile.NamedTemporaryFile(mode="w", prefix=a.stage+"-", suffix=".sbatch", dir=jobs, delete=False)
            a.job = Path(stream.name)
        with stream:
            stream.write(body)
        print(a.job.resolve())
        return 0
    seconds = 60 * MINUTES[a.stage] + (600 if a.stage == "prepare" else 180)
    return subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "-o", "StrictHostKeyChecking=yes",
                           "-o", "ServerAliveInterval=20", "-o", "ServerAliveCountMax=4", m["host"], "bash -s"],
                          input=body, text=True, timeout=seconds).returncode


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except subprocess.TimeoutExpired:
        sys.exit(124)
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as exc:
        sys.exit(f"M4 refused: {exc}")
