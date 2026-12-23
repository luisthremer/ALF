#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14 (#376) acquisition and B16 table. Each session occupies a new folder under --keep.
Declare inputs separately before controls, cpu, initial, device and ensemble, then report. --rehearse omits real offload and cannot earn credit.
"""
import argparse
import contextlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import threading
import time
import traceback
from pathlib import Path

import m4_machine as machine
import restart_matrix as matrix
import science_build as build
import science_device as device
import science_exact as exact
import science_plan as plan
import science_run as runner
import walker_reference as ref
from science_plan import require

ITEMS = ("finite temperature", "projector", "mixed updates", "complex equal and displaced bins", "signs",
         "counts", "width changes", "MPI layouts", "text and HDF5", "incompatibilities", "next words",
         "physical quantities", "split and cross-backend", "natural and forced", "negative controls",
         "denominators and production screen", "independent review")
LIMITS = {1: 900, 2: 3600, 3: 1800, 4: 1800, 5: 900, 6: 600}
# Step limits of an xpu-smi machine that follow a measured time (#376 addendum of 2026-12-23): twice the planned launches
# of the step times the measured time per launch with its card checks, never below the declared limit. Trial rehearsal
# 581116 on the Max 1550: 147 launches in 896.1 s, 6.1 s per launch. S3 has 376 launches, S5 has
# 432 there (its text rows, see unsupported).
XPU_LIMITS = {3: 4588, 5: 5271}
HDF5_REASON = ("not supported on this machine: the GPU=intel build refuses several walkers and Philox with HDF5 checkpoints "
               "(limits walkers_builds, philox_builds)")
NOT_TESTED = "HDF5 restart on the device NOT TESTED on this machine"


def limits():
    """The step limits of the declared machine, in seconds."""
    return {**LIMITS, **XPU_LIMITS} if machine.query() == "xpu-smi" else LIMITS


def launches():
    """The S5 launches of the declared machine, which a complete trial has."""
    return 432 if machine.query() == "xpu-smi" else 864


ROOT = Path(__file__).resolve().parents[2]


def unsupported(m=None):
    """The device rows that machine m (by default the job's own declaration) cannot run. They are not launched, and the
    report names each of them with HDF5_REASON."""
    if machine.query(m) != "xpu-smi":
        return {}
    return {k: v for k, v in inventory("device").items() if v["step"] == 5 and v["args"][0] == "hdf5"}


def catalog(phase, m=None):
    """The rows that a phase runs. Only the device and trial rows depend on the machine (see unsupported)."""
    if phase == "trial":
        return {k: v for k, v in catalog("device", m).items() if v["step"] == 5}
    refused = unsupported(m) if phase == "device" else {}
    return {k: v for k, v in inventory(phase).items() if k not in refused}


def inventory(phase):
    """Key -> generator, driver, positional arguments, acceptance items, device step."""
    rows = {}

    def add(key, driver, params, items, step=0):
        name = f"{rng}-{key}" if rng else key
        require(name not in rows, f"duplicate row {name}")
        rows[name] = dict(rng=rng, driver=driver, args=list(params), items=list(items), step=step)

    rng = None
    if phase == "ensemble":
        add("cohort", "cohort", (), (1, 4, 5, 6, 8, 12, 16))
        return rows
    if phase == "controls":
        for build in ("cpu", "mpi", "h5", "mh"):
            add(build, "ctest", (build,), (3, 5, 6, 9, 10, 11, 15))
        for build in ("dev", "dh"):
            add(build, "ctest", (build,), (3, 9, 10, 11, 15))
        add("fock", "fock", (), (1, 12))
        return rows
    for rng in plan.GENERATORS:
        if phase == "cpu":
            for case in ref.CASES:
                items = (2,) if case == "projector" else (3,) if case == "mixed" else (1,)
                add("a1-" + case, "a1", (case,), (*items, 4, 6, 7, 15))
            for name in exact.PROGRAMS:
                add("exact-" + name, "exact", (name,), (1, 5, 12, 15))
        if phase != "device":
            for fmt in matrix.FORMATS:
                for case in matrix.HOST:
                    extra = (2,) if case == "projector" else (3,) if case == "mixed" else (1,)
                    add(f"{fmt}-{case}", "split", (fmt, case), (*extra, 4, 5, 6, 7, 9, 11, 12, 13))
                if phase != "cpu":
                    continue
                for case in matrix.CROSS:
                    for n, m in matrix.LAYOUTS:
                        add(f"{fmt}-{case}-{n}to{m}", "mpi", (fmt, case, n, m), (4, 6, 8, 9, 11, 13))
                if rng == "fortran":
                    add(f"{fmt}-retain", "retain", (fmt, "mz1"), (9, 11, 13))
                if rng == "philox":
                    for mala in (False, True):
                        add(f"{fmt}-cache-mala-{mala}", "continuous", (fmt, "mz1", mala), (3, 4, 6, 9, 11, 13))
                for fault in (("import", "rng", "swap", "damage") if rng == "philox" else ("import", "rng")):
                    add(f"{fmt}-{fault}", "fault", (fmt, "mz1", fault), (9, 10, 15))
        if phase == "cpu":
            continue
        for mz in (True, False):
            for width in (1, 2, 4):
                add(f"free-{mz}-{width}", "free", (mz, width), (1, 4, 5, 12, 15), 1)
        for index in range(2):
            for width in (0, 1, 2, 4):
                add(f"ring-{index}-{width}", "ring", (index, width), (1, 5, 6, 12, 15), 2)
        for case in device.NATURAL:
            for mode in (1, 2, 4, "reverse", "perturb", "split"):
                add(f"natural-{case}-{mode}", "natural", (case, mode), (1, 4, 6, 7, 12, 14), 3)
            for width in (1, 2, 4):
                add(f"forced-{case}-{width}", "replay", (case, width), (4, 6, 12, 14, 15), 4)
        for fmt in matrix.FORMATS:
            for case in matrix.CROSS:
                for route in ("HH", "DD", "HD", "DH"):
                    add(f"{fmt}-{case}-{route}", "cross", (fmt, case, route), (4, 5, 6, 7, 9, 11, 12, 13), 5)
                for route in ("HD", "DH"):
                    add(f"forced-{fmt}-{case}-{route}", "forced_cross", (fmt, case, route), (9, 11, 13, 14), 5)
    return dict(sorted(rows.items(), key=lambda item: item[1]["step"]))


def dispatch(args, root, row, diag=False):
    driver, rng, params = row["driver"], row["rng"], row["args"]
    if driver == "cohort":
        binary, mpi = args.cpu / "Prog/ALF.out", args.mpi / "Prog/ALF.out"
        cohort = root / runner.DRY if args.rehearse else root
        shutil.copytree(args.keep / "declaration/cohort", cohort, dirs_exist_ok=True)
        require(cohort_hashes(cohort) == args.frozen["cohort"], "changed cohort copy")
        if args.rehearse:
            result = runner.rehearse(args.repo, binary, mpi, root)
        else:
            runner.run_cells(args.repo, binary, root)
            runner.controls(args.repo, binary, root)
            ledger = root / "ledger.json"
            result = runner.analysis.analyse(json.loads(ledger.read_text()), root,
                                             plan.seed_map(plan.read_seeds(args.repo)), runner.sha(ledger))
        matrix.write_json(root / "screen.json", result)
        require(result["verdict"] == "PASS", result["verdict"])
        return
    if driver == "ctest":
        build = getattr(args, params[0])
        names = ["philox-owners"]
        if build in (args.dev, args.dh):
            names.append("restart-philox-device")
            if build == args.dev:
                names.append("walkers-mixed-restore")
        else:
            names.extend("restart-" + key for key in ("preflight", "steps", "import", "philox"))
            names.extend("walkers-observables-" + key for key in
                         ("controls", "ownership", "order", "empty-rank", "global-only", "no-updates"))
            names.extend(["walkers-rng-state", "walkers-saved-seed",
                          "philox-owners-mpi" if build in (args.mpi, args.mh) else "walkers-progress"])
        if build == args.cpu:
            names.extend(["mala-measurement-cache", "mala-measurements", "mala-restart", "mala-restart-exact",
                          "mala-cache-identity", "walkers-continuous", "walkers-controls", "walkers-probe-controls",
                          "science-controls", "science-plan", "science-runner", "science-analysis-selftest",
                          "science-v2-decode"])
        cmd = ["ctest", "--test-dir", build / "testsuite/check", "-V", "-R", "^(" + "|".join(names) + ")$"]
        rc = runner.command(cmd, root, 5400)
        log = (root / "stdout").read_text()
        passed = re.findall(r"Test +#\d+: (\S+) +[.]+ +Passed ", log)
        matrix.write_json(root / "checks.json", dict(command=list(map(str, cmd)), planned=names, passed=passed, exit=rc))
        require(rc == 0 and sorted(passed) == sorted(names), f"{params[0]} CTest missing or failed, rc={rc}")
        return
    if driver == "fock":
        require(runner.command([sys.executable, args.repo / "testsuite/Exact.tests/ref_hubbard_fock.py",
                                "--check"], root, 300) == 0, "Fock vs enumeration")
        return
    if driver == "exact":
        return exact.exact(args, root, rng, *params)
    if driver in ("split", "mpi", "retain", "fault", "cross", "forced_cross", "continuous"):
        fmt, label, *extra = params
        run = matrix.Run(args, root, rng, ref.CASES[label], fmt, diag=diag)
        if driver in ("cross", "forced_cross"):
            return getattr(device, driver)(run, *extra)
        if driver == "continuous":
            return matrix.continuous(run, *extra)
        if driver == "fault":
            return matrix.incompatible(run, *extra)
        return matrix.host_split(run, extra, driver == "retain")
    case = ref.CASES[params[0]] if driver in ("a1", "natural", "replay") else None
    run = matrix.Run(args, root, rng, case, first=1241 if args.rehearse else 151, diag=diag)
    if driver == "a1":
        return matrix.a1(run)
    if driver in ("free", "ring"):
        return getattr(device, driver)(run, *params)
    return getattr(device, driver)(run, params[1])


class Infrastructure(Exception):
    pass


def offload(info):
    if not (re.search(r"GPU execution observed .*target=device ", info) and
            re.search(r"GPU work stabilise calls=[1-9]\d* width=\d+ offload_width=[1-9]", info)):
        raise Infrastructure("no observed device kernel")


def rtx(ended=None, expected=None):
    """Only a just-reaped child gets a bounded accounting delay. Never launch while busy."""
    def query(field):
        try:
            return subprocess.check_output(["nvidia-smi", *machine.selector(), "--query-" + field, "--format=csv,noheader,nounits"],
                                           timeout=15, text=True).strip()
        except (OSError, subprocess.SubprocessError) as exc:
            raise Infrastructure(str(exc)) from exc

    until = time.monotonic() + 2.0
    while True:
        started = time.monotonic()
        intel = machine.query() == "xpu-smi"
        if intel:
            try:
                card, pids = machine.xpu_line()
            except ValueError as exc:
                raise Infrastructure(str(exc)) from exc
        else:
            card = query("gpu=name,uuid,driver_version,utilization.gpu")
            pids = query("compute-apps=pid").splitlines()
        until += time.monotonic() - started  # Query time still counts against the step deadline.
        fields = [v.strip() for v in card.split(",")]
        if ("\n" in card or len(fields) != 4 or not fields[0]
                or not (machine.XUUID.fullmatch(fields[1]) if intel else fields[1].startswith("GPU-"))
                or not re.fullmatch(r"[A-Za-z0-9_.]+" if intel else r"[0-9.]+", fields[2])
                or not re.fullmatch(r"\d{1,3}", fields[3]) or int(fields[3]) > 100):
            raise Infrastructure(f"wrong or unreadable GPU {card}")
        idle = ", ".join(fields[:3] + ["0"])
        if expected is not None and idle != expected:
            raise Infrastructure("GPU identity changed")
        expected = idle
        if pids and (ended is None or pids != [str(ended)]):
            raise Infrastructure(f"foreign or unreadable GPU process list {pids}")
        if ended is not None and time.monotonic() >= until:
            raise Infrastructure(f"GPU did not settle {card} {pids}")
        if not pids and fields[3] == "0":
            return idle
        if ended is None:
            raise Infrastructure(f"busy GPU {card}")
        time.sleep(0.1)


def watch_board(done, found):
    """Positive control of the trial on an xpu-smi machine: poll the watched board until it lists a process of this
    command. The guard itself looks only between the launches."""
    while not done.wait(1.0):
        if machine.xpu_own(os.getpid()):
            found.append(True)
            return


def device_lock(resources, m):
    import fcntl
    from rng_bench import CPU_LIMIT
    from rng_monitor import require_idle
    lock = resources.enter_context((machine.folder(m) / "gpu.lock").open("a"))
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    place = machine.bind(m)
    expected = machine.check(m, place) + ", 0"
    rtx(expected=expected)
    require_idle(CPU_LIMIT)
    return rtx(expected=expected)


def configure(args):
    args.repo = ROOT
    for name in build.BUILDS:
        setattr(args, name, args.builds.resolve() / name)
    args.guard = None
    args.target = "device" if args.phase == "trial" else args.phase
    if args.target in ("cpu", "initial", "device"):
        probe = (args.cpu if args.phase == "cpu" else args.dev) / "testsuite/check"
        paths = (probe / "Lowrank.tests/walkers-seed-layout", probe / "GPU.tests/resident-seed-layout")
        args.seed_probe = next(p for p in paths if p.is_file())


def pins(args):
    files = []
    builds = ("dev", "dh") if args.phase in ("initial", "device", "trial") else ("cpu", "mpi", "h5", "mh")
    if args.phase == "controls":
        builds += ("dev", "dh")
    if args.phase == "ensemble":
        builds = ("cpu", "mpi")
    for name in builds:
        base = getattr(args, name)
        files.append(base / "Prog/ALF.out")
        if args.phase != "ensemble":
            files.append(base / "testsuite/check/Lowrank.tests/restart-seed")
        if name in ("h5", "mh", "dh"):
            files.append(base / "testsuite/check/Prog.tests/restart-h5tool")
        if name == "dev":
            files.append(base / "testsuite/check/GPU.tests/resident-reverse")
    if hasattr(args, "seed_probe"):
        files.append(args.seed_probe)
    if args.phase in ("cpu", "initial"):
        files.append(args.decoder.resolve())
    if args.phase in ("cpu", "initial", "device", "trial"):
        files.append(Path(matrix.v2.h5tool()).resolve())
    if not args.rehearse:
        for repo in [args.repo] + [getattr(args, b) for b in builds]:
            git = runner.real_git(repo)
            runner.check_tree(git, args.commit)
            runner.merged(git, args.commit, args.require_merged)
    pinned = {str(p): runner.sha(p) for p in files}
    for name in builds:
        base = getattr(args, name)
        if not args.rehearse:
            path = base.parent / (name + "-build.json")
            receipt = json.loads(path.read_text())
            allocation = receipt["allocation"] if args.target == "device" else None
            if allocation is not None:
                require(allocation == getattr(args, "build_card", allocation), "different cards in one build")
                args.build_card = allocation
            require(receipt == build.receipt(base, args.commit, args.target == "device", allocation),
                    f"{base}: stale binary or wrong build")
            pinned[str(path)] = runner.sha(path)
        if args.phase == "controls":
            pinned.update(build.inventory(base))
    return pinned


def scripts():
    files = [p for d in ("walkers", "Exact.tests", "Prog.tests", "GPU.tests", "Lowrank.tests", "MALA.tests")
             for p in (ROOT / "testsuite" / d).glob("*.py")]
    files += [ROOT / "Scripts_and_Parameters_files/Start" / p for p in ("parameters", "seeds")]
    return {str(p.relative_to(ROOT)): runner.sha(p) for p in sorted(files)}


CPU_PHASES = ("controls", "cpu", "initial", "ensemble")


def cohort_hashes(root):
    paths = [root / "ledger.json"] if (root / "ledger.json").is_file() else []
    paths.extend(p for p in (root / "inputs").rglob("*") if p.is_file())
    return {str(p.relative_to(root)): runner.sha(p) for p in sorted(paths)}


def phase_plan(args):
    trial = args.phase == "trial"
    site = dict(host=platform.node())
    if args.target == "device":
        m = machine.current()
        args.lock = machine.folder(m) / "gpu.lock"
        site = dict(machine=m)
        if m["access"] == "ssh":
            site.update(host=platform.node(), gpu=f"{m['card']}, {m['uuid']}, {m['driver']}, 0")
    return dict(**site, phase=args.phase, commit=args.commit, require_merged=args.require_merged,
                compiler=args.compiler, rehearsal=args.rehearse or trial,
                files=pins(args), scripts=scripts(), rows=catalog(args.phase), seeds=seed_book(args.rehearse or trial))


def declaration(args):
    """Verify the published CPU package on both machines, including before the first controls."""
    root = args.keep / "declaration"
    path = root / "manifest.json"
    require(path.is_file() and runner.sha(path) == args.freeze, "missing or changed declaration")
    frozen = json.loads(path.read_text())
    require(frozen["commit"] == args.commit and frozen["require_merged"] == args.require_merged
            and frozen["rehearsal"] is args.rehearse, "wrong declaration")
    require("ledger.json" in frozen["cohort"] and cohort_hashes(root / "cohort") == frozen["cohort"],
            "changed cohort ledger or inputs")
    if not args.rehearse:
        git = runner.real_git(root)
        require(re.fullmatch("[0-9a-f]{40}", args.declaration or "") and
                Path(git("rev-parse", "--show-toplevel")) == root, "need dedicated declaration commit")
        runner.check_tree(git, args.declaration)
        tracked = set(git("ls-files", "-z").split("\0"))
        require({"manifest.json", *("cohort/" + p for p in frozen["cohort"])} <= tracked,
                "uncommitted ledger or inputs")
    return frozen


def declare(args):
    """Write all pins before any seed probe, ALF, or CTest. Never refresh an existing declaration."""
    device_site = args.phase == "declare-device"
    if device_site:
        require(not args.rehearse, "no device in rehearsal")
        m = declaration(args)["machine"]
        require(m == machine.current(), "wrong machine for CPU declaration")
        path = args.keep / "rtx.json"
        phases = ("device", "trial")
        frozen = dict(freeze=args.freeze, declaration=args.declaration, machine=m)
    else:
        if not args.rehearse:
            require(args.machine, "machine declaration required")
            m = json.loads(args.machine.read_text())
            machine.model(m)
        root = args.keep / "declaration"
        root.mkdir(parents=True)
        path = root / "manifest.json"
        phases = CPU_PHASES
        frozen = dict(commit=args.commit, require_merged=args.require_merged, rehearsal=args.rehearse)
        if not args.rehearse:
            frozen["machine"] = m
    frozen["plans"] = {}
    for phase in phases:
        args.phase = phase
        configure(args)
        frozen["plans"][phase] = phase_plan(args)
        if hasattr(args, "seed_probe"):
            del args.seed_probe
    if device_site:
        frozen["stage_cards"] = {"build": args.build_card, "declare-device": machine.allocation(m)}
    else:
        runner.make_ledger(args.repo, args.cpu / "Prog/ALF.out", args.mpi / "Prog/ALF.out", root / "cohort",
                           args.commit, args.compiler, required=args.require_merged, rehearsal=args.rehearse)
        frozen["cohort"] = cohort_hashes(root / "cohort")
    matrix.write_json(path, frozen)
    print(runner.sha(path), path)


def frozen_phase(args, phase):
    if phase in ("device", "trial"):
        path = args.keep / "rtx.json"
        require(runner.sha(path) == args.device_sha256, "wrong device declaration")
        frozen = json.loads(path.read_text())
        require(frozen["freeze"] == args.freeze and frozen["declaration"] == args.declaration, "wrong CPU package")
        m = args.frozen["machine"]
        plan = frozen["plans"][phase]
        require(frozen["machine"] == plan["machine"] == m, "wrong declared GPU")
        cards = frozen["stage_cards"]
        require(set(cards) == {"build", "declare-device"}, "wrong build or declaration inventory")
        machine.check(m, cards["build"])
        gpu = machine.check(m, cards["declare-device"])
        if m["access"] == "ssh":
            require(plan["gpu"] == gpu + ", 0", "wrong declared GPU")
    else:
        frozen = args.frozen
        if not args.rehearse:
            machine.model(frozen["machine"])
    return frozen["plans"][phase]


def device_card(args, book, phase):
    plan = frozen_phase(args, phase)
    require(book["freeze"] == args.freeze and book["declaration"] == args.declaration
            and book["device_sha256"] == args.device_sha256 and book["offload"] == "MANDATORY"
            and all(book[k] == v for k, v in plan.items()), "wrong device pins")
    place = book.get("allocation")
    gpu = machine.check(plan["machine"], place)
    require(book["host"] == place["node"] and book["gpu"] == gpu + ", 0", "wrong stage GPU")
    return place


def check_binaries(args, row):
    """Recheck the declared files used by this row, including helper programs invoked by CTest."""
    for name, digest in args.pinned.items():
        path = Path(name)
        if row["driver"] == "ctest" and getattr(args, row["args"][0]) not in path.parents:
            continue
        if not path.is_file() or runner.sha(path) != digest:
            raise Infrastructure(f"stale or foreign binary/input {path}")


def check_launches(root, files, commit):
    for path in root.rglob("launch.json"):
        launch = json.loads(path.read_text())
        argv = launch["argv"]
        binary = argv[-2] if argv[-1] == "next" else argv[-1]
        require(files.get(binary) == launch["binary"], f"undeclared binary {binary}")
        if commit and json.loads((path.parent / "exit.json").read_text())["status"] == 0:
            runner.analysis.check_commit((path.parent / "info").read_text(), commit)


def run_row(args, directory, key, row, diag=False):
    if hasattr(args, "pinned"):
        check_binaries(args, row)
    root = directory / key
    root.mkdir()
    error = None
    with (root / "log").open("x") as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        try:
            dispatch(args, root, row, diag)
        except Infrastructure:
            raise
        except Exception as exc:
            traceback.print_exc()
            error = f"{type(exc).__name__}: {exc}"
    if hasattr(args, "pinned"):
        try:
            check_launches(root, args.pinned, args.commit)
        except (ValueError, KeyError, OSError) as exc:
            raise Infrastructure(str(exc)) from exc
    result = dict(key=key, passed=error is None, reason=error, diagnostic=diag,
                  files={str(f.relative_to(root)): runner.sha(f) for f in root.rglob("*") if f.is_file()})
    matrix.write_json(root / "result.json", result)
    print(key, error or "PASS", flush=True)
    return result["passed"]


def seed_book(rehearse):
    """1-based Start lines in logical ID order, shared only by paired paths."""
    seeds = plan.read_seeds(ROOT)
    a, b, c = (1241, 1251, 1261) if rehearse else (151, 101, 161)
    lines = {"a1_and_resident": [a+3, a+2, a+1, a], "perturb": [a+3, a+4, a+1, a],
             "matrix": [b+3, b+2, b+1, b], "import": [b+8, b+7, b+6, b+5], "hmc_cache": [b], "exact": [c]}
    return {key: dict(lines=ids, seeds=[seeds[i-1] for i in ids]) for key, ids in lines.items()}


def control_group(args, directory, rows):
    return [key for key, row in rows.items() if not run_row(args, directory, key, row)]


def acquire(args):
    with contextlib.ExitStack() as resources:
        return acquire_phase(args, resources)


def acquire_phase(args, resources):
    args.frozen = declaration(args)
    declared = frozen_phase(args, args.phase)
    configure(args)
    actual = phase_plan(args)
    require(actual == declared, "changed binary, host, or phase declaration")
    args.pinned = declared["files"]
    trial = args.phase == "trial"
    gpu = args.target == "device"
    if gpu:
        require(not args.rehearse and args.lock and os.environ.get("OMP_TARGET_OFFLOAD") == "MANDATORY",
                "device acquisition requires the manager's lock and mandatory offload")
        require(not any("NOTIFY" in k for k in os.environ), "disable NOTIFY")
        card = device_lock(resources, declared["machine"])
    if hasattr(args, "seed_probe"):
        args.layout = ref.seed_layout(args.seed_probe)
        if not gpu:
            args.reader = matrix.review_reader(args.decoder)
    directory = args.keep / args.phase
    directory.mkdir(parents=True)
    rows = catalog(args.phase)
    metadata = dict(**actual, command=sys.argv, start=time.time(), freeze=args.freeze, declaration=args.declaration)
    if gpu:
        metadata.update(device_sha256=args.device_sha256, gpu=card, offload="MANDATORY", host=platform.node(),
                        allocation=machine.allocation(actual["machine"]), lock=str(args.lock.resolve()), limits=limits())
    matrix.write_json(directory / "plan.json", metadata)
    problems = []
    failed = []
    step = -1
    observed = False

    def observe(info):
        nonlocal observed
        offload(info)
        observed = True

    if args.rehearse and args.phase == "controls":
        # Separate build trees. One serial job alongside at most four MPI ranks.
        from concurrent.futures import ProcessPoolExecutor
        mpi = {k: rows[k] for k in ("mpi", "mh")}
        serial = {k: rows[k] for k in ("dev", "dh", "h5", "fock", "cpu")}
        require(set(mpi) | set(serial) == rows.keys(), "control inventory")
        with ProcessPoolExecutor(max_workers=1) as pool:
            other = pool.submit(control_group, args, directory, mpi)
            problems = control_group(args, directory, serial) + other.result()
    args.offload = observe

    def guard(ended=None):
        if time.monotonic() > deadline:
            raise Infrastructure(f"S{step} timeout")
        rtx(ended, metadata["gpu"])
        seconds = deadline - time.monotonic()
        if seconds <= 0:
            raise Infrastructure(f"S{step} timeout")
        return seconds

    done, own, watcher = threading.Event(), [], None
    if trial and machine.query() == "xpu-smi":
        watcher = threading.Thread(target=watch_board, args=(done, own), daemon=True)
        watcher.start()
    for key, row in rows.items():
        if args.rehearse and args.phase == "controls":
            continue
        if gpu and row["step"] != step:
            if step != -1:
                guard()
            if step == 1 and not observed:
                raise Infrastructure("S1 did not demonstrate offload")
            step = row["step"]
            deadline = time.monotonic() + limits()[step]
            args.guard = guard
        if not run_row(args, directory, key, row):
            problems.append(key)
            if gpu and not trial and (row["driver"] != "ring" or row["args"][1]):
                failed.append(key)
    if trial:
        guard()
        if watcher:
            done.set()
            watcher.join(30)
            machine.seen(own, "trial")  # the first B14 stage on the card
        count = sum(1 for _ in directory.rglob("launch.json"))
        elapsed = time.monotonic() - (deadline - limits()[5])
        print(f"NOT-DATA S5 {elapsed:.3f}s {count} launches", flush=True)
        require(observed and count == launches() and elapsed <= limits()[5], "incomplete S5 trial")
    elif gpu:
        guard()
        step = 6
        deadline = time.monotonic() + limits()[step]
        for key in failed:
            run_row(args, directory, "diag-" + key, rows[key], True)
        if failed:
            guard()
    require(pins(args) == metadata["files"] and scripts() == metadata["scripts"], "changed acquisition inputs")
    matrix.write_json(directory / "end.json", dict(failed=problems, diagnostics=failed, end=time.time(),
                      plan=runner.sha(directory / "plan.json"),
                      results={k: runner.sha(directory / k / "result.json") for k in
                               [*rows, *("diag-" + k for k in failed)]}))
    print(args.phase, len(rows), "failed", len(problems))
    return int(bool(problems))


def score(root, key, digest, diagnostic=False):
    result = root / key / "result.json"
    require(runner.sha(result) == digest, "changed result")
    value = json.loads(result.read_text())
    require(value["key"] == key and value["diagnostic"] is diagnostic, "diagnostic or other key")
    require("log" in value["files"], "no log")
    found = {str(f.relative_to(result.parent)) for f in result.parent.rglob("*") if f.is_file() and f != result}
    require(found == set(value["files"]), "evidence inventory changed")
    for name, expected in value["files"].items():
        require(runner.sha(result.parent / name) == expected, f"changed evidence {name}")
    return value


LIMITATIONS = {
    "Type 4 fields with Fortran or Philox (SELF only, no exact reference)": [1, 4, 6, 7, 12, 15],
    "MPI resident execution": [8, 13],
    "Device projector": [2, 13],
    "Device mixed and continuous updates": [3, 13],
    "Legacy per-owner counters and cache identity": [6, 9],
    "Independent projector reference": [2, 12],
    "Independent non-unit sign reference": [5, 12],
    "Philox separate process preserving a nonzero ID (MPI 4x1 is SELF)": [8, 12],
}


def category(error):
    if not error:
        return None
    if any(t in error for t in ("stream corruption", "wrong stream", "stream cursor", "stream owner")):
        return "stream"
    if "trajectory divergence" in error:
        return "trajectory"
    if any(token in error.lower() for token in ("physical", "weight", "acceptance", "precision",
                                                "nonfinite", "outside predeclared", "mismatch", "exceeds")):
        return "numerical"
    return "other"


def paired(rows):
    """Align only runs using the same seeds, route, width and forcing schedule."""
    outcomes = {r["key"]: (category(r["failure"]) or "PASS") if r["attempted"] else "missing" for r in rows}
    pairs = []
    for key, forced in outcomes.items():
        if "-forced-" not in key:
            continue
        natural = key.replace("-forced-", "-" if key.endswith(("-HD", "-DH")) else "-natural-", 1)
        pairs.append(dict(natural_key=natural, forced_key=key,
                          natural=outcomes.get(natural, "missing"), forced=forced))
    return pairs


def reduced_failure(root, row, reason):
    """Only mark completed statistical decisions. Missing evidence and harness failures stay distinct."""
    if row["driver"] == "ring":
        return reason.startswith("ValueError: ring outside predeclared band ")
    if row["driver"] == "cohort":
        return reason == "ValueError: NOT-DATA INSUFFICIENT PRECISION"
    if row["driver"] != "exact" or row["args"][0] in ("free", "mu", "beta"):
        return False
    if reason != f'ValueError: {row["args"][0]} exited 1, see stdout and stderr':
        return False
    lines = (root / "stdout").read_text().splitlines()
    return bool(lines and not (root / "stderr").read_bytes() and
                (lines[-1] == "FAIL" or lines[-1].endswith(": NOT DETECTED")))


def table(root, rows, rehearsal, diagnostics, cards, refused):
    """B16 uses the complete inventory. Diagnostic successes never enter the default totals. The rows refused on the
    declared machine are listed as unsupported, one by one, and are in no other count. Every item that lost such rows
    says NOT_TESTED with their number in its file and behind its verdict in the table. limits.json says it once, with
    the number of all such rows and the list of these items. The verdict itself is the one of the rows that ran."""
    unsupported_items = {**LIMITATIONS, **{f"device/{k}: {HDF5_REASON}": v["items"] for k, v in refused.items()}}
    lost = {i: sum(i in v["items"] for v in refused.values()) for i in range(1, len(ITEMS) + 1)}
    untested = ["declared machine"] if rehearsal else []
    if refused:
        untested.append(f"{NOT_TESTED}: {len(refused)} rows not supported, items " +
                        ", ".join(f"A{i}" for i, n in lost.items() if n))
    failures = {name: [] for name in ("missing", "stream", "trajectory", "numerical", "other")}
    for row in rows:
        error = row["failure"]
        if error:
            kind = category(error) if row["attempted"] else "missing"
            failures[kind].append(row)
    matrix.write_json(root / "failures.json", failures)
    matrix.write_json(root / "diagnostics.json", diagnostics)
    matrix.write_json(root / "paired.json", paired(rows))
    matrix.write_json(root / "limits.json", dict(unsupported=unsupported_items, hardware_untested=untested,
                      prior=["G7/G9", "#357", "RG14", "MG11"], interpretation=runner.analysis.NOTE))
    label = "NOT-DATA" if rehearsal else "B16"
    bad = False
    with (root / (label + ".tsv")).open("x") as out:
        print("mode", "item", "name", "evidence", "planned", "attempted", "passed", "failed", "missing",
              "unsupported", *(["reduced_stat_fail", "other_fail"] if rehearsal else ["stage_cards"]), "status", sep="\t", file=out)
        for i, name in enumerate(ITEMS, 1):
            part = [r for r in rows if i in r["items"]]
            attempted = sum(r["attempted"] for r in part)
            passed = sum(not r["failure"] and r["attempted"] for r in part)
            limits = [k for k, ids in unsupported_items.items() if i in ids]
            evidence = f"A{i}.json"
            note = f"{NOT_TESTED}: {lost[i]} rows not supported" if lost[i] else None
            matrix.write_json(root / evidence, dict(required=part, unsupported=limits, **({"not_tested": note} if note else {})))
            verdict = "PASS" if part and passed == len(part) else "FAIL"
            bad |= verdict == "FAIL"
            status = f"{verdict}, {note}" if note else verdict
            reduced = sum(bool(r.get("reduced_stat_fail")) for r in part)
            split = (reduced, attempted-passed-reduced) if rehearsal else (json.dumps(cards, sort_keys=True),)
            fields = (f"A{i}", name, evidence, len(part), attempted, passed, attempted-passed,
                      len(part)-attempted, len(limits), *split, status)
            print(label, *fields, sep="\t", file=out)
            print(*fields)
    return int(bad)


def report(args):
    rows, diagnostics = [], []
    cards = {}
    phases = list(CPU_PHASES)
    try:
        args.frozen = declaration(args)
    except (ValueError, OSError, KeyError, TypeError) as exc:
        args.frozen = None
        print("Invalid declaration", exc)
    if not args.rehearse:
        phases.append("device")
    # The report may run on another computer: the frozen declaration names the machine. Without one no row is excused.
    m = (args.frozen or {}).get("machine", {})
    invalid = (ValueError, KeyError, TypeError, OSError)
    for phase in phases:
        root = args.keep / phase
        wanted = catalog(phase, m)
        issue = None
        try:
            book = json.loads((root / "plan.json").read_text())
            end = json.loads((root / "end.json").read_text())
            require(end["plan"] == runner.sha(root / "plan.json") and book["rows"] == wanted and
                    book["phase"] == phase and book["rehearsal"] == args.rehearse and book["commit"] == args.commit
                    and book["seeds"] == seed_book(args.rehearse) and book["scripts"] == scripts()
                    and book["require_merged"] == args.require_merged, "wrong ledger")
            require(args.frozen is not None, "invalid declaration")
            declared = frozen_phase(args, phase)
            if phase == "device":
                trial = args.keep / "trial"
                require(json.loads((trial / "end.json").read_text())["plan"] == runner.sha(trial / "plan.json"),
                        "changed trial plan")
                cards = json.loads((args.keep / "rtx.json").read_text())["stage_cards"]
                cards["trial"] = device_card(args, json.loads((trial / "plan.json").read_text()), "trial")
                cards["device"] = device_card(args, book, phase)
            else:
                require(book["freeze"] == args.freeze and book["declaration"] == args.declaration and
                        all(book[k] == v for k, v in declared.items()), "changed host, binaries or declaration")
            if phase == "ensemble":
                cohort = root / "cohort"
                if args.rehearse:
                    cohort /= runner.DRY
                require(cohort_hashes(cohort) == args.frozen["cohort"], "changed cohort copy")
            extra = ["diag-" + k for k in end["diagnostics"]]
            require(set(end["results"]) == set(wanted) | set(extra), "result inventory")
            for key in extra:
                require(phase == "device" and key[5:] in wanted, "unexpected diagnostic")
                check_launches(root / key, declared["files"], args.commit)
                value = score(root, key, end["results"][key], diagnostic=True)
                diagnostics.append(dict(key=key, passed=value["passed"], reason=value["reason"],
                                        file=f"device/{key}/result.json"))
        except invalid as exc:
            issue = str(exc) or "invalid ledger"
        for key, row in wanted.items():
            error = issue
            reduced = False
            path = root / key / "result.json"
            if not error:
                try:
                    check_launches(root / key, declared["files"], args.commit)
                    value = score(root, key, end["results"][key])
                    require(value["passed"] is (key not in end["failed"]), "outcome disagrees with ledger")
                    if not value["passed"]:
                        error = value["reason"] or "failed"
                        reduced = args.rehearse and reduced_failure(root / key, row, error)
                except invalid as exc:
                    error = str(exc) or "invalid evidence"
            rows.append(dict(key=phase + "/" + key, items=row["items"], attempted=path.exists(), failure=error,
                             file=str(path.relative_to(args.keep)), reduced_stat_fail=reduced))
    rows.append(dict(key="independent-review", items=[17], attempted=False, failure="owner review outstanding",
                     file="independent-review"))
    return table(args.keep, rows, args.rehearse, diagnostics, cards, unsupported(m))


def walker_check(args):
    """Stand-alone checks. They do not produce a session ledger or earn acquisition credit."""
    require(args.a1 != bool(args.resident_check) and not (args.baseline_exe or args.scenarios or args.refused_build
            or args.resident_debug or args.mixed_restore or args.resident_lattice), "choose A1 or a resident check")
    require(not args.a1 or not (args.gpu_build or args.resident), "B14 A1 uses the CPU text build")
    rng = args.rng or "fortran"
    require(not args.a1 or rng != "philox" or args.mpi_exe, "Philox A1 requires --mpi-exe for MPI 4x1")
    require(not args.resident_check or args.resident == "initial", "use science_suite device for locked offload")
    args.phase = "cpu" if args.a1 else "initial"
    args.repo = Path(args.repo).resolve()
    args.target = args.phase
    args.guard = None
    require(args.seed_probe, "--seed-probe is required")
    args.layout = ref.seed_layout(args.seed_probe)
    args.exe_override = Path(args.exe).resolve()
    args.cpu = args.dev = args.exe_override.parents[1]
    args.mpi_override = Path(args.mpi_exe).resolve() if args.mpi_exe else None
    args.mpi = args.mpi_override.parents[1] if args.mpi_override else None
    args.keep = Path(args.work).resolve()
    args.keep.mkdir(parents=True, exist_ok=True)
    choice = "a1" if args.a1 else {"exact": "free", "statistics": "ring"}.get(args.resident_check, args.resident_check)
    selected = {k: v for k, v in catalog(args.phase).items() if v["driver"] == choice and v["rng"] == rng}
    require(selected, "empty selection")
    require(choice != "natural" or args.resident_reverse, "missing --resident-reverse")
    results = [run_row(args, args.keep, key, row) for key, row in selected.items()]
    require(all(results), "failed B14 checks")


def controls():
    import tempfile
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        try:
            score(root, "missing", "")
        except FileNotFoundError:
            print("Detected missing evidence")
        else:
            raise ValueError("missed missing evidence")
        folder = root / "default"
        folder.mkdir()
        result = folder / "result.json"
        matrix.write_json(result, dict(key="diag-default", diagnostic=True, passed=True))
        matrix.v2.rejected("diagnostic substitution", lambda: score(root, "default", runner.sha(result)), "diagnostic")
    for phase in ("cpu", "initial", "device", "ensemble"):
        require(catalog(phase), "empty inventory")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=(*CPU_PHASES, "declare", "declare-device", "device", "trial", "report"))
    parser.add_argument("--keep", type=Path, required=True)
    parser.add_argument("--builds", type=Path, default=Path.cwd())
    parser.add_argument("--decoder", type=Path, default=Path("decode.py"))
    parser.add_argument("--compiler")
    parser.add_argument("--machine", type=Path, help="manager machine JSON for declare")
    parser.add_argument("--commit")
    parser.add_argument("--declaration", help="published Git commit of the separate declaration repository")
    parser.add_argument("--freeze", help="published SHA-256 of declaration/manifest.json")
    parser.add_argument("--device-sha256", help="published SHA-256 of rtx.json")
    parser.add_argument("--require-merged", nargs=2, metavar=("B11", "B13"))
    parser.add_argument("--rehearse", action="store_true")
    args = parser.parse_args()
    args.keep = args.keep.resolve()
    require(args.rehearse or (args.commit and args.require_merged and args.compiler), "unsealed acquisition")
    require(not args.rehearse or not args.commit, "rehearsal cannot pin an evidence commit")
    if args.phase in ("trial", "device", "declare-device"):
        m = machine.current()
    if args.phase == "declare-device":
        with contextlib.ExitStack() as resources:
            device_lock(resources, m)
            return declare(args)
    if args.phase == "declare":
        return declare(args)
    if args.phase == "report":
        return report(args)
    return acquire(args)


if __name__ == "__main__":
    sys.exit(main())
