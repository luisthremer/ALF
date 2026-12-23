#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B15 single-use sessions. Analysis reads deterministic paths and checks acquisition seals."""
import argparse
import contextlib
import ctypes
import fcntl
import io
import math
import json
import os
import platform
import re
import subprocess
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import m4_machine as machine
import rng_bench as k
import rng_guard as guard
import rng_monitor as monitor
import rng_production as prod
import rng_profile
from resident_science import parameters
from walker_reference import require, seed_layout

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BUILD = REPO / "testsuite/check"
if not BUILD.exists():
    BUILD = REPO / "testsuite/tests"
BIN = {"binary": BUILD / "GPU.tests/91-rng-bench", "exe": REPO / "Prog/ALF.out",
       "demand": BUILD / "GPU.tests/rng-demand", "probe": BUILD / "Lowrank.tests/walkers-seed-layout"}
SOURCES = ("testsuite/Prog.tests/philox_reference.py",
           "testsuite/GPU.tests/91-rng-bench.F90", "testsuite/GPU.tests/CMakeLists.txt",
           "testsuite/GPU.tests/gpu_e2e.py", "testsuite/GPU.tests/gpu_replay.py",
           "testsuite/Lowrank.tests/compare_schemes.py", "testsuite/Lowrank.tests/scenarios.py",
           "Scripts_and_Parameters_files/Start/parameters", "Scripts_and_Parameters_files/Start/seeds")
STAGES = ("correctness", "calibrate", "run", "repeat", "profile")
BATCH_FIELDS = ("host", "allocation", "gpu", "lscpu")
# PLAN rows whose value comes only from nsys or from the per-process memory of nvidia-smi (section 9, 2026-12-22), and
# what else the profile stage does.
NO_TOOL = {"A3": "100 ms memory sample of own PIDs (the resident budget from info stays)",
           "A4": "launches and synchronisations from nsys (the info transfer table stays)",
           "M11": "nsys kernel durations", "M22": "memory peak, launch and synchronisation counts",
           "M24": "separate trace runs (no profiler exists, so none is in a timed argv)",
           "M25": "kernel proof from the untimed trace", "V7": "nsys kernel and copy tables",
           "R": "traces for the reviewer",
           # These two need no nsys, but they are steps of the profile stage and are lost with it.
           "V14": "unfused width-one diagnostic of failed default cells (a step of the profile stage)",
           "profile against timed": "comparison of every profile run with its timed production run at tolerance 0"}
UNTRACED = f"profile {machine.NOT_TESTED}: ranked without a trace, owner's directive 2026-12-23"
RULE = "all and only load-flagged or load-stopped whole cells once; other faults persist"
ENV = dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_PROC_BIND="true", PYTHONDONTWRITEBYTECODE="1")


def write(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, sort_keys=True, allow_nan=False)


def read(path):
    return json.loads(path.read_text())


def claim(folder, digest, stage, directory):
    write(folder / f"b15-{digest}-{stage}", str(directory))


def executable_paths():
    return dict(BIN, probe=BIN["probe"] if BIN["probe"].exists() else BUILD / "GPU.tests/resident-seed-layout")


def capture(*cmd):
    result = subprocess.run(cmd, check=True, capture_output=True, timeout=30, text=True)
    require(result.stdout.strip(), "empty machine record " + cmd[0])
    return result.stdout.strip()


def identity(real):
    tools = [*HERE.glob("rng_*"), *(HERE / name for name in (
        "m4_machine.py", "m4_dispatch.py", "science_plan.py",
        "resident_science.py", "resident_benchmark.py", "resident_gate.py", "walker_reference.py", "walker_gate.py",
        "restart_inventory.py", "seed_layout.F90"))]
    result = dict(tools={p.name: k.sha(p) for p in tools if p.is_file()},
                  sources={s: k.sha(REPO / s) for s in SOURCES},
                  host=platform.node(), uname=platform.platform(), lscpu=[x for x in capture("lscpu").splitlines() if "MHz" not in x and "BogoMIPS" not in x],
                  compiler=capture(machine.BUILD[machine.query()][2] if real else "gfortran", "--version"),
                  ctest=capture("ctest", "--version"), python=platform.python_version(), ranks=1,
                  **{n: k.sha(p) for n, p in executable_paths().items()})
    if real:
        m = machine.current()
        if machine.query(m) == "xpu-smi":
            gpu = "{}, {}, {}, {} MiB".format(*machine.xpu_card())
            nsys = machine.ABSENT + ": nsys is an NVIDIA tool"
        else:
            gpu = capture("nvidia-smi", *machine.selector(), "--query-gpu=name,uuid,driver_version,memory.total",
                          "--format=csv,noheader")
            nsys = capture("nsys", "--version")
        result.update(machine=m, allocation=machine.allocation(m), gpu=gpu, nsys=nsys)
        k.check_gpu(result, result)
        require(not any(x in os.environ for x in ("LD_PRELOAD", "NVCOMPILER_ACC_NOTIFY", "NVCOMPILER_ACC_TIME",
                                                  "ALF_TEST_ACCEL", "ALF_TEST_DEBUG")), "profiling or test override")
        result["build"] = read(REPO.parent / "build.json")
    return result


def arguments(declared):
    return SimpleNamespace(repo=REPO, cpu=declared["cpu"], resident="device" if declared["require_offload"] else "initial",
                           **executable_paths())


def calibration_sizes(real, m):
    """An xpu-smi machine measures every size: L4 and L8 priced like L12 gave a run limit of 53 h (job 581164)."""
    if not real:
        return (4,)
    return (4, 8, 12, 16) if machine.query(m) == "xpu-smi" else (12, 16)


def calibration_cells(args, real, m):
    return [prod.specification(args, side, "su2_0", "calibration") for side in calibration_sizes(real, m)]


def declare(root, a):
    require(re.fullmatch("[a-f0-9]{40}", a.commit), "full integrated commit required")
    real = not a.rehearsal
    if real:
        require(REPO == root.parent / "work" and
                root == machine.folder(machine.current()) / "gate" / ("b15-" + a.commit) / "evidence",
                "wrong real declaration directory")
        machine.bind(machine.current())
    require(not root.exists(), "existing declaration directory")
    env = dict(ENV, OMP_TARGET_OFFLOAD="MANDATORY" if real else "DISABLED")
    os.environ.update(env)
    parameters(REPO)
    declared = dict(commit=a.commit, data=real, require_offload=real, flags=a.flags, env=env, rule=RULE,
                    directory=str(root), cpu=a.cpu, **identity(real))
    if real:
        build = declared["build"]
        require(build["compiler"] == declared["compiler"] and build["machine"] == declared["machine"] and
                build["allocation"] == declared["allocation"] and
                build["commit"] == a.commit and build["flags"] == a.flags and
                len(build["merged"]) == 2 and "-DALF_DEBUG" not in a.flags and "-DALF_REPLAY_BUILD" not in a.flags and machine.BUILD[machine.query()][3] in a.flags,
                "unpinned B11/B13 build, missing CUDA or DEBUG")
        require(a.cpu is not None and a.cpu in os.sched_getaffinity(0) and len(os.sched_getaffinity(0)) > 1,
                "reserve a measurement core and a separate monitor core")
    args = arguments(declared)
    if real:
        monitor.require_idle(k.CPU_LIMIT)
    layout = seed_layout(args.probe)
    declared.update(layout=dict(widths=layout.widths, limit=layout.limit))
    declared["cells"], declared["unavailable"] = k.declaration()
    declared["production"] = []
    for side in ((4, 8, 12, 16) if real else (4,)):
        for name in prod.NAMES:
            if real:
                monitor.require_idle(k.CPU_LIMIT)  # specification executes the intrinsic demand probe
            declared["production"].append(prod.specification(args, side, name))
    declared["control"] = prod.specification(args, 4, "mz1", "correctness")
    declared["calibration"] = calibration_cells(args, real, declared.get("machine"))
    root.mkdir()
    declared["schedules"] = k.write_schedules(root / "schedules")
    write(root / "declared.json", declared)
    print(k.sha(root / "declared.json"))


def lock_dir(root, declared):
    return machine.folder(declared["machine"]) if declared["data"] else root


def listing(root, digest):
    require(k.sha(root / "declared.json") == digest, "wrong published declaration")
    d = read(root / "declared.json")
    require(d["rule"] == RULE and d["require_offload"] == d["data"], "wrong repeat or offload policy")
    require(d["directory"] == str(root), "relocated or substituted list")
    require([c["id"] for c in d["cells"]] == [c["id"] for c in k.cells()[0]], "incomplete kernel list")
    require([c["id"] for c in d["production"]] ==
            [f"L{s}-{n}" for s in ((4, 8, 12, 16) if d["data"] else (4,)) for n in prod.NAMES],
            "incomplete production list")
    for cell in d["production"]:
        require(cell["generators"] == "FP" and
                [(s["gen"], s["route"]) for s in cell["order"][4:36]] ==
                [(g, r) for _, g, r in k.production_order(cell["side"], cell["name"])], "missing arm or width")
    for name, value in d["schedules"].items():
        require(k.sha(root / "schedules" / name) == value, f"changed schedule {name}")
    if d["data"]:
        require(d["machine"] == machine.current(), "wrong machine declaration")
        machine.bind(d["machine"])
    os.environ.update(d["env"])
    live = identity(d["data"])
    if d["data"]:
        k.check_gpu(d, d)
        k.check_gpu(d, live)
        if d["machine"]["access"] == "batch":
            # Keep the preparation node in the declaration and record this job's hardware separately.
            d["_live"] = {key: live.pop(key) for key in BATCH_FIELDS}
    for key, actual in live.items():
        require(d[key] == actual, "wrong " + key)
    return d


class Busy(Exception):
    """The message is compared by other code. What refused, with process names, is beside it (xpu-smi machine only)."""
    def __init__(self, reason, sample=None):
        super().__init__(reason)
        self.sample = sample


def stop_record(watch, exc):
    record = dict(ns=time.time_ns(), stop=str(exc))
    if getattr(watch, "xpu", False):
        record["sample"] = exc.sample
    return record


def graphics_clients(path):
    """Advisory only. pmon -o DT prefixes gpu, pid and type with date and time."""
    pids = set()
    with path.open() as log:
        for line in log:
            fields = line.split()
            if len(fields) >= 5 and fields[2].isdigit() and fields[3].isdigit() and "G" in fields[4]:
                pids.add(int(fields[3]))
    return sorted(pids)


class Watch:
    """One persistent sampler on other cores. Poll only outside measured intervals."""
    def __init__(self, path, d, lock=None, exclusive=None):
        self.path, self.d = path, d
        self.exclusive = exclusive  # machine.exclusive_node(), asked once per stage: every sampler of it is told
        self.sid = os.getsid(0)
        self.samples = []
        self.segment = 0
        self.streak = self.seen = 0
        self.shared = path.parent.name in ("run", "repeat", "profile")
        self.xpu = bool(d["data"]) and machine.query(d.get("machine", {})) == "xpu-smi"
        self.window = None
        self.timings = {}
        self.lock_fds = (lock.fileno(),) if lock else ()

    def busy(self, reason, sample=None):
        """The exception for this reason with the sample that refused. The names are read now, while the processes may
        still run. Without a given sample it is the latest one that shows the reason, else the latest of all."""
        if not self.xpu:
            return Busy(reason)
        if sample is None:
            def shows(s):
                return (k.judged(s) or 0) >= k.CPU_LIMIT if reason == "foreign CPU load" else s["gpu_pids"] != []

            sample = next(filter(shows, reversed(self.samples)), self.samples[-1] if self.samples else {})
        pids = [*(sample.get("foreign_percent") or ()), *(sample.get("gpu_pids") or ())]
        return Busy(reason, dict(sample, names={str(pid): monitor.command(pid) for pid in pids}))

    def launched(self, pid, start_ns, end_ns):
        """Record a process that this stage has run, after its end and after the clocks of the launch are read: no
        write of this file lies inside a timed interval. While the process lives the sampler knows it by its session
        id; on an xpu-smi machine it takes a process that is gone at its lookup from this file, and a PID that is
        not in it stays foreign. start_ns and end_ns are the wall readings that the launch has taken anyway."""
        if self.xpu:
            with self.path.with_name(monitor.OWN).open("a") as log:
                print(json.dumps(dict(pid=pid, start_ns=start_ns, end_ns=end_ns)), file=log, flush=True)

    def __enter__(self):
        parent = os.getpid()

        def watch_parent():
            # Linux PR_SET_PDEATHSIG. Check the fork-to-prctl race as well.
            if ctypes.CDLL(None).prctl(1, 9, 0, 0, 0) != 0 or os.getppid() != parent:
                os._exit(4)

        cmd = [sys.executable, "-B", str(HERE / "rng_monitor.py"), str(self.path), str(self.sid),
               "real" if self.d["data"] else "rehearsal"]
        if self.d["cpu"] is not None:
            cores = os.sched_getaffinity(0) - {self.d["cpu"]}
            cmd = ["taskset", "-c", ",".join(map(str, sorted(cores)))] + cmd
        self.graphics = None
        if self.d["data"] and machine.query(self.d["machine"]) != "xpu-smi":  # xpu-smi has no pmon
            # Persistent pmon. It must not extend the period of the compute and CPU samples.
            with self.path.with_suffix(".pmon").open("x") as out, self.path.with_suffix(".err").open("x") as err:
                self.graphics = subprocess.Popen(cmd[:3] + ["nvidia-smi", "pmon", *machine.selector(), "-d", "1", "-o", "DT"],
                                                 stdout=out, stderr=err, preexec_fn=watch_parent)
        self.cmd, self.watch_parent = cmd, watch_parent
        self.start_sampler()
        return self

    def start_sampler(self):
        self.log = self.path if not self.segment else self.path.with_suffix(f".{self.segment}.jsonl")
        cmd = self.cmd.copy()
        cmd[-3] = str(self.log)
        if self.exclusive:
            cmd.append("exclusive")
        self.child = subprocess.Popen(cmd, preexec_fn=self.watch_parent)
        self.offset = 0
        self.first = len(self.samples)

    def __exit__(self, *_):
        for child in (self.child, self.graphics):
            if child is not None and child.poll() is None:
                child.terminate()
                child.wait(timeout=15)

    def update(self, end):
        # Restart a failed sampler once per interruption. The first new CPU reading is null,
        # so even a short unmonitored interval invalidates every window it intersects.
        until = time.monotonic() + 15
        restarted = False
        while True:
            if self.log.exists():
                with self.log.open() as f:
                    f.seek(self.offset)
                    for line in f:
                        if line.endswith("\n"):
                            self.samples.append(json.loads(line))
                            self.offset += len(line.encode())
            if self.child.poll() is not None or time.monotonic() > until:
                if not self.shared or restarted:
                    raise self.busy("monitor unavailable", self.samples[-1] if self.samples else {})
                if self.child.poll() is None:
                    self.child.kill()
                    self.child.wait(timeout=15)
                restarted = True
                self.segment += 1
                self.start_sampler()
                until = time.monotonic() + 15
            elif len(self.samples) >= self.first + 2 and self.samples[-1]["ns"] >= end:
                return
            time.sleep(.025)

    def check_streak(self):
        if self.shared:
            for sample in self.samples[self.seen:]:
                self.seen += 1
                self.streak = self.streak + 1 if sample["gpu_pids"] else 0
                if self.streak == 3:
                    raise self.busy("stopped for another user", sample)

    def before(self):
        self.update(time.time_ns() - 1_500_000_000)
        self.check_streak()
        if self.d["data"]:
            # On an xpu-smi machine a query costs 1.5 s, more than a whole launch may. update() has just waited for
            # a sampler query that began inside the last 1.5 s: that answer is the check before this process.
            if (self.samples[-1].get("gpu_pids") if self.xpu else monitor.foreign_gpu(self.sid)) != []:
                raise self.busy("foreign GPU process or unreadable query", self.samples[-1])
            # Only latch work inside the current whole-cell window, including between its processes.
            last = self.samples[-1]
            if self.window is not None and last["ns"] > self.window:
                reason = k.busy(self.samples, self.window, last["ns"])
                if reason and reason != "gap in the monitor log":
                    raise self.busy(reason)
                if reason and k.judged(last) >= k.CPU_LIMIT:
                    raise self.busy("foreign CPU load", last)
            elif k.judged(last) >= k.CPU_LIMIT:
                # The last interval ended before this window. Check current use once, never wait for idle.
                sample = dict(ns=time.time_ns())
                if self.xpu or self.exclusive:
                    sample["cpu_percent"], sample["foreign_percent"] = monitor.cpu_shares(self.sid)
                    if self.exclusive:
                        sample.update(monitor.by_owner(sample["cpu_percent"], sample["foreign_percent"]))
                else:
                    sample["cpu_percent"] = monitor.cpu_load(self.sid)
                if k.judged(sample) < k.CPU_LIMIT:
                    sample["gpu_pids"] = monitor.foreign_gpu(self.sid)
                if sample.get("gpu_pids") != []:
                    raise self.busy("machine busy before launch", sample)

    def after(self, start, end):
        if not self.d["data"]:
            return
        self.update(end)
        self.check_streak()
        why = k.busy(self.samples, start, end)
        if why and why != "gap in the monitor log":
            raise self.busy(why)


def card_watched(watch):
    """Positive control on an xpu-smi machine: the watched board listed a process of this stage while it ran."""
    watch.update(time.time_ns())
    machine.seen(any(s.get("own_gpu_pids") for s in watch.samples), "correctness")


def process(watch, argv, path, kind, timeout, out="stdout", err="stderr"):
    real = watch.d["data"]
    cmd = rng_profile.command(argv, kind, real, watch.d["cpu"])
    if real and kind == "trace":
        out, err = "profiler.out", "profiler.err"
    binary = k.sha(argv[0])
    watch.before()
    with (path / out).open("x") as so, (path / err).open("x") as se:
        start = time.time_ns()
        then = time.perf_counter_ns()
        child = subprocess.Popen(cmd, cwd=path, stdout=so, stderr=se, pass_fds=watch.lock_fds)
        try:
            if real and kind == "memory":
                rng_profile.sample(child, path / "memory.jsonl", timeout)
            rc = child.wait(timeout=timeout)
        except (ValueError, subprocess.TimeoutExpired) as exc:
            child.kill()
            child.wait(timeout=20)
            rc = str(exc)
        done = time.perf_counter_ns()
        end = time.time_ns()
    if getattr(watch, "xpu", False):
        watch.launched(child.pid, start, end)  # after all four clock readings, never between them
    if kind == "timed":
        # Capture at process exit, before checks or the next launch. Never rebuild this map from logs.
        subject = path / ("out" if out == "out" else "info")
        key = str(path.relative_to(watch.path.parent))
        require(key not in watch.timings, "duplicate timing")
        watch.timings[key] = dict(start_ns=start, end_ns=end, monotonic_ns=[then, done],
                                  raw=k.sha(subject) if subject.exists() else None)
    if real and kind == "trace":
        if rc == 0:
            rc = int((path / "exit").read_text()) if (path / "exit").exists() else "missing child status"
    else:
        (path / "exit").write_text(f"{rc}\n")
    return dict(argv=argv, command=cmd, binary=binary, kind=kind, pid=child.pid, rc=rc,
                start_ns=start, end_ns=end, process_s=(done-then)/1e9)


def kernel_cmd(args, directory, cell, reps=10):
    return k.command(args.binary, directory / "schedules" / f"{cell['kind']}-{cell['size']}", cell, reps=reps)


def execute_alf(watch, kind):
    def execute(exe, path):
        return process(watch, [str(exe)], path, kind, 43200)
    return execute


def control(d, a, dest, watch):
    with (dest / "check.out").open("x") as f, contextlib.redirect_stdout(f):
        rc = k.check(a.binary, dest / "check", d["require_offload"], before=watch.before, pass_fds=watch.lock_fds,
                     own=watch if getattr(watch, "xpu", False) else None)
    require(rc == 0, "kernel correctness failed")
    prod.acquire(a, d["control"], dest / "production", a.layout, execute_alf(watch, "correctness"))
    check_control(d, a, dest)


def check_control(d, a, dest):
    text = (dest / "check.out").read_text()
    require(text.endswith("checked 69 cells and 5 controls, 0 failures\n"), "kernel correctness not passed")
    with contextlib.redirect_stdout(io.StringIO()) as checked:
        require(k.check(a.binary, dest / "check", d["require_offload"], replay=True) == 0,
                "changed kernel correctness records")
    require(checked.getvalue() == text, "wrong correctness summary")
    rows, runs, failures = prod.inspect(a, d["control"], dest / "production", a.layout, d["exe"], kind="correctness")
    faults = prod.comparisons(d["control"], runs, failures)
    require(not failures and not any(faults.values()), f"failed ALF correctness: {faults}")
    return dict(kernel=k.sha(dest / "check.out"), production=k.sha(dest / "production/runs.jsonl"))


def calibration(d, a, dest, watch):
    for cell in d["calibration"]:
        prod.acquire(a, cell, dest / cell["id"], a.layout, execute_alf(watch, "calibration"))
        _, _, errors = prod.inspect(a, cell, dest / cell["id"], a.layout, d["exe"], kind="calibration")
        require(not errors, str(errors))
    for c in d["cells"]:
        if (c["size"], c["kind"], c["mode"]) == ("L4", "uni", "e2e"):
            path = dest / str(c["width"])
            path.mkdir()
            row = process(watch, kernel_cmd(a, dest, c, 1), path, "calibration", 900)
            write(path / "record.json", row)
            require(row["rc"] == 0, "failed calibration")


def calibration_record(d, digest, dest):
    inputs = {}
    for cell in d["calibration"]:
        rows = k.jsonl(dest / cell["id"] / "runs.jsonl")
        require([r["key"] for r in rows] == ["F-" + route for route in prod.ROUTES] and
                all(r["rc"] == 0 and r["binary"] == d["exe"] for r in rows), "invalid calibration runs")
        inputs[cell["side"]] = {r["route"]: r["process_s"] for r in rows}
    require(set(inputs) == set(calibration_sizes(d["data"], d.get("machine"))), "wrong calibration sizes")
    gpu = read(dest / "session.json")["gpu"] if d["data"] else None
    return dict(data=False, declared=digest, commit=d["commit"], gpu=gpu, exe=d["exe"],
                binary=d["binary"], seconds=guard.budgets(inputs))


def check_pins(root, pins, expected):
    require(set(pins) == set(expected), f"expected published stage digests for {expected}")
    for stage in expected:
        require(pins[stage] == k.sha(root / stage / "finished.json"),
                f"{stage}: wrong published stage digest")


def calibrated_seconds(root, digest, pins, stage):
    require(k.sha(root / "declared.json") == digest, "wrong declaration for calibration")
    d = read(root / "declared.json")
    dest = root / "calibrate"
    check_pins(root, {"calibrate": pins.get("calibrate")}, ["calibrate"])
    validate_session(root, d, digest, "calibrate")
    limits = read(dest / "limits.json")
    require(limits == calibration_record(d, digest, dest), "changed calibration limits or identity")
    return guard.bound(stage, limits["seconds"], d.get("machine"))


def all_ids(d):
    return [c["id"] for c in d["cells"] + d["production"]]


def repeats(d, first):
    """Read only the ordered cell boundaries, stop and load, before looking at any times or outcomes."""
    windows = k.jsonl(first / "windows.jsonl")
    samples = k.monitor_samples(first)
    stop = k.jsonl(first / "stops.jsonl")
    ids = all_ids(d)
    require([w["id"] for w in windows] == ids[:len(windows)], "wrong first attempt order")
    require(len(stop) <= 1 and (len(windows) == len(ids) or stop), "missing first attempt")
    return [w["id"] for w in windows if k.busy(samples, w["start_ns"], w["end_ns"]) or w["partial"]] + ids[len(windows):]


def measure(d, a, dest, watch, selected, attempt):
    with (dest / "windows.jsonl").open("x") as windows, (dest / "runs.jsonl").open("x") as log:
        for i, cell in enumerate(c for c in d["cells"] + d["production"] if c["id"] in selected):
            watch.before()
            watch.window = start = time.time_ns()
            partial = False
            try:
                if "mode" in cell:
                    path = dest / "runs" / str(i)
                    path.mkdir(parents=True)
                    r = process(watch, kernel_cmd(a, dest, cell), path, "timed", 900, "out", "err")
                    row = dict(cell=cell["id"], attempt=attempt, exe_sha256=r["binary"], rc=r["rc"],
                               argv=r["argv"], start_ns=r["start_ns"], end_ns=r["end_ns"],
                               out=f"runs/{i}/out", err=f"runs/{i}/err")
                    print(json.dumps(row), file=log, flush=True)
                else:
                    prod.acquire(a, cell, dest / cell["id"], a.layout, execute_alf(watch, "timed"))
            except Busy:
                partial = True
                raise
            finally:
                end = time.time_ns()
                watch.window = None
                print(json.dumps(dict(id=cell["id"], start_ns=start, end_ns=end, partial=partial)),
                      file=windows, flush=True)
            watch.after(start, end)


def session_record(d, digest, stage, source=None):
    keys = ("commit", "binary", "exe", "probe", "demand", "tools", "sources", "flags", "data",
            "require_offload", "env", "host", "uname", "lscpu", "compiler", "ctest", "python", "ranks", "cpu")
    record = dict({key: d[key] for key in keys}, gpu=d.get("gpu"), nsys=d.get("nsys"),
                  declared=digest, stage=stage, attempt={"run": 1, "repeat": 2}.get(stage, 0))
    if d["data"]:
        record.update(machine=d["machine"], allocation=d["allocation"])
        if d["machine"]["access"] == "batch":
            where = source if source is not None else d.get("_live", d)
            record.update({key: where.get(key) for key in BATCH_FIELDS})
            require(record["lscpu"], "missing CPU inventory")
        k.check_gpu(d, record)
    return record


def seal_path(root, d, digest, stage):
    return lock_dir(root, d) / f"b15-{digest}-{stage}.sha"


def load_record(dest):
    names = {"session.json", "windows.jsonl", "stops.jsonl", "limits.json", "runs.jsonl", "record.json",
             "exit", "err", "stderr", "profiler.err", "monitor.pmon", "monitor.err", monitor.OWN}
    logs = {}
    for folder, _, files in os.walk(dest):
        for name in files:
            if name in names or (name.startswith("monitor") and name.endswith(".jsonl")):
                path = Path(folder) / name
                logs[str(path.relative_to(dest))] = k.sha(path)
    return logs


def validate_session(root, d, digest, stage):
    dest = root / stage
    marker = lock_dir(root, d) / f"b15-{digest}-{stage}"
    require(read(marker) == str(dest) and dest.resolve() == dest, "wrong or missing attempt marker")
    row = read(dest / "session.json")
    for key, value in session_record(d, digest, stage, row).items():
        require(row.get(key) == value, f"{stage}: wrong {key}")
    require(row["check"] == ("pending" if stage == "correctness" else "passed") and
            (dest / "finished.json").is_file(), "no passed check or unfinished session")
    require(k.sha(dest / "finished.json") == read(seal_path(root, d, digest, stage)), "changed session seal")
    finished = read(dest / "finished.json")
    require(finished["logs"] == load_record(dest), "changed session, load or timing log")
    require(row["started"] <= finished["begin"] < finished["end"], "bad session timestamps")
    if d["data"] and stage in ("correctness", "calibrate"):
        # Keep coverage checks. These stages have no timed window to invalidate.
        reason = k.busy(k.monitor_samples(dest), finished["begin"], finished["end"])
        require(reason in (None, "foreign CPU load", "foreign GPU process"), f"invalid prerequisite monitor: {reason}")
    stop = k.jsonl(dest / "stops.jsonl")
    require(finished["stopped"] == bool(stop) and len(stop) <= 1, "wrong stop record")
    require(not stop or stage in ("run", "repeat", "profile"), "stopped prerequisite")
    if stage != "correctness":
        gate = root / "correctness/passed.json"
        require(row["gate"] == k.sha(gate) and read(gate)["end"] < row["started"], "wrong or late correctness record")
    return row


def verify_gate(root, d, digest, a):
    dest = root / "correctness"
    row = validate_session(root, d, digest, "correctness")
    proof = read(dest / "passed.json")
    require(proof == dict(session_record(d, digest, "correctness", row), check="passed",
                          end=read(dest / "finished.json")["end"], evidence=check_control(d, a, dest)),
            "wrong correctness record, binary, commit or offload")


def incomplete_repeat(root, d, digest):
    """Only an already claimed repeat can be interrupted. Its claim remains spent."""
    if (root / "repeat/finished.json").exists():
        return False
    marker = lock_dir(root, d) / f"b15-{digest}-repeat"
    require(marker.is_file() and read(marker) == str(root / "repeat"), "missing repeat attempt")
    return True


def session(root, d, digest, a, stage):
    if stage == "profile" and d["data"]:
        machine.profile_tool(d["machine"])  # before the lock and the attempt marker
    folder = lock_dir(root, d)
    dest = root / stage
    inherited = os.environ.get("B15_LOCK_FD") if d["data"] else None
    lock_path = folder / "gpu.lock"
    with (os.fdopen(os.dup(int(inherited)), "a") if inherited else lock_path.open("a")) as lock:
        require(os.path.samefile(lock.fileno(), lock_path), "wrong machine lock")
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if d["data"]:
            cores = os.sched_getaffinity(0)
            require(d["cpu"] in cores and len(cores) > 1, "need the declared CPU and a separate monitor core")
            # Do not consume an attempt when the machine is already in use.
            monitor.require_idle(k.CPU_LIMIT)
        earlier = list(STAGES[:STAGES.index(stage)])
        if stage == "profile" and (not repeats(d, root / "run") or incomplete_repeat(root, d, digest)):
            earlier.remove("repeat")
        check_pins(root, a.pins, earlier)
        gate = None
        if stage != "correctness":
            verify_gate(root, d, digest, a)
            gate = k.sha(root / "correctness/passed.json")
        if stage in ("run", "repeat", "profile"):
            limit = calibrated_seconds(root, digest, a.pins, stage)
            if d["data"]:
                require(inherited and os.environ.get("B15_LIMIT_S") == str(limit), "wrong guarded deadline")
        selected = all_ids(d)
        if stage in ("repeat", "profile"):
            validate_session(root, d, digest, "run")
            selected = repeats(d, root / "run")
            if stage == "repeat":
                require(selected, "no repeat allowed")
            elif "repeat" in earlier:
                validate_session(root, d, digest, "repeat")
        claim(folder, digest, stage, dest)
        dest.mkdir()
        record = session_record(d, digest, stage)
        exclusive = machine.exclusive_node() if d["data"] else None
        write(dest / "session.json", dict(record, check="passed" if gate else "pending", gate=gate, exclusive=exclusive,
                                          started=time.time_ns(), argv=sys.argv, selected=selected,
                                          users=subprocess.run(["who"], capture_output=True, timeout=10,
                                                               text=True).stdout if d["data"] else None))
        require(k.write_schedules(dest / "schedules") == d["schedules"], "wrong schedules")
        with Watch(dest / "monitor.jsonl", d, lock, exclusive) as watch:
            begin = time.time_ns()
            stop = None
            try:
                watch.before()
                begin = time.time_ns()
                if stage == "correctness":
                    control(d, a, dest, watch)
                    if d["data"] and machine.query(d["machine"]) == "xpu-smi":
                        card_watched(watch)  # before passed.json: the first B15 stage on the card
                elif stage == "calibrate":
                    calibration(d, a, dest, watch)
                    write(dest / "limits.json", calibration_record(d, digest, dest))
                elif stage in ("run", "repeat"):
                    measure(d, a, dest, watch, selected, record["attempt"])
                else:
                    profiles(root, d, a, dest, watch, selected)
            except Busy as exc:
                stop = stop_record(watch, exc)
            finally:
                end = time.time_ns()
                try:
                    watch.update(end)
                    watch.check_streak()
                except Busy as exc:
                    if not watch.shared:
                        raise
                    if stop is None or str(exc) == "stopped for another user":
                        stop = stop_record(watch, exc)
        stopped = stop is not None
        if stopped:
            write(dest / "stops.jsonl", stop)
        write(dest / "finished.json", dict(begin=begin, end=end, stopped=stopped,
                                          timings=watch.timings, logs=load_record(dest)))
        seal = k.sha(dest / "finished.json")
        write(seal_path(root, d, digest, stage), seal)
        validate_session(root, d, digest, stage)
        if stage == "correctness" and not stopped:
            write(dest / "passed.json", dict(record, check="passed", end=end, evidence=check_control(d, a, dest)))
        if stage == "run":
            samples = k.monitor_samples(dest)
            print(k.services_line(k.services_flagged([k.services(samples, w["start_ns"], w["end_ns"])
                                                      for w in k.jsonl(dest / "windows.jsonl")])))
            print(f"Cells requiring one repeat: {len(repeats(d, dest))}")
        if stage == "calibrate":
            print("Sealed limits in seconds", read(dest / "limits.json")["seconds"])
        if stopped:
            print(stop["stop"])
        print(f"{stage} SHA-256 {seal}", flush=True)
        return 3 if stopped else 0


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("declare", *STAGES, "analyze", "verify"))
    ap.add_argument("root", type=Path)
    ap.add_argument("digest", nargs="?")
    ap.add_argument("seals", nargs="*")
    ap.add_argument("--commit")
    ap.add_argument("--flags")
    ap.add_argument("--cpu", type=int)
    ap.add_argument("--rehearsal", action="store_true")
    a = ap.parse_args(argv)
    root = a.root.resolve()
    try:
        if a.stage == "declare":
            declare(root, a)
            return 0
        d = listing(root, a.digest)
        args = arguments(d)
        args.layout = SimpleNamespace(**d["layout"])
        args.pins = guard.pins(a.seals)
        if a.stage == "analyze":
            return final(root, d, a.digest, args)
        if a.stage == "verify":
            selected = verify_inventory(root, d, a.digest, args)
            attempts(root, d, selected, args)
            return 0
        return session(root, d, a.digest, args, a.stage)
    except (*prod.ERRORS, subprocess.SubprocessError, Busy) as exc:
        print(f"B15 refused: {exc}", file=sys.stderr)
        return 4


def production_attempt(d, a, dest, cell, partial=False):
    return prod.inspect(a, cell, dest / cell["id"], a.layout, d["exe"], partial=partial)


def production_specs(cell, kind, failures):
    if kind == "diagnostic":
        return [s for s in cell["order"] if s["diagnostic"] and
                any(f"{s['gen']}-{r}-1" in failures for r in range(4))]
    return [s for s in cell["order"] if s["key"][2:4] == "0-"]


def profile_production(d, a, dest, cell, source, acquire):
    rows, runs, failures = production_attempt(d, a, source, cell)
    warm = {g: runs[g+"-warm"] for g in "FP" if g+"-warm" in runs}
    for g in "FP":
        for rep in range(4):
            key = f"{g}-{rep}-1"
            host = runs.get(f"{g}-{rep}-host")
            if key in runs and host:
                try:
                    prod.science.ref.match_states(runs[key].states, host.states)
                    if g+"-null" in runs:
                        prod.science.compare(runs[key], host, prod.science.tolerance(host, runs[g+"-null"]))
                except prod.ERRORS as exc:
                    failures[key] = str(exc)
    details = {}
    faults = {r: [] for r in prod.ROUTES}
    for kind in ("trace", "memory", "diagnostic"):
        specs = production_specs(cell, kind, failures)
        if not specs:
            continue
        path = dest / (cell["id"] + "-" + kind)
        if acquire:
            prod.acquire(a, cell, path, a.layout, execute_alf(acquire, kind), specs, warm)
            continue
        try:
            partial = (dest / "stops.jsonl").exists()
            records, results, errors = prod.inspect(a, cell, path, a.layout, d["exe"], specs, warm,
                                                     partial=partial, kind=kind)
            for missing in specs[len(records):]:
                if kind != "diagnostic":
                    faults[missing["route"]].append(f"{kind}/{missing['key']}: stopped before launch")
        except prod.ERRORS as exc:
            details[kind] = dict(error=str(exc))
            if kind != "diagnostic":
                for route in faults:
                    faults[route].append(f"{kind}: {exc}")
            continue
        for spec, row in zip(specs, records):
            key, route = spec["key"], spec["route"]
            folder = path / key
            info = details[kind+"/"+key] = dict(data=False)
            try:
                require(key not in errors, errors.get(key))
                expected = runs[spec["gen"]+"-0-"+route]
                if kind != "diagnostic":
                    prod.science.compare(results[key], expected, 0.)
                if kind == "diagnostic":
                    host = runs[spec["gen"]+"-0-host"]
                    info["scaled"] = prod.science.compare(results[key], host, prod.science.tolerance(
                        host, runs[spec["gen"]+"-null"]))
                elif not d["data"]:
                    info["capability"] = "host rehearsal, no device evidence"
                elif kind == "memory":
                    info["peak_MiB"] = rng_profile.peak(k.jsonl(folder / "memory.jsonl"), row["pid"]) \
                        if route != "host" else "GPU disabled"
                else:
                    info["trace"] = rng_profile.trace(folder / "trace.sqlite", int(route) if route != "host" else 1,
                                                      row["demand"]["launches"], active=route != "host")
            except prod.ERRORS as exc:
                info["error"] = str(exc)
                if kind != "diagnostic":
                    faults[route].append(f"{kind}/{key}: {exc}")
    return details, faults


def profile_kernel(d, a, dest, cell, i, acquire):
    if cell["target"] != "device":
        return {}
    info = {}
    cmd = kernel_cmd(a, dest, cell, 1)
    for kind in ("trace", "memory"):
        path = dest / f"{kind}-{i}"
        if acquire:
            path.mkdir()
            row = process(acquire, cmd, path, kind, 43200)
            write(path / "record.json", row)
            continue
        row = read(path / "record.json")
        require(row["argv"] == cmd and row["binary"] == d["binary"] and row["rc"] == 0 and row["kind"] == kind
                and row["command"] == rng_profile.command(cmd, kind, d["data"], d["cpu"]),
                "wrong profile executable, arguments or exit")
        faults, _ = k.process_faults(cell, k.read_stdout((path / "stdout").read_text()), d["require_offload"], reps=1)
        require(not faults, str(faults))
        if not d["data"]:
            info[kind] = "host rehearsal, no device evidence"
        elif kind == "memory":
            info["peak_MiB"] = rng_profile.peak(k.jsonl(path / "memory.jsonl"), row["pid"])
        else:
            groups = cell["counts"]["P"]["groups"]
            kernel = {"raw": "raw_words", "uniform": "conversion"}.get(cell["mode"])
            info[kind] = rng_profile.trace(path / "trace.sqlite", cell["width"],
                                           groups if cell["mode"] == "e2e" else 0, kernel, groups)
    return info


def profiles(root, d, a, dest, watch, selected):
    for i, cell in enumerate(d["cells"]):
        profile_kernel(d, a, dest, cell, i, watch)
    for cell in d["production"]:
        if cell["id"] in selected and "repeat" not in a.pins:
            continue  # No sealed repeat warm state for this case.
        source = root / ("repeat" if cell["id"] in selected else "run")
        try:
            profile_production(d, a, dest, cell, source, watch)
        except prod.ERRORS as exc:
            write(dest / (cell["id"]+"-error.json"), str(exc))


def load_windows(dest, selected):
    windows = k.jsonl(dest / "windows.jsonl")
    samples = k.monitor_samples(dest)
    stop = k.jsonl(dest / "stops.jsonl")
    end = read(dest / "finished.json")
    start = read(dest / "session.json")["started"]
    require(end["stopped"] == bool(stop) and len(stop) <= 1, "wrong stop record")
    require(all(x["ns"] < y["ns"] for x, y in zip(samples, samples[1:])), "bad monitor order")
    require([w["id"] for w in windows] == (selected[:len(windows)] if stop else selected), "wrong or missing cells")
    result = {}
    for i, cid in enumerate(selected):
        if i >= len(windows):
            result[cid] = dict(load="stopped before launch", missing=True)
            continue
        w = windows[i]
        require(start <= w["start_ns"] < w["end_ns"] <= end["end"], "misordered cell window")
        start = w["end_ns"]
        require(not w["partial"] or (stop and i == len(windows)-1), "unexplained partial cell")
        result[cid] = dict(w, load=k.busy(samples, w["start_ns"], w["end_ns"]) or
                           ("stopped during cell" if w["partial"] else None),
                           **k.services(samples, w["start_ns"], w["end_ns"]))
    return result


def missing_profile(root, pins):
    if not (root / "profile/finished.json").is_file():
        return True
    # The deadline may cut the seal or its publication after finished.json was opened.
    if "profile" not in pins:
        return any(row["stage"] == "profile" and row["reason"] == "timeout"
                   for row in k.jsonl(root.parent / "limits.jsonl"))
    return False


def verify_inventory(root, d, digest, a):
    verify_gate(root, d, digest, a)
    selected = repeats(d, root / "run")
    incomplete = set()
    if selected and incomplete_repeat(root, d, digest):
        incomplete.add("repeat")
    pins = dict(a.pins)
    # A cap refusal leaves no profile directory or marker. A claimed attempt still has to match.
    if missing_profile(root, pins):
        incomplete.add("profile")
        marker = lock_dir(root, d) / f"b15-{digest}-profile"
        if marker.exists() or (root / "profile").exists() or "profile" in pins or seal_path(root, d, digest, "profile").exists():
            require(marker.is_file() and read(marker) == str(root / "profile"), "missing profile attempt")
        pins.pop("profile", None)
    expected = [s for s in STAGES if s not in incomplete and (s != "repeat" or selected)]
    check_pins(root, pins, expected)
    markers = {x.name for x in lock_dir(root, d).glob(f"b15-{digest}-*")}
    directories = {x.name for x in root.iterdir() if x.is_dir()}
    sessions = set(root.rglob("session*.json"))
    for stage in incomplete:
        markers -= {f"b15-{digest}-{stage}", f"b15-{digest}-{stage}.sha"}
        directories.discard(stage)
        sessions.discard(root / stage / "session.json")
    require(markers == {f"b15-{digest}-{s}{ext}" for s in expected for ext in ("", ".sha")},
            "missing, extra or repeated session marker")
    require(directories == set(expected + ["schedules"]),
            "missing, extra or repeated session directory")
    require(sessions == {root / stage / "session.json" for stage in expected}, "wrong session inventory")
    last = 0
    for stage in expected:
        row = validate_session(root, d, digest, stage)
        require(row["started"] >= last, "sessions out of order")
        last = read(root / stage / "finished.json")["end"]
        require(row["selected"] == (selected if stage in ("repeat", "profile") else all_ids(d)),
                "wrong repeat list")
        for name, value in d["schedules"].items():
            require(k.sha(root / stage / "schedules" / name) == value, "wrong schedule")
    return selected


def check_timings(dest, rows, production):
    seals = read(dest / "finished.json")["timings"]

    def check(folder, row, name):
        seal = seals.pop(folder, None)
        require(seal and (row["start_ns"], row["end_ns"]) == (seal["start_ns"], seal["end_ns"]),
                f"{folder}: changed timing window")
        path = dest / folder / name
        require(seal["raw"] == (k.sha(path) if path.exists() else None), f"{folder}: changed raw timing")
        if name == "info":
            prod.check_clock(row, seal["monotonic_ns"])

    for i, row in enumerate(rows):
        check(f"runs/{i}", row, "out")
    for cell in production:
        for row in k.jsonl(dest / cell["id"] / "runs.jsonl"):
            if "start_ns" in row:
                check(cell["id"] + "/" + row["key"], row, "info")
    require(not seals, "missing timing records")


def attempts(root, d, selected, a):
    attempts = {}
    for stage in (["run", "repeat"] if selected and "repeat" in a.pins else ["run"]):
        dest = root / stage
        windows = load_windows(dest, selected if stage == "repeat" else all_ids(d))
        ks = [c for c in d["cells"] if c["id"] in windows and not windows[c["id"]].get("missing")
              and not windows[c["id"]]["partial"]]
        rows = k.jsonl(dest / "runs.jsonl")
        allowed = {"runs", "schedules"} | {cid for cid, w in windows.items() if not w.get("missing")}
        require(all(p.name in allowed for p in dest.iterdir() if p.is_dir()), "undeclared attempt directory")
        require([r["cell"] for r in rows] == [c["id"] for c in ks], "missing, extra or repeated kernel row")
        check_timings(dest, rows, d["production"])
        for i, (r, cell) in enumerate(zip(rows, ks)):
            w = windows[r["cell"]]
            require(r["argv"] == kernel_cmd(a, dest, cell) and r["out"] == f"runs/{i}/out" and
                    r["err"] == f"runs/{i}/err" and (dest / r["err"]).is_file(), "wrong kernel invocation")
            require(w["start_ns"] <= r["start_ns"] < r["end_ns"] <= w["end_ns"], "wrong kernel window")
            require((dest / r["out"]).with_name("exit").read_text().strip() == str(r["rc"]), "wrong kernel exit")
        attempts[stage] = windows
    return attempts


def assess(root, d, digest, a):
    selected = verify_inventory(root, d, digest, a)
    windows = attempts(root, d, selected, a)
    incomplete = missing_profile(root, a.pins)
    # A machine without nsys has no profile stage. Its rows say so, and the absent tool alone withholds no ranking
    # (owner's directive 2026-12-23). A claimed profile, by pin or folder, is judged as on every other machine.
    absent = d["data"] and machine.query(d["machine"]) == "xpu-smi"
    lost = machine.NOT_TESTED if absent else "missing"
    untraced = absent and incomplete and "profile" not in a.pins and not (root / "profile").exists()
    # Kernel and production share attempt markers but use different row schemas.
    report = k.kernel_report(root / "declared.json", root / "run", root / "repeat" if "repeat" in windows else None, windows)
    for i, cell in enumerate(d["cells"]):
        entry = report["cells"][cell["id"]]
        try:
            if untraced and cell["target"] == "device":
                entry["profile"] = dict(status=lost)
                if entry["status"] == "valid":
                    entry["profile_note"] = UNTRACED
            elif incomplete and cell["target"] == "device":
                raise FileNotFoundError(lost if absent else "missing profile completion")
            else:
                entry["profile"] = profile_kernel(d, a, root / "profile", cell, i, None)
        except prod.ERRORS as exc:
            entry["reasons"].append(f"profile: {exc}")
            for key in ("rates", "speed_P_over_F", "verdict", "F", "P"):
                entry.pop(key, None)
            if isinstance(exc, FileNotFoundError):
                entry.update(status="missing", profile=dict(status=lost))
            else:
                entry["status"] = "invalid"
        if d["data"] and entry["status"] != "valid":
            for attempt in entry["attempts"]:
                attempt["unranked_ns"] = {g: dict(median=prod.median(v), low=min(v), high=max(v))
                                          for g, v in attempt["times_ns"].items() if len(v) == k.PAIRS}
    report["grouping_effect"] = k.grouping_effect(report["cells"], d)
    full = dict(section="full simulation", cells={}, data=d["data"], errors=[], repeat_list=selected,
                accepted_proposals_per_s="unavailable: ALF emits an acceptance ratio only")
    for cell in d["production"]:
        cid = cell["id"]
        history = []
        bad = {r: [] for r in prod.ROUTES}
        for stage in windows:
            if cid not in windows[stage]:
                continue
            w = windows[stage][cid]
            history.append(dict(stage=stage, **w))
            if w.get("missing"):
                continue
            try:
                records, runs, failures = production_attempt(d, a, root / stage, cell, w["partial"])
                t = w["start_ns"]
                for r in records:
                    require(t <= r["start_ns"] < r["end_ns"] <= w["end_ns"], "bad production order or window")
                    t = r["end_ns"]
                faults = prod.comparisons(cell, runs, failures)
                history[-1].update(records=records, faults=faults)
                for route in bad:
                    bad[route].extend(faults[route])
            except prod.ERRORS as exc:
                history[-1]["error"] = str(exc)
                for route in bad:
                    bad[route].append(str(exc))
        final_attempt = history[-1]
        profile, profile_errors = {}, {}
        unrepeated = cid in selected and "repeat" not in windows
        excused = untraced and not unrepeated
        try:
            if unrepeated:
                raise FileNotFoundError("incomplete repeat")
            if excused:
                profile_errors = {r: [] for r in bad}
            elif incomplete:
                raise FileNotFoundError(lost if absent else "missing profile completion")
            else:
                profile, profile_errors = profile_production(d, a, root / "profile", cell,
                                                              root / final_attempt["stage"], None)
        except prod.ERRORS as exc:
            profile_errors = {r: [f"profile: {exc}"] for r in bad}
        for kind in ("trace", "memory"):
            for spec in production_specs(cell, kind, {}):
                profile.setdefault(kind + "/" + spec["key"], dict(status=lost, data=False))
        for route in bad:
            bad[route].extend(profile_errors[route])
        valid = [r for r in bad if not bad[r] and not final_attempt["load"] and d["data"]]
        full.setdefault("attempts", {})[cid] = history
        full.setdefault("untimed", {})[cid] = profile
        for route in prod.ROUTES:
            reasons = list(dict.fromkeys(bad[route]))
            status = "valid" if route in valid else "invalid" if reasons else "checked"
            if final_attempt["load"]:
                reasons.append(final_attempt["load"])
                status = "missing"
            if not excused and any(row.get("status") == lost and key.endswith("-"+route) for key, row in profile.items()):
                reasons.append("profile " + lost if absent else "missing profile")
                status = "missing"
            entry = full["cells"][cid+"/"+route] = dict(status=status, reasons=reasons)
            entry.update({key: final_attempt[key] for key in k.SERVICES if key in final_attempt})
            if route == "1":
                entry["note"] = "individual width 1, #357 fused risk"
            elif route in ("2", "4"):
                entry["note"] = f"resident local update-w{route}"
            if d["data"] and status != "valid":
                entry["unranked_seconds"] = [prod.unranked(t.get("records", []), route) for t in history]
            if status == "valid":
                entry.update(prod.summary(final_attempt["records"], route, valid))
                if excused:
                    entry["profile_note"] = UNTRACED
    # A production cell has one window for its four routes and counts once.
    report["services_flagged"] = k.services_flagged(report["cells"].values())
    full["services_flagged"] = k.services_flagged([history[-1] for history in full.get("attempts", {}).values()])
    cards = {}
    if d["data"]:
        cards["prepare"] = d["allocation"]
        cards["analyze"] = d.get("_live", d)["allocation"]
    telemetry = {}
    digests = dict(a.pins)
    if selected and "repeat" not in windows:
        telemetry["repeat"] = dict(status="incomplete")
        digests["repeat"] = None
    for stage in ("correctness", "calibrate", *windows, "profile"):
        if stage == "profile" and incomplete:
            telemetry[stage] = dict(status=lost if absent else "missing profile completion")
            digests[stage] = None
            continue
        if d["data"]:
            cards[stage] = read(root / stage / "session.json")["allocation"]
        samples = k.monitor_samples(root / stage)
        if len(samples) < 2 and stage in ("run", "repeat", "profile"):
            telemetry[stage] = dict(samples=len(samples), status="missing coverage")
            continue
        require(len(samples) >= 2, f"{stage}: no monitor coverage")
        periods = [(y["ns"] - x["ns"]) / 1e9 for x, y in zip(samples, samples[1:])]
        costs = [r["cost_s"] for r in samples]
        require(all(math.isfinite(v) and v >= 0 for v in costs), f"{stage}: missing monitor cost")
        telemetry[stage] = dict(samples=len(samples), max_period_s=max(periods), max_query_s=max(costs),
                                median_query_s=prod.median(costs), median_period_s=prod.median(periods))
        if d["data"]:
            telemetry[stage]["graphics_pids_advisory"] = machine.ABSENT + ": xpu-smi has no pmon" if absent \
                else graphics_clients(root / stage / "monitor.pmon")
    for table in (report, full):
        table.update(declaration=digest, commit=d["commit"], monitor=telemetry,
                     stage_digests=digests, stage_cards=cards,
                     coverage_assumption="independent repetitions, paired ranges include every observation")
        if absent:
            table["plan_rows"] = {row: dict(status=lost, value=what) for row, what in NO_TOOL.items()}
    return report, full


def final(root, d, digest, args):
    with contextlib.redirect_stdout(sys.stderr):
        tables = assess(root, d, digest, args)
    for table in tables:
        print(json.dumps(table, allow_nan=False))
    counts = [t["services_flagged"] for t in tables if t["services_flagged"]]
    total = {key: sum(count[key] for count in counts) for key in ("cells", "of")} if counts else None
    print(k.services_line(total), file=sys.stderr)  # the script reads the two tables from stdout by line number
    return int(any(t["errors"] or any(x["status"] not in ("valid", "checked", "unavailable")
                                     for x in t["cells"].values()) for t in tables))
