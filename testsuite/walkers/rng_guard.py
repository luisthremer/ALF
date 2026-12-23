#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Linux supervisor for one remote B15 stage. Own the lock until the last descendant exits."""
import ctypes
import fcntl
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import m4_machine as machine
import rng_monitor as monitor
from rng_bench import CPU_LIMIT

# Fixed bounds, or caps on the sealed calibration formula (PLAN section 6).
MINUTES = dict(prepare=60, correctness=40, calibrate=30, run=960, repeat=960, profile=600, analyze=180, pack=180)
# Caps of an xpu-smi machine. The L12 and L16 times measured there (job 581164) alone need a run limit of 35 h; 48 h is
# the limit of its batch partition. "Infrastructure time limits follow times measured on this machine" (owner's directive
# of 2026-12-23).
XPU = dict(run=2880, repeat=2880)


def budgets(inputs):
    """Seconds. Same declared matrix for run and its worst-case repeat. Rehearsal has L4 only.

    An xpu-smi machine is calibrated at all four sizes, and each prices its own four cases. Elsewhere L12 also stands
    for L4 and L8. Which sizes a machine must have is checked by rng_session.calibration_record."""
    run = profile = 0.
    if set(inputs) not in ({4, 8, 12, 16}, {12, 16}, {4}):
        raise ValueError("incomplete calibration")
    for side, routes in inputs.items():
        if set(routes) != {"host", "1", "2", "4"} or not all(
                math.isfinite(t) and t > 0 for t in routes.values()):
            raise ValueError("invalid calibration")
        cases = 12 if side == 12 and 8 not in inputs else 4
        weight = cases * (2 if side == 16 else 1)
        run += weight * (22 * routes["host"] + 8 * sum(routes.values()))
        profile += weight * (4 * sum(routes.values()) + 2 * routes["1"])
    return {stage: math.ceil(2 * estimate + 3600)
            for stage, estimate in (("run", run), ("repeat", run), ("profile", profile))}


def bound(stage, limits, m=None):
    """The limit of a stage, refused above the cap of the declared machine m. Without m: the general cap."""
    seconds = limits[stage]
    minutes = MINUTES[stage]
    if m is not None and machine.query(m) == "xpu-smi":
        minutes = XPU.get(stage, minutes)
    cap = 60 * minutes
    if type(seconds) is not int or not 0 < seconds <= cap:
        raise ValueError(f"{stage} calibrated limit {seconds} s outside cap {cap} s, owner decision required")
    return seconds


def pins(values):
    result = {}
    for value in values:
        name, sep, digest = value.partition("=")
        if not sep or name in result or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
            raise ValueError("expected unique stage=published_SHA256 arguments")
        result[name] = digest
    return result


def stage_seconds(stage, argv):
    if stage not in ("run", "repeat", "profile"):
        return 60 * MINUTES[stage]
    # Read only a manager-pinned budget, before entering the receiver or claiming an attempt.
    import rng_session as session
    return session.calibrated_seconds(Path("evidence").resolve(), argv[0], pins(argv[1:]), stage)


def reap():
    """After the receiver exits we adopt every orphan, even across setsid and nested timeout groups."""
    children = Path(f"/proc/self/task/{os.getpid()}/children")
    killed = False
    while True:
        try:
            pid, _ = os.waitpid(-1, os.WNOHANG)
        except ChildProcessError:
            return killed
        if pid:
            continue
        # Only direct unreaped children of this single-threaded supervisor. Their PIDs cannot be recycled.
        for child in children.read_text().split():
            os.kill(int(child), signal.SIGKILL)
            killed = True
        time.sleep(.02)


def watchdog(stage, cmd, seconds, lock, supervisor, stop):
    # The deadline and Linux subreaper live together, independently of the operator-facing PID.
    deadline = time.monotonic() + seconds
    if ctypes.CDLL(None).prctl(36, 1, 0, 0, 0) != 0:
        raise OSError("cannot supervise B15 descendants")
    if not Path(f"/proc/self/task/{os.getpid()}/children").is_file():
        raise OSError("missing Linux child inventory")
    with Path("limits.jsonl").open("a") as log:
        def record(reason):
            print(json.dumps(dict(stage=stage, supervisor=supervisor, watchdog=os.getpid(),
                                  limit_s=seconds, ns=time.time_ns(), reason=reason,
                                  allocation=json.loads(os.environ.get("M4_ALLOCATION", "null")))), file=log, flush=True)

        record("start")
        child = subprocess.Popen(cmd, pass_fds=(lock.fileno(),),
                                 env=dict(os.environ, B15_LOCK_FD=str(lock.fileno()), B15_LIMIT_S=str(seconds)))
        try:
            while not stop and child.poll() is None and time.monotonic() < deadline:
                try:
                    child.wait(timeout=min(.1, max(0, deadline - time.monotonic())))
                except subprocess.TimeoutExpired:
                    pass
            if stop:
                rc = 128 + stop[0]
                record(signal.Signals(stop[0]).name)
            elif child.returncode is None:
                rc = 124
                record("timeout")  # A blocked driver can delay even SIGKILL and waitpid.
                print(f"B15 {stage} stopped at the {seconds} s limit", file=sys.stderr)
            else:
                rc = child.returncode
        finally:
            if child.poll() is None:
                child.kill()
                child.wait()
            leftover = reap()
        if child.returncode == rc and not stop:
            if leftover and rc == 0:
                record("orphaned child")
                return 4
            record(f"exit {rc}")
        return rc


def supervise(stage, cmd, seconds, lock):
    stop = []
    supervisor = os.getpid()

    def request_stop(sig, frame):
        stop.append(sig)

    previous = {sig: signal.signal(sig, request_stop) for sig in (signal.SIGTERM, signal.SIGHUP, signal.SIGINT)}
    try:
        # Fork before doing any work. The child inherits the open lock, handlers and any pending stop.
        pid = os.fork()
        if pid == 0:
            try:
                status = watchdog(stage, cmd, seconds, lock, supervisor, stop)
            except BaseException as exc:
                print(f"B15 watchdog failed: {exc}", file=sys.stderr, flush=True)
                os._exit(4)
            os._exit(status & 255)
        while True:
            if stop:
                os.kill(pid, stop.pop(0))
            done, status = os.waitpid(pid, os.WNOHANG)
            if done:
                return os.waitstatus_to_exitcode(status)
            time.sleep(.05)
    finally:
        for sig, handler in previous.items():
            signal.signal(sig, handler)


def launch(folder, stage, cmd, seconds, declared=None):
    with (folder / "gpu.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            if declared:
                os.environ["M4_ALLOCATION"] = json.dumps(machine.bind(declared))
                os.environ["M4_ROOT"] = str(folder)
            trace = monitor.require_idle(CPU_LIMIT)
            if trace:
                print(trace, file=sys.stderr)
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            print(f"B15 refused before {stage}: {exc}", file=sys.stderr)
            return 4
        return supervise(stage, cmd, seconds, lock)


if __name__ == "__main__":
    if sys.argv[1] == "--seconds":
        print(60 * MINUTES[sys.argv[2]])
    elif sys.argv[1] == "--idle":
        try:
            trace = monitor.require_idle(CPU_LIMIT)
            if trace:
                print(trace, file=sys.stderr)
        except (OSError, ValueError) as exc:
            print(f"B15 refused: {exc}", file=sys.stderr)
            sys.exit(4)
    else:
        if os.getsid(0) != os.getpid():
            sys.exit("B15 requires an isolated session")
        command = ["bash", str(Path(__file__).with_name("rng_rtx.sh")), "--guarded", *sys.argv[1:]]
        try:
            m = machine.current()
            if sys.argv[1] != "prepare":
                import rng_session as session
                path = Path("evidence/declared.json")
                if session.k.sha(path) != sys.argv[2] or session.read(path)["machine"] != m:
                    raise ValueError("wrong machine or declaration")
            limit = stage_seconds(sys.argv[1], sys.argv[2:])
            if m["access"] == "batch" and str(limit) != os.environ.get("M4_SECONDS"):
                raise ValueError("batch deadline differs from declared stage limit")
        except (OSError, KeyError, IndexError, TypeError, ValueError) as exc:
            print(f"B15 refused before {sys.argv[1]}: {exc}", file=sys.stderr)
            sys.exit(4)
        sys.exit(launch(machine.folder(m), sys.argv[1], command, limit, m))
