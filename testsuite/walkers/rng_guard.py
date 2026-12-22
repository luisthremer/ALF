#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Linux supervisor for one remote B15 stage. Own the lock until the last descendant exits."""
import ctypes
import fcntl
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

import rng_monitor as monitor
from rng_bench import CPU_LIMIT

# PROPOSED safety bounds in minutes. See PLAN section 6 for the estimates and margins.
MINUTES = dict(prepare=60, correctness=40, calibrate=30, run=960, repeat=960, profile=600, analyze=180, pack=180)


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


def supervise(stage, cmd, seconds, lock):
    # PR_SET_CHILD_SUBREAPER makes us the parent of orphaned grandchildren on Linux.
    if ctypes.CDLL(None).prctl(36, 1, 0, 0, 0) != 0:
        raise OSError("cannot supervise B15 descendants")
    pid = os.getpid()
    if not Path(f"/proc/self/task/{pid}/children").is_file():
        raise OSError("missing Linux child inventory")
    with Path("limits.jsonl").open("a") as log:
        def record(reason):
            print(json.dumps(dict(stage=stage, supervisor=pid, limit_s=seconds, ns=time.time_ns(),
                                  reason=reason)), file=log, flush=True)

        record("start")
        child = subprocess.Popen(cmd, pass_fds=(lock.fileno(),),
                                 env=dict(os.environ, B15_LOCK_FD=str(lock.fileno())))
        try:
            rc = child.wait(timeout=seconds)
            reason = f"exit {rc}"
        except subprocess.TimeoutExpired:
            reason, rc = "timeout", 124
        finally:
            if child.poll() is None:
                child.kill()
                child.wait(timeout=15)
            leftover = reap()
        if leftover and rc == 0:
            reason, rc = "orphaned child", 4
        record(reason)
        if reason == "timeout":
            print(f"B15 {stage} stopped at the {seconds} s limit", file=sys.stderr)
        return rc


def launch(folder, stage, cmd, seconds):
    with (folder / "gpu.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            monitor.require_idle(CPU_LIMIT)
        except (OSError, ValueError) as exc:
            print(f"B15 refused before {stage}: {exc}", file=sys.stderr)
            return 4
        return supervise(stage, cmd, seconds, lock)


if __name__ == "__main__":
    if sys.argv[1] == "--seconds":
        print(60 * MINUTES[sys.argv[2]])
    elif sys.argv[1] == "--idle":
        try:
            monitor.require_idle(CPU_LIMIT)
        except (OSError, ValueError) as exc:
            print(f"B15 refused: {exc}", file=sys.stderr)
            sys.exit(4)
    else:
        if os.getsid(0) != os.getpid():
            sys.exit("B15 requires an isolated session")
        command = ["bash", str(Path(__file__).with_name("rng_rtx.sh")), "--guarded", *sys.argv[1:]]
        sys.exit(launch(Path.home() / "alf-gpu-check", sys.argv[1], command, 60 * MINUTES[sys.argv[1]]))
