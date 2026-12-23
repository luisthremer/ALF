#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B15 load log: one JSON line per second. rng_monitor.py <out file> <session id> <mode> [exclusive]

cpu_percent: CPU time of everything outside the session since the last sample, in percent of one core: busy time
of the machine (/proc/stat) minus the time of the session's processes, their reaped children included. Short
processes count. So do kernel threads, also those working for our own GPU calls. null in the first sample.
gpu_pids: foreign GPU compute processes, null if the query failed. A GPU process that starts and ends between two
queries is not seen. On a node that the job has alone the stage passes "exclusive" and each sample also has the fields
of by_owner: there users_percent is judged, elsewhere cpu_percent.
ns and gpu_end_ns bracket each query. Clocks and memory are recorded every tenth sample, not judged."""
import ctypes
import json
import os
from pathlib import Path
import pty
import subprocess
import sys
import threading
import time

import m4_machine

SMI = "nvidia-smi"
OWN = "own.jsonl"  # beside the monitor log: the processes that the stage itself has run (xpu-smi machine)
RECORD_WAIT = 0.1  # s, once, before a listed PID that is gone and not in that file is called foreign
PROC = "/proc"
LOGIN_DEFS = "/etc/login.defs"
PERIOD = 1.0


def processes():
    """pid -> (session id, CPU ticks with reaped children)."""
    found = {}
    for name in os.listdir(PROC):
        if name.isdigit():
            try:
                with open(f"{PROC}/{name}/stat") as f:
                    fields = f.read().rpartition(")")[2].split()
            except OSError:
                continue
            found[int(name)] = (int(fields[3]), sum(int(x) for x in fields[11:15]))
    return found


def machine():
    """Busy ticks of all CPUs: user nice system irq softirq steal."""
    with open(f"{PROC}/stat") as f:
        v = [int(x) for x in f.readline().split()[1:9]]
    return sum(v) - v[3] - v[4]


def reading(session):
    """(foreign busy ticks, table). The machine is read before and after the processes to cancel the scan time."""
    before = machine()
    table = processes()
    busy = (before + machine()) / 2
    return busy - sum(t for s, t in table.values() if s == session), table


def smi(*args):
    try:
        done = subprocess.run([SMI, *m4_machine.selector(), *args], capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return done.stdout if done.returncode == 0 else None


def cpu_shares(session):
    """(foreign CPU load, pid -> share) of one second, both in percent of one core. The shares are those of the foreign
    processes that still run at the end. Processes that ended and kernel work outside a process are only in the load."""
    before, old = reading(session)
    then = time.monotonic()
    time.sleep(PERIOD)
    after, table = reading(session)
    hz, passed = os.sysconf("SC_CLK_TCK"), time.monotonic()-then
    used = {pid: total - old.get(pid, (None, 0))[1] for pid, (sid, total) in table.items() if sid != session}
    return 100*(after-before) / hz / passed, {pid: 100*ticks / hz / passed for pid, ticks in used.items() if ticks > 0}


def cpu_load(session):
    return cpu_shares(session)[0]


def uid_min():
    """The first uid of a user on this machine. Below it are root and the system accounts."""
    try:
        with open(LOGIN_DEFS) as f:
            return next((int(line.split()[1]) for line in f if line.split()[:1] == ["UID_MIN"]), 1000)
    except (OSError, ValueError, IndexError):
        return 1000


def owner(pid):
    """uid of a process, None if it has ended or cannot be read."""
    try:
        return os.stat(f"{PROC}/{pid}").st_uid
    except OSError:
        return None


def by_owner(load, shares):
    """The foreign CPU load of one second on a node that the job has alone, split by the owner of each process.

    users_percent, the judged value: the shares of the processes whose uid is that of a user (UID_MIN or above). A
    process of our own account outside the session of the stage counts here too: it is no service of the node, and a
    stray process of ours must still invalidate.
    services_percent, recorded: all the rest of the load, never below 0. That is root and the system accounts, and the
    load that has no readable owner: kernel work outside a process, a process that began and ended between two
    readings, the last partial interval of a process that has ended, and a process that ended before its owner was read.
    A process that still runs is booked to its owner from its first reading.
    foreign_uid: PID -> uid, null if unknown, so that a reader can redo the split. Without a load both are null."""
    first = uid_min()
    uids = {pid: owner(pid) for pid in shares}
    users = None if load is None else sum((shares[pid] for pid, uid in uids.items() if uid is not None and uid >= first), 0.)
    return dict(exclusive=True, users_percent=users, services_percent=None if load is None else max(0., load - users),
                foreign_uid=uids)


def command(pid):
    """Name of a process, "gone" if it has ended."""
    try:
        return Path(PROC, str(pid), "comm").read_text(errors="replace").strip()
    except OSError:
        return "gone"


def require_idle(limit):
    """Refuse with a ValueError if the machine is in use. On a node that the job has alone only the load of users
    refuses. If its services alone reach the limit, the answer is a line that says so. The two callers in rng_guard.py
    print it; the idle checks inside a declaration, at the start of a stage and of B14 do not."""
    sid = os.getsid(0)
    exclusive = m4_machine.exclusive_node()
    text = "foreign CPU load, GPU busy or unreadable"
    if m4_machine.query() != "xpu-smi" and not exclusive:
        if foreign_gpu(sid) != [] or cpu_load(sid) >= limit or foreign_gpu(sid) != []:
            raise ValueError(text)
        return None

    # The same three checks in the same order. The refusal says which one it was and what it saw.
    def card(when):
        pids = foreign_gpu(sid)
        if pids != []:
            raise ValueError(f"{text}: card list {when} the CPU sample " +
                             ("unreadable" if pids is None else f"has foreign PIDs {pids}"))

    card("before")
    load, shares = cpu_shares(sid)
    trace = None
    if exclusive:
        split = by_owner(load, shares)
        users, services, uids = split["users_percent"], split["services_percent"], split["foreign_uid"]
        if users >= limit:
            first = uid_min()
            largest = sorted(((pid, share) for pid, share in shares.items() if uids[pid] is not None and uids[pid] >= first),
                             key=lambda item: -item[1])[:8]
            who = ", ".join(f"{command(pid)} (PID {pid}, uid {uids[pid]}) {share:.1f} %" for pid, share in largest)
            raise ValueError(f"{text}: CPU load of other users {users:.1f} % of one core, limit {limit:g} %, by {who}; "
                             f"services {services:.1f} % (exclusive node, not judged)")
        if load >= limit:
            trace = (f"idle check: services {services:.1f} % of one core, other users {users:.1f} %, limit {limit:g} % "
                     "(exclusive node: services do not refuse)")
    elif load >= limit:
        largest = sorted(shares.items(), key=lambda item: -item[1])[:8]
        who = ", ".join(f"{command(pid)} (PID {pid}) {share:.1f} %" for pid, share in largest)
        raise ValueError(f"{text}: CPU load {load:.1f} % of one core, limit {limit:g} %, by " +
                         (who or "no process that still runs"))
    card("after")
    return trace


def foreign_gpu(session):
    if m4_machine.query() == "xpu-smi":
        pids = m4_machine.xpu_pids()
        if pids is None:
            return None
    else:
        text = smi("--query-compute-apps=pid", "--format=csv,noheader")
        if text is None:
            return None
        try:
            pids = [int(x) for x in text.split()]
        except ValueError:
            return None
    table = processes()
    return [p for p in pids if table.get(p, (None,))[0] != session]


def recorded(path):
    """pid -> [(start ns, end ns), ...] of the processes that the stage has run and recorded (rng_session.Watch.launched:
    one line per process, written after its end). No file, or any complete line that cannot be read as such a record:
    an empty answer, so that nothing is excused. A last line without its end is still being written and is left out."""
    found = {}
    try:
        lines = Path(path).read_bytes().splitlines(keepends=True)
    except OSError:
        return found
    for line in lines:
        if not line.endswith(b"\n"):
            continue
        try:
            row = json.loads(line)
            pid, start, end = row["pid"], row["start_ns"], row["end_ns"]
        except (ValueError, KeyError, TypeError):
            return {}
        if set(row) != {"pid", "start_ns", "end_ns"} or not all(type(x) is int for x in (pid, start, end)) or start > end:
            return {}
        found.setdefault(pid, []).append((start, end))
    return found


def card_pids(session, own=None, since=0):
    """(foreign, own) PIDs on the board of an xpu-smi machine from one call, (None, None) if unreadable.
    Foreign is a process that is not of this session. A live process is of the session if its session id says so, as
    before. A card query takes 0.5 to 0.9 s here, so a short process of the stage has ended before /proc is read
    (job 581158): a listed PID that is gone at the lookup is of the session only if the stage recorded it in the file
    `own` and it had not ended before this query began at `since` (ns). The stage writes its line right after it has
    reaped the process and read its clocks, so a gone PID without a line is looked up once more after RECORD_WAIT.
    Own are the descendants of the stage process, which is the parent of this sampler, and the recorded ones."""
    listed = m4_machine.xpu_pids()
    if listed is None:
        return None, None
    table = processes()
    gone = [p for p in listed if p not in table]
    mine = []
    if own and gone:
        record = recorded(own)
        if any(p not in record for p in gone):
            time.sleep(RECORD_WAIT)
            record = recorded(own)
        now = time.time_ns()
        mine = [p for p in gone if any(start <= now and end >= since for start, end in record.get(p, ()))]
    foreign = [p for p in listed if table.get(p, (None,))[0] != session and p not in mine]
    children = m4_machine.own(listed, os.getppid())
    return foreign, [p for p in listed if p in children or p in mine]


class Stream:
    """Utilisation, clock, temperature, power and memory of an xpu-smi machine for every tenth sample. A `stats` call
    costs 1.5 s there and would open a hole of more than 3 s in the log. One persistent `xpu-smi dump` prints a line
    every ten seconds instead, and the sample takes the latest line with its age. Recorded, never judged."""
    def __init__(self, cmd):
        self.header = self.row = self.then = None
        master, slave = pty.openpty()  # a terminal, so that the tool writes line by line
        try:
            self.child = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=slave, stderr=subprocess.DEVNULL,
                                          preexec_fn=lambda: ctypes.CDLL(None).prctl(1, 9, 0, 0, 0))  # ends with us
        except OSError:
            self.child = None
        os.close(slave)
        threading.Thread(target=self.read, args=(master,), daemon=True).start()

    def read(self, master):
        try:
            with os.fdopen(master, errors="replace") as lines:
                for line in lines:
                    line = line.strip()
                    if line.startswith("Timestamp"):
                        self.header = line
                    elif "," in line:
                        self.row, self.then = line, time.monotonic()
        except OSError:
            pass  # the tool ended

    def latest(self):
        if self.row is None:
            return None
        return dict(header=self.header, row=self.row, age_s=round(time.monotonic() - self.then, 3))


def main(out, session, rehearsal, exclusive=False):
    xpu = not rehearsal and m4_machine.query() == "xpu-smi"
    stream = Stream(m4_machine.xpu_dump(10)) if xpu else None
    hz = os.sysconf("SC_CLK_TCK")
    old, then, n = None, None, 0
    previous = {}
    with open(out, "x") as log:
        while True:
            start = time.monotonic()
            ticks, table = reading(session)
            now = time.monotonic()
            percent = None if old is None else max(0.0, 100.0 * (ticks - old) / hz / (now - then))
            active = {}
            if not rehearsal:
                for pid, (sid, total) in table.items():
                    if sid != session and pid in previous and total > previous[pid][1]:
                        active[pid] = 100. * (total-previous[pid][1]) / hz / (now-then)
                    elif exclusive and sid != session and pid not in previous and old is not None and total > 0:
                        # It began in this interval, so all its time is new. Where the owner of a process decides, it is
                        # listed from its first sample (as the idle check does); elsewhere it is in the total as before.
                        active[pid] = 100. * total / hz / (now-then)
            split = by_owner(percent, active) if exclusive else {}
            previous = table
            old, then = ticks, now
            ns = time.time_ns()
            if xpu:
                pids, mine = card_pids(session, Path(out).parent / OWN, ns)
            else:
                pids = [] if rehearsal else foreign_gpu(session)
            sample = dict(ns=ns, gpu_end_ns=time.time_ns(), gpu_pids=pids,
                          cpu_percent=percent, foreign_percent=active, loadavg=os.getloadavg(), **split)
            if xpu:
                sample["own_gpu_pids"] = mine  # positive control of the correctness stage
            if n % 10 == 0 and not rehearsal:
                sample["gpu"] = stream.latest() if xpu else smi(
                    "--query-gpu=utilization.gpu,clocks.sm,temperature.gpu,power.draw,memory.used", "--format=csv,noheader")
            sample["cost_s"] = time.monotonic() - start
            print(json.dumps(sample), file=log, flush=True)
            n += 1
            time.sleep(max(0.0, PERIOD - (time.monotonic() - start)))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3] == "rehearsal", sys.argv[4:] == ["exclusive"])
