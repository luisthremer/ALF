#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B15 controls. Mutations are made only in a disposable copy of a GPU=host rehearsal."""
import json
import contextlib
import io
import subprocess
import time
import signal
import re
from unittest.mock import patch
import sqlite3
import sys
import tempfile
from pathlib import Path
import os

import rng_profile as profile
import rng_session as session
from resident_science import expect_failure


def controls(root):
    trace = root / "trace.sqlite"
    with sqlite3.connect(trace) as db:
        db.executescript("""
        create table StringIds(id, value);
        insert into StringIds values (1,'nvkernel_gpu_update_mod_gpu_group_uniforms_F1L759_1'),
          (2,'cuStreamSynchronize');
        create table CUPTI_ACTIVITY_KIND_KERNEL(correlationId,shortName,start,end,gridX,blockX);
        insert into CUPTI_ACTIVITY_KIND_KERNEL values (2,1,2,3,1,32);
        create table CUPTI_ACTIVITY_KIND_MEMCPY(correlationId,copyKind,bytes,start,end);
        insert into CUPTI_ACTIVITY_KIND_MEMCPY values (1,1,128,1,2),(3,2,64,3,4);
        create table CUPTI_ACTIVITY_KIND_RUNTIME(nameId);
        insert into CUPTI_ACTIVITY_KIND_RUNTIME values(2);
        """)
        assert profile.trace(trace, 2, 1)["synchronizations"] == 1
        expect_failure("missing launch", lambda: profile.trace(trace, 2, 2))
        db.execute("update CUPTI_ACTIVITY_KIND_MEMCPY set bytes=127 where copyKind=1")
        db.commit()
        expect_failure("wrong trace bytes", lambda: profile.trace(trace, 2, 1))
    expect_failure("no GPU sample", lambda: profile.peak([], 22))
    expect_failure("wrong PID sample", lambda: profile.peak([dict(pid=1, mib=10), dict(pid=2, mib=137)], 2))
    # A same-size setup upload anywhere else in the application cannot replace the assist step.
    with sqlite3.connect(trace) as db:
        db.execute("update CUPTI_ACTIVITY_KIND_MEMCPY set bytes=128 where copyKind=1")
        db.execute("insert into CUPTI_ACTIVITY_KIND_MEMCPY values (4,1,64,5,6)")
    expect_failure("assist after grouped kernel", lambda: profile.trace(trace, 2, 1, groups=1))
    with sqlite3.connect(trace) as db:
        db.execute("update CUPTI_ACTIVITY_KIND_MEMCPY set correlationId=0 where correlationId=4")
    assert profile.trace(trace, 2, 1, groups=1)["assist_bytes"] == 64
    assert profile.peak([dict(pid=22, mib=100), dict(pid=22, mib=137)], 22) == 137
    expect_failure("foreign memory", lambda: profile.peak([dict(pid=23, mib=137)], 22))
    from restart_inventory import copy_initial
    (root / "Temp_0").mkdir()
    (root / "Temp_0/confout_0.g8.h5").write_bytes(b"ALF\n")
    (root / "confout.manifest").write_text(
        "ALF-restart-manifest 1\nowner 0 0 8 Temp_0 h5 4 18C0328B5F8073C8 8 8 16 0\nend\n")
    (root / "copy").mkdir()
    copied = copy_initial(root, root / "copy", 1)
    assert set(copied) == {"confout.manifest", "Temp_0/confout_0.g8.h5"}
    assert all((root / "copy" / x).read_bytes() == (root / x).read_bytes() for x in copied)
    from restart_inventory import inventory, read_set
    try:
        read_set(root, inventory(root), session.prod.bench.workload(4, "mz1"), None, None)
    except ValueError as exc:
        assert "HDF5" in str(exc)
        print("Detected unsupported HDF5 state, copy preserved")
    else:
        raise AssertionError("HDF5 set accepted by text reader")
    (root / "confout.manifest").write_text((root / "confout.manifest").read_text().replace("Temp_0", "../"))
    expect_failure("wrong set folder", lambda: copy_initial(root, root / "copy", 1))
    session.claim(root, "a"*64, "1", "first")
    try:
        session.claim(root, "a"*64, "1", "second")
    except FileExistsError:
        print("Detected repeated session")
    else:
        raise AssertionError("repeat survived")
    with patch.object(session, "identity", side_effect=AssertionError("reached probe in alternate folder")):
        expect_failure("alternate real declaration",
                       lambda: session.declare(root / "other", session.SimpleNamespace(
                           commit="a"*40, rehearsal=False, cpu=0, flags="")))
    pmon = root / "monitor.pmon"
    pmon.write_text("#Date Time gpu pid type\n2026/12/22 12:00:00 0 124 G 4 0\n"
                    "2026/12/22 12:00:00 0 125 C 1 4\n")
    assert session.graphics_clients(pmon) == [124]
    print("Detected graphics client (advisory only)")



def monitoring(root):
    import rng_monitor as monitor
    k = session.k
    with patch.object(monitor, "smi", return_value=None):
        assert monitor.foreign_gpu(8) is None
    with patch.object(monitor, "smi", return_value="1\n2\n"), \
            patch.object(monitor, "processes", return_value={1: (1, 0), 2: (8, 1)}):
        assert monitor.foreign_gpu(8) == [1]
    with patch.object(monitor, "machine", side_effect=[1000, 1000, 1350, 1350]), \
            patch.object(monitor, "processes", side_effect=[{1: (8, 0)}, {1: (8, 300)}]):
        first, _ = monitor.reading(8)
        last, _ = monitor.reading(8)
        assert last - first == 50  # short-lived foreign work, already gone at the second sample
    samples = [dict(ns=10**9*i, gpu_end_ns=10**9*i, gpu_pids=[], cpu_percent=0.) for i in range(6)]
    for damaged in (samples[2:], samples[:4], [samples[0], samples[-1]]):
        assert "gap" in k.busy(damaged, 10**9, 4*10**9)
    samples[3]["cpu_percent"] = 10.
    assert "CPU" in k.busy(samples, 10**9, 4*10**9)
    samples[3]["cpu_percent"] = 0.
    samples[4]["gpu_pids"] = [17]
    assert "GPU" in k.busy(samples, 10**9, 4*10**9)
    assert k.busy(samples, 10**9, 3_900_000_000) == "foreign GPU process"
    assert not k.busy(samples, 10**9, 3*10**9)  # first right bracket is still clear
    samples[4]["gpu_pids"] = []
    samples[1]["cpu_percent"] = 10.
    assert "CPU" in k.busy(samples, 10**9, 4*10**9)
    samples[1]["cpu_percent"] = 0.
    samples[4]["gpu_pids"] = [17]
    watch = session.Watch(root / "monitor", {"data": True})
    watch.samples = samples
    watch.update = lambda end: None
    with patch.object(monitor, "foreign_gpu", return_value=[]):
        watch.before()  # a finished job in an untimed stage or between windows
        watch.window = 10**9
        try:
            watch.before()
        except session.Busy:
            pass
        else:
            raise AssertionError("missed foreign job inside the production window")
        watch.window = None
        samples[2]["cpu_percent"] = 10.
        watch.before()
        samples[2]["cpu_percent"] = 0.
    with patch.object(monitor, "foreign_gpu", return_value=[17]):
        try:
            watch.before()
        except session.Busy:
            pass
        else:
            raise AssertionError("launched while busy")
    assert not k.busy(samples, 4*10**9+1, 5*10**9)
    samples[4]["gpu_end_ns"] += 300_000_000
    for start in (4_050_000_000, 4_300_000_000):
        assert k.busy(samples, start, 5*10**9) == "foreign GPU process"
    assert not k.busy(samples, 4_300_000_001, 5*10**9)
    samples[4]["gpu_pids"] = None
    assert "unreadable" in k.busy(samples, 4_050_000_000, 5*10**9)
    assert "unreadable" in k.busy(samples, 10**9, 3_900_000_000)
    samples[4]["gpu_pids"] = []
    samples[4]["cpu_percent"] = 10.
    assert not k.busy(samples, 4*10**9+1, 5*10**9)
    assert "CPU" in k.busy(samples, 4*10**9-1, 5*10**9)
    samples[4]["cpu_percent"] = 0.
    samples[4]["gpu_pids"] = [17]
    d = dict(cells=[dict(id="clean")], production=[dict(id="disturbed"), dict(id="unrun")])
    session.write(root / "stops.jsonl", dict(stop="GPU busy"))
    for name, rows in (("monitor", samples), ("windows", [
            dict(id="clean", start_ns=1, end_ns=500000000, partial=False),
            dict(id="disturbed", start_ns=10**9, end_ns=3_900_000_000, partial=False)])):
        (root / f"{name}.jsonl").write_text("".join(json.dumps(row)+"\n" for row in rows))
    assert session.repeats(d, root) == ["disturbed", "unrun"]
    samples[4]["gpu_pids"] = []
    samples[2]["cpu_percent"] = None  # restart after previous sample
    assert "gap" in k.busy(samples, 10**9+1, 2*10**9-1)
    assert not k.busy(samples, 1, 10**9-1)
    assert not k.busy(samples, 2*10**9+1, 3*10**9)
    print("Detected missing brackets, local monitor gap, CPU limit, unseen work, unreadable and foreign GPU, stopped tail")


def timing_edits(root, d, digest, a):
    """Make actual edits only in the disposable integration fixture, before any packaging."""
    out = root / "run/runs/0/out"
    case = root / "run" / d["production"][0]["id"]
    path = case / "runs.jsonl"
    rows = session.k.jsonl(path)
    rows[4]["process_s"] *= 2
    for label, file, changed in (
            ("edited kernel ns", out, re.sub(r"(rep index=2 .*? ns=)(\d+)", r"\g<1>1\2", out.read_text(), count=1)),
            ("edited production process_s", path, "".join(json.dumps(r)+"\n" for r in rows))):
        old = file.read_bytes()
        assert old != changed.encode()
        try:
            file.write_text(changed)
            session.assess(root, d, digest, a)
        except ValueError as exc:
            assert "timing" in str(exc), exc
            print("Detected", label, exc)
        else:
            print("SURVIVED", label)
            yield label
        finally:
            file.write_bytes(old)


def dispatch(root):
    """Linux-only control, no GPU calls. Include a detached, TERM-ignoring grandchild."""
    import fcntl
    import rng_guard as guard

    lock = root / "gpu.lock"
    with patch.object(guard.monitor, "foreign_gpu", return_value=[]), \
            patch.object(guard.monitor, "cpu_load", return_value=0.), lock.open("a") as taken:
        fcntl.flock(taken, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert guard.launch(root, "prepare", ["false"], 5) == 4
    for pid, load in (([], 10.), ([123], 0.), (None, 0.)):
        with patch.object(guard.monitor, "foreign_gpu", return_value=pid), \
                patch.object(guard.monitor, "cpu_load", return_value=load):
            for stage in ("prepare", "pack", "analyze"):
                assert guard.launch(root, stage, ["false"], 5) == 4
    print("Detected lock conflict, busy CPU, foreign PID and unreadable GPU before build or packaging")
    sleeper = "trap '' TERM; echo $$ > child; sleep 20 & echo $! > leaf; wait"
    cmd = ["bash", "-c", 'echo $$ > parent; setsid bash -c "$1" & wait', "_", sleeper]
    reap = guard.reap

    def checked_reap():
        assert session.k.jsonl(Path("limits.jsonl"))[-1]["reason"] == "timeout"
        return reap()

    with patch.object(guard.monitor, "require_idle"), patch.object(guard, "reap", checked_reap):
        assert guard.launch(root, "run", cmd, 2) == 124
    for name in ("parent", "child", "leaf"):
        pid = int((Path.cwd() / name).read_text())
        assert not Path(f"/proc/{pid}").exists()
    assert session.k.jsonl(Path("limits.jsonl"))[-1]["reason"] == "timeout"
    with lock.open("a") as released:
        fcntl.flock(released, fcntl.LOCK_EX | fcntl.LOCK_NB)
    print("Detected stage timeout, all three PIDs gone, lock released")


def signal_test(root, sig):
    import fcntl
    # The outer PID is the only one an operator knows. A detached leaf ignores polite stops.
    program = ("import sys; sys.path.insert(0, sys.argv[1]); import rng_guard as g; "
               "g.monitor.require_idle=lambda limit: None; "
               "sys.exit(g.launch(g.Path('.'), 'profile', ['bash','-c',sys.argv[2]], 3))")
    cmd = "echo $$ > parent; setsid bash -c 'trap \"\" TERM; echo $$ > child; sleep 7 & echo $! > leaf; wait' & wait"
    folder = root / sig.name
    folder.mkdir()
    proc = subprocess.Popen([sys.executable, "-B", "-c", program, str(session.HERE), cmd],
                            cwd=folder, start_new_session=True)
    until = time.monotonic() + 2
    while not (folder / "leaf").exists() and time.monotonic() < until:
        time.sleep(.025)
    proc.send_signal(sig)
    rc = proc.wait(timeout=6)
    if sig == signal.SIGKILL:
        time.sleep(3.5)
    else:
        assert rc == 128 + sig
    for name in ("parent", "child", "leaf"):
        pid = int((folder / name).read_text())
        assert not Path(f"/proc/{pid}").exists()
    with (folder / "gpu.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    rows = session.k.jsonl(folder / "limits.jsonl")
    assert rows[-1]["reason"] == ("timeout" if sig == signal.SIGKILL else sig.name)
    assert rows[-1]["supervisor"] == proc.pid
    print("Detected", sig.name, "to supervisor, independent limit, detached descendants gone, lock free")


def limits_test():
    import rng_guard as guard
    # Twelve cases budgeted like L12, four like L16 (one bin -> double).
    inputs = {12: dict(host=1, **{"1": 2, "2": 3, "4": 4}),
              16: dict(host=2, **{"1": 4, "2": 6, "4": 8})}
    limits = guard.budgets(inputs)
    assert limits["run"] == limits["repeat"] == 3600 + 2 * 28 * (22 + 80)
    assert limits["profile"] == 3600 + 2 * 28 * (40 + 4)
    inputs[16]["1"] = 10000
    over = guard.budgets(inputs)
    for stage in ("run", "repeat", "profile"):
        expect_failure("over cap " + stage, lambda: guard.bound(stage, over))
    print("Detected calibrated estimate above each cap")
    proxies = dict(host=3.4, **{"1": 119., "2": 13.6, "4": 13.6})
    limits = guard.budgets({12: proxies, 16: proxies})
    assert guard.bound("run", limits) == 54464
    expect_failure("profile alone over cap", lambda: guard.bound("profile", limits))


def streak_test(root):
    watch = session.Watch(root / "run/monitor.jsonl", dict(data=True, cpu=None))
    watch.update = lambda end: None
    watch.samples = [dict(ns=i, gpu_end_ns=i, gpu_pids=p, cpu_percent=0.)
                     for i, p in enumerate(([1], [1], [], [2], [3], []))]
    with patch.object(session.monitor, "foreign_gpu", return_value=[]):
        watch.before()
        watch.samples.extend(dict(ns=i, gpu_end_ns=i, gpu_pids=p, cpu_percent=0.)
                             for i, p in enumerate(([1], [2], [3], []), 6))
        try:
            watch.before()
        except session.Busy as exc:
            assert str(exc) == "stopped for another user"
        else:
            raise AssertionError("ignored three consecutive foreign samples after the card cleared")
    print("Detected three consecutive foreign samples, including a cleared last sample")


def statistics():
    rows = []
    for gen in "FP":
        for rep in range(4):
            for route in session.prod.ROUTES:
                rows.append(dict(key=f"{gen}-{rep}-{route}", sweeps_s=rep+1 if gen == "F" else 5,
                                 process_s=5 if gen == "F" else 1, demand=dict(proposals=5120)))
    s = session.prod.summary(rows, "1", {"1", "host"})
    assert s["process_s"]["verdict"] == "gain"
    assert s["sweeps_s"]["verdict"] == "regression"
    assert s["sweeps_s"]["speed_P_over_F"]["median"] == .5
    assert s["sweeps_s"]["F"]["median_ns"] == 2.5e9
    rows[-3]["sweeps_s"] = 4
    assert session.prod.summary(rows, "1", {"1"})["sweeps_s"]["verdict"] == "null"
    unranked = session.prod.unranked(rows, "1")
    assert unranked["F"]["sweeps_s"]["median"] == 2.5
    assert "speed_P_over_F" not in unranked
    expect_failure("last pair absent", lambda: session.prod.summary(rows[:-4], "1", {"1"}))


def rehearsal(root):
    """Plant faults at the reader boundary. Keep the original files byte-for-byte unchanged."""
    k = session.k
    digest = k.sha(root / "declared.json")
    d = session.read(root / "declared.json")
    assert not d["data"] and not d["require_offload"]
    a = session.arguments(d)
    a.layout = session.SimpleNamespace(**d["layout"])
    a.pins = {stage: k.sha(root / stage / "finished.json") for stage in session.STAGES if (root / stage).exists()}
    cell = d["production"][0]
    dest = root / "run"
    case = dest / cell["id"]
    path = case / "runs.jsonl"
    original = k.jsonl(path)
    assert len(original) == 36
    read_jsonl = k.jsonl

    def plant(name, change, reason):
        rows = json.loads(json.dumps(original))
        change(rows)
        with patch.object(k, "jsonl", lambda file: rows if file == path else read_jsonl(file)):
            try:
                _, _, faults = session.production_attempt(d, a, dest, cell)
                text = str(faults)
            except ValueError as exc:
                text = str(exc)
            assert reason in text, (name, text)
            print("Detected", name, reason)

    plant("Fortran only", lambda r: r.__setitem__(slice(None), [x for x in r if x["generator"] == "F"]),
          "missing, repeated or misordered")
    plant("missing width 1", lambda r: r.pop(5), "missing, repeated or misordered")
    plant("wrong demand", lambda r: r[8]["demand"].update(uniforms=1), "wrong demand")
    plant("wrong binary", lambda r: r[8].update(binary="other"), "wrong binary")
    plant("changed parameter hash", lambda r: r[8]["inputs"].update(parameters="bad"), "changed parameters")
    plant("lost restart manifest", lambda r: r[8]["initial"].pop("confout.manifest"), "changed warm input")
    plant("profiler in timed command", lambda r: r[8]["command"].insert(0, "nsys"), "unexpected profiler")
    before = Path.read_bytes
    with patch.object(Path, "read_bytes", lambda p: before(p) + (b"\n" if p == case/"P-0-host/parameters" else b"")):
        assert "changed parameters" in str(session.production_attempt(d, a, dest, cell)[2])
    print("Detected changed parameter file")
    read = session.read
    for target, change in [(dest / "session.json", {"tools": {}}), (dest / "session.json", {"exe": "bad"}),
                           (dest / "session.json", {"require_offload": True}),
                           (root / "correctness/passed.json", {"commit": "bad"}),
                           (root / "correctness/passed.json", {"binary": "bad"})]:
        def altered(p):
            return dict(read(p), **change) if p == target else read(p)
        with patch.object(session, "read", altered):
            expect_failure(str(change), lambda: session.verify_inventory(root, d, digest, a))
    proof = root / "correctness/passed.json"

    def lost(p):
        if p == proof:
            raise FileNotFoundError("missing correctness record")
        return read(p)

    with patch.object(session, "read", lost):
        try:
            session.verify_gate(root, d, digest, a)
        except FileNotFoundError:
            print("Detected missing correctness record")
        else:
            raise AssertionError("no correctness proof")
    original_iter = Path.iterdir
    with patch.object(Path, "iterdir", lambda p: iter([*original_iter(p), p / "run/../run/runs"])
                      if p == root else original_iter(p)):
        expect_failure("repeated session", lambda: session.verify_inventory(root, d, digest, a))
    with patch.object(Path, "iterdir", lambda p: (x for x in original_iter(p) if x != root / "profile")):
        expect_failure("missing session", lambda: session.verify_inventory(root, d, digest, a))
    print("All rehearsal controls passed")


@contextlib.contextmanager
def changed(path, contents):
    old = path.read_bytes()
    try:
        path.write_text(contents)
        yield
    finally:
        path.write_bytes(old)


def sealed_faults(root, d, digest, a):
    dest = root / "run"
    case = dest / d["production"][0]["id"]
    info = case / "P-null/info"
    warning = "WARNING: restart Nwrap old=10 new=5"
    for replacement in ("", warning+"0", warning+"\nWARNING: other", warning+"\n"+warning):
        with changed(info, info.read_text().replace(warning, replacement)):
            faults = session.production_attempt(d, a, dest, d["production"][0])[2]
            assert "warning" in faults["P-null"]
    print("Detected missing, wrong, extra and duplicate Nwrap warnings")
    with changed(case / "P-null/exit", "5"):
        faults = session.production_attempt(d, a, dest, d["production"][0])[2]
        assert "wrong exit" in faults["P-null"]
    print("Detected conflicting original exit")
    for file in (dest / "runs.jsonl", case / "runs.jsonl", dest / "runs/0/err", case / "F-warm/stderr",
                 case / "F-warm/exit", root / "calibrate/limits.json"):
        with changed(file, " " + file.read_text()):
            expect_failure("edited " + str(file.relative_to(root)),
                           lambda: session.validate_session(root, d, digest, file.relative_to(root).parts[0]))
    out = dest / "runs/0/out"
    finished = dest / "finished.json"
    seal = session.seal_path(root, d, digest, "run")
    with changed(out, out.read_text().replace(" ns=", " ns=1", 1)):
        forged = session.read(finished)
        forged["timings"]["runs/0"]["raw"] = session.k.sha(out)
        with changed(finished, json.dumps(forged)), changed(seal, json.dumps(session.k.sha(finished))):
            session.validate_session(root, d, digest, "run")
            expect_failure("replaced raw time + completion + local seal",
                           lambda: session.assess(root, d, digest, a))

    profile = root / "profile/finished.json"
    hidden = profile.with_suffix(".interrupted")
    profile.rename(hidden)
    try:
        with patch.dict(a.pins):
            del a.pins["profile"]
            kernel, full = session.assess(root, d, digest, a)
            assert all(t["stage_digests"]["profile"] is None for t in (kernel, full))
            assert all(len(item["records"]) == 36 for item in full["attempts"][case.name])
            assert all(row["status"] == "missing" for row in full["untimed"][case.name].values())
            entry = kernel["cells"][session.k.IDS[1]]
            assert entry["profile"]["status"] == "missing" and entry["attempts"][0]["times_ns"]
            print("Detected missing profile completion, retained timings and explicit missing profiles")
    finally:
        hidden.rename(profile)


def integration_test(root):
    """Exercise all stages on a disposable two-cell fixture. The real CLI must refuse this subset."""
    k = session.k
    os.environ.update(session.ENV, OMP_TARGET_OFFLOAD="DISABLED")
    d = dict(data=False, require_offload=False, directory=str(root), cpu=None, commit="0"*40,
             flags="test only", env=session.ENV, rule=session.RULE, **session.identity(False))
    a = session.arguments(d)
    a.layout = session.seed_layout(a.probe)
    d.update(layout=vars(a.layout), schedules=k.write_schedules(root / "schedules"),
             cells=k.clean_evidence(root)["declared"]["cells"], unavailable={},
             production=[session.prod.specification(a, 4, "mz1")],
             control=session.prod.specification(a, 4, "mz1", "correctness"),
             calibration=[session.prod.specification(a, 4, "su2_0", "calibration")])
    session.write(root / "declared.json", d)
    digest = k.sha(root / "declared.json")
    expect_failure("partial real list", lambda: session.listing(root, digest))
    def stopped_profile(*args):
        profiles(*args)
        watch = args[4]
        # Three completed compute queries followed by an idle reading, before another launch.
        watch.samples.extend(dict(gpu_pids=p, ns=time.time_ns()) for p in ([1], [1], [2], []))
        watch.before()
        raise AssertionError("profile continued after three consecutive foreign samples")

    profiles = session.profiles
    before = session.Watch.before

    def kill_once(watch):
        if watch.path.parent.name == "run" and watch.window is not None and not watch.segment:
            watch.child.kill()
            watch.child.wait(timeout=5)
        before(watch)

    a.pins = {}
    for stage in session.STAGES:
        if stage == "repeat" and not session.repeats(d, root / "run"):
            continue
        if stage == "run":
            with patch.dict(a.pins, calibrate="0"*64):
                expect_failure("wrong published calibration digest before dispatch",
                               lambda: session.session(root, d, digest, a, stage))
            assert not (root / stage).exists()
        if stage == "profile":
            kernel, full = session.assess(root, d, digest, a)
            assert kernel["cells"][k.IDS[1]]["profile"]["status"] == "missing"
            assert all(row["status"] == "missing" for row in full["untimed"]["L4-mz1"].values())
            assert len(full["attempts"]["L4-mz1"][0]["records"]) == 36
            print("Detected unclaimed profile, retained timed attempts")
            finished = root / "repeat/finished.json"
            hidden = finished.with_suffix(".interrupted")
            finished.rename(hidden)
            try:
                with patch.dict(a.pins), changed(root / "repeat/runs.jsonl", "{"):
                    del a.pins["repeat"]
                    kernel, full = session.assess(root, d, digest, a)
                    assert all(t["stage_digests"]["repeat"] is None for t in (kernel, full))
                    entry = kernel["cells"][k.IDS[0]]
                    assert entry["status"] == "missing" and len(entry["attempts"]) == 1
                    assert len(full["attempts"]["L4-mz1"][0]["records"]) == 36
                    print("Detected incomplete repeat, ignored torn output and retained run")
            finally:
                hidden.rename(finished)
        with patch.object(session, "profiles", stopped_profile), patch.object(session.Watch, "before", kill_once), \
                contextlib.redirect_stdout(io.StringIO()) as output:
            assert session.session(root, d, digest, a, stage) == (3 if stage == "profile" else 0)
        a.pins[stage] = output.getvalue().splitlines()[-1].split()[-1]
        assert a.pins[stage] == k.sha(root / stage / "finished.json")
    assert (root / "run/monitor.1.jsonl").exists()
    assert d["cells"][0]["id"] in session.repeats(d, root / "run")
    assert len(k.jsonl(root / "run/windows.jsonl")) == 3
    print("Detected monitor death, interrupted window repeated, other cells completed")
    tables = session.assess(root, d, digest, a)
    assert session.read(root / "profile/stops.jsonl")["stop"] == "stopped for another user"
    print("Detected profile stop for another user, retained completed work")
    assert len(tables[1]["cells"]) == 4 and len(tables[0]["cells"]) == 2
    assert all(not t["data"] and "speed_P_over_F" not in json.dumps(t) for t in tables)
    for history in tables[1]["attempts"].values():
        for attempt in history:
            assert len(attempt["records"]) == 36
            assert not any(attempt["faults"].values()), attempt["faults"]
    for item in tables[1]["untimed"].values():
        assert len(item) == 16 and all("error" not in row for row in item.values()), item
    assert all(t["stage_digests"] == a.pins for t in tables)
    rehearsal(root)
    sealed_faults(root, d, digest, a)
    assert not list(timing_edits(root, d, digest, a)), "unbound times"
    monitor = root / "run/monitor.jsonl"
    old = monitor.read_bytes()
    try:
        monitor.write_bytes(old + b"\n")
        expect_failure("edited monitor log", lambda: session.validate_session(root, d, digest, "run"))
    finally:
        monitor.write_bytes(old)
    # A wrapper reporting exit zero cannot replace a proper harness proof.
    out = next((root / "correctness/check").glob("*-none.out"))
    out.write_text(out.read_text().replace("requests=256", "requests=1"))
    expect_failure("corrupt correctness demand", lambda: session.verify_gate(root, d, digest, a))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        controls(Path(work))
        monitoring(Path(work))
        statistics()
        limits_test()
        streak_test(Path(work))
    if sys.argv[1:] == ["--dispatch"]:
        cwd = Path.cwd()
        with tempfile.TemporaryDirectory() as work:
            os.chdir(work)
            try:
                dispatch(Path(work))
                for sig in (signal.SIGTERM, signal.SIGHUP, signal.SIGINT, signal.SIGKILL):
                    signal_test(Path(work), sig)
            finally:
                os.chdir(cwd)
        sys.exit(0)
    if len(sys.argv) > 1:
        with contextlib.redirect_stdout(io.StringIO()) as log:
            if sys.argv[1] == "--integration":
                with tempfile.TemporaryDirectory() as work:
                    integration_test(Path(work).resolve())
            else:
                rehearsal(Path(sys.argv[1]).resolve())
        print("\n".join(line for line in log.getvalue().splitlines() if line.startswith(("Detected", "All"))))
