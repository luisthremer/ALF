#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B15 controls. Mutations are made only in a disposable copy of a GPU=host rehearsal."""
import json
import contextlib
import io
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
    (root / "confout.manifest").write_text((root / "confout.manifest").read_text().replace("Temp_0", "../"))
    expect_failure("wrong set folder", lambda: copy_initial(root, root / "copy", 1))
    (root / "stderr").write_text("ERROR: restart inventory: cannot continue from ./confout_0.g2: damaged")
    (root / "exit").write_text("1")
    assert not session.prod.bench.refused_null(root, 5)
    print("Detected conflicting original exit")
    session.claim(root, "a"*64, "1", "first")
    try:
        session.claim(root, "a"*64, "1", "second")
    except FileExistsError:
        print("Detected repeated session")
    else:
        raise AssertionError("repeat survived")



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
    samples = [dict(ns=10**9*i, gpu_pids=[], cpu_percent=0.) for i in range(6)]
    for damaged in (samples[2:], samples[:4], [samples[0], samples[-1]]):
        assert "gap" in k.busy(damaged, 10**9, 4*10**9)
    samples[3]["cpu_percent"] = 10.
    assert "CPU" in k.busy(samples, 10**9, 4*10**9)
    samples[3]["cpu_percent"] = 0.
    samples[4]["gpu_pids"] = [17]
    assert "GPU" in k.busy(samples, 10**9, 4*10**9)
    samples[4]["gpu_pids"] = []
    samples[1]["cpu_percent"] = 10.
    assert "CPU" in k.busy(samples, 10**9, 4*10**9)
    samples[1]["cpu_percent"] = 0.
    samples[4]["gpu_pids"] = [17]
    watch = session.Watch(root / "monitor", {"data": True})
    watch.samples = samples
    watch.update = lambda end: None
    with patch.object(monitor, "foreign_gpu", return_value=[]):
        try:
            watch.before()
        except session.Busy:
            pass
        else:
            raise AssertionError("foreign job left between launches")
    require_idle = session.require_idle
    expect_failure("load inside correctness record", lambda: require_idle(samples, 10**9, 4*10**9))
    samples[4]["gpu_pids"] = []
    require_idle(samples, 10**9, 4*10**9)
    samples[4]["gpu_pids"] = [17]
    d = dict(cells=[dict(id="clean")], production=[dict(id="disturbed"), dict(id="unrun")])
    session.write(root / "stops.jsonl", dict(stop="GPU busy"))
    for name, rows in (("monitor", samples), ("windows", [
            dict(id="clean", start_ns=1, end_ns=500000000, partial=False),
            dict(id="disturbed", start_ns=10**9, end_ns=4*10**9, partial=False)])):
        (root / f"{name}.jsonl").write_text("".join(json.dumps(row)+"\n" for row in rows))
    assert session.repeats(d, root) == ["disturbed", "unrun"]
    print("Detected missing brackets, gap, CPU limit, unseen work, unreadable and foreign GPU, stopped tail")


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
    for stage in session.STAGES:
        if stage == "repeat" and not session.repeats(d, root / "run"):
            continue
        assert session.session(root, d, digest, a, stage) == 0
    tables = session.assess(root, d, digest, a)
    assert len(tables[1]["cells"]) == 4 and len(tables[0]["cells"]) == 2
    assert all(not t["data"] and "speed_P_over_F" not in json.dumps(t) for t in tables)
    for history in tables[1]["attempts"].values():
        for attempt in history:
            assert len(attempt["records"]) == 36
            assert all(all("Q4:" in reason for reason in faults) for faults in attempt["faults"].values())
    for item in tables[1]["untimed"].values():
        assert len(item) == 16 and all("error" not in row for row in item.values()), item
    rehearsal(root)
    # A wrapper reporting exit zero cannot replace a proper harness proof.
    out = next((root / "correctness/check").glob("*-none.out"))
    out.write_text(out.read_text().replace("requests=256", "requests=1"))
    expect_failure("corrupt correctness demand", lambda: session.verify_gate(root, d, digest, a))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        controls(Path(work))
        monitoring(Path(work))
        statistics()
    if len(sys.argv) > 1:
        with contextlib.redirect_stdout(io.StringIO()) as log:
            if sys.argv[1] == "--integration":
                with tempfile.TemporaryDirectory() as work:
                    integration_test(Path(work).resolve())
            else:
                rehearsal(Path(sys.argv[1]).resolve())
        print("\n".join(line for line in log.getvalue().splitlines() if line.startswith(("Detected", "All"))))
