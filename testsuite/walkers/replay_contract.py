"""Two-bin replay, complete records, file ownership and process completion."""
import math
import re
from pathlib import Path
import subprocess
import sys
import tempfile

import decision_trace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "GPU.tests"))
import gpu_e2e as e2e
import gpu_replay as gate


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def check_harness(root):
    """Plant equal-total-count corruptions across rank/ID files and a late failure."""
    record, replay = Path(root) / "records", Path(root) / "checks"
    record.mkdir()
    replay.mkdir()
    paths = []
    first, second = "2.5000000000000000E-01", "7.5000000000000000E-01"
    for rank in (0, 1):
        suffix = f"_{rank}_walker_{2*rank}.txt"
        (record / ("replay_decisions" + suffix)).write_text(f"1 {rank} {first}\n5 1 {second}\n")
        f = replay / ("replay_check" + suffix)
        f.write_text(f"1 {rank} -1 -1\n5 1 1 {second}\n")
        paths.append(f)
    try:
        gate.check_events(record, replay)
    except ValueError:
        pass
    else:
        raise AssertionError("host-only run accepted a missing local weight")
    require(len(gate.check_events(record, replay, device_local=True)[1]) == 4, "valid device event refused")
    a, b = [path.read_text() for path in paths]
    line, tail = a.splitlines(keepends=True)
    for label, x, y in (("owner", b, a), ("ordinal", tail + line, b),
                        ("totals", line, b + tail), ("double", line + line, b),
                        ("partial", a[:-1], b), ("nonfinite", a.replace(second, "NaN"), b),
                        ("host site", a.replace(f"5 1 1 {second}", "5 1 -1 -1"), b),
                        ("missing digit", a.replace(second, second[:-1]), b),
                        ("partial sentinel", a.replace(second, "-1"), b)):
        paths[0].write_text(x)
        paths[1].write_text(y)
        try:
            gate.check_events(record, replay, device_local=True)
        except ValueError:
            continue
        raise AssertionError(f"replay comparison accepted {label}")
    info = replay / "info"
    info.write_text("FIN TIME: planted\n")
    failed = subprocess.run([sys.executable, "-c", "raise SystemExit(9)"], check=False)
    require(failed.returncode == 9 and not gate.completed(failed.returncode, replay, 0), "late failure escaped")
    require(gate.completed(0, replay, 0), "normal exit refused")
    info.write_text("")
    require(not gate.completed(0, replay, 0), "missing completion escaped")


REFUSAL = "N_walkers > 1 is not supported"   # the backend's limit on several walkers (argument walkers-refused)


# A GPU build takes the decisions of a slice on the device and refuses to record them for a replay (the host has no weight
# when it asks). There the record of the unforced run is written from the decision trace of the same run (--recorder).
REFUSED_RECORD = "record on the host"


def records_from_trace(path, walkers, ranks=0):
    """replay_decisions files (site, decision, weight) from the trace of a run of `walkers` walkers, `ranks` MPI ranks."""
    rows = [row for f in sorted(path.glob("trace_updates*.txt")) for row in decision_trace.read(f)]
    require(rows and {row.walker for row in rows} == set(range(walkers)), "trace without every walker")
    for wid in range(walkers):
        rank = f"_{wid // (walkers // ranks)}" if ranks else ""
        many = walkers > max(ranks, 1)
        name = "replay_decisions" + rank + (f"_walker_{wid}" if many else "") + ".txt"
        (path / name).write_text("".join(
            f"{ {'local': 1, 'global': 5}[row.move]} {row.decision} {row.weight:.16E}\n" for row in rows if row.walker == wid))


def check_ranks(root, exe, start, launcher, refused, recorder=None):
    """Match rank suffixes to local logical IDs, including the legacy one-walker suffix."""
    e2e.DEBUG_BUILD = True
    options = dict(NSweep="1", NBin="2", Ltau="0", Beta="2.d0", Sequential_scheme='"standard"')
    for count in (1, 2):
        paths = []
        expected = set()
        for wid in range(2 * count):
            suffix = f"_{wid // count}" + (f"_walker_{wid}" if count > 1 else "")
            expected.add("replay_decisions" + suffix + ".txt")
        for mode in ("record", "replay"):
            path = Path(root) / f"mpi-{mode}-{count}"
            e2e.prepare(str(path), start, dict(options, N_walkers=str(count)))
            if paths:
                for name in expected:
                    (path / name).write_bytes((paths[0] / name).read_bytes())
            traced = mode == "record" and recorder
            switches = {} if traced else {"ALF_REPLAY": mode}
            rc = e2e.run(recorder if traced else exe, str(path), switches, launcher)
            log = (path / "stdout").read_text(errors="replace")
            if refused and count > 1:
                require(rc != 0 and not gate.completed(rc, path, 0) and REFUSAL in log,
                        f"{path.name} returned {rc}, several walkers not refused: {log[-750:]}")
                print("PASS two ranks, several walkers refused")
                return
            require(gate.completed(rc, path, 0), f"{path.name} returned {rc}: {log[-750:]}")
            if traced:
                records_from_trace(path, 2 * count, 2)
            require({f.name for f in path.glob("replay_decisions*.txt")} == expected, "rank suffixes")
            paths.append(path)
        a, b = paths
        _, checks = gate.check_events(a, b, device_local=bool(recorder))
        require(len(checks) == 2 * count * 2 * 2 * 20 * 16, "rank events")
        require(all(natural == "-1" if recorder and site == "1" else forced == natural
                    for site, forced, natural, _ in checks), "rank natural decisions")
        for wid in range(2 * count):
            name = f"confout_{wid}"
            require((a / name).read_bytes() == (b / name).read_bytes(), "rank checkpoint")
        print(f"PASS two ranks, {count} local walkers, {len(checks)} decisions")


def main():
    exe, start = (str(Path(x).resolve()) for x in sys.argv[1:3])
    enabled, refused = "enabled" in sys.argv, "walkers-refused" in sys.argv
    e2e.DEBUG_BUILD = True  # write the debug file even when it must be refused
    recorder = str(Path(sys.argv[sys.argv.index("--recorder") + 1]).resolve()) if "--recorder" in sys.argv else None
    with tempfile.TemporaryDirectory(prefix="decisions-") as root:
        if "--mpi" in sys.argv:
            return check_ranks(root, exe, start, " ".join(sys.argv[sys.argv.index("--mpi") + 1:]), refused, recorder)

        def run(name, mode, files=None, nw=1, seed_index=None, refuse=False, grouped=False):
            path = Path(root) / name
            e2e.prepare(str(path), start, dict(NSweep="1", NBin="2", Ltau="0", Beta="5.d0",
                        N_walkers=str(nw), Global_moves=".T.", N_Global="1", Sequential_scheme='"standard"'))
            if grouped:
                cfg = path / "accel_base"
                cfg.write_text(cfg.read_text() + "\nwalker_group_size = 2\n")
            if seed_index is not None:
                lines = (path / "seeds").read_text().splitlines()
                (path / "seeds").write_text(lines[seed_index] + "\n")
            for filename, rows in (files or {}).items():
                (path / filename).write_text("".join(row + "\n" for row in rows))
            switches = {}
            if mode:
                switches["ALF_REPLAY"] = mode
            traced = mode == "record" and recorder and not refuse and enabled
            if traced:
                switches = {}
            rc = e2e.run(recorder if traced else exe, str(path), switches, "")
            log = (path / "stdout").read_text(errors="replace")
            if refuse:
                require(rc != 0 and not gate.completed(rc, path, 0), f"{name} returned {rc}, accepted invalid input")
                expected = refuse if isinstance(refuse, str) else "replay" if enabled else "debug"
                require(expected.lower() in log.lower(), f"{name} {log[-750:]}")
            else:
                require(gate.completed(rc, path, 0), f"{name} returned {rc}: {log[-750:]}")
                if traced:
                    records_from_trace(path, nw)
            return path

        if "--trace" in sys.argv:
            # Exercise the decision (Upgrade2) at widths 2 and 1 with
            # a single forced departure on the last comparison of the run.
            for width in (2, 1):
                original = run(f"original-{width}", "record", nw=width, grouped=width == 2)
                files = {f.name: f.read_text().splitlines() for f in original.glob("replay_decisions*.txt")}
                require(len(files) == width, "missing owner")
                target = files[sorted(files)[-1]]
                site, take, weight = target[-1].split()
                require(site == "1", "last comparison must be a local update")
                target[-1] = f"1 {1-int(take)} {weight}"
                forced = run(f"forced-{width}", "replay", files, nw=width, grouped=width == 2)
                before, after = [decision_trace.read(d / "trace_updates.txt", ("local", "global")) for d in (original, forced)]
                # 2 bins of one sweep: 50 slices up and down with 16 vertices, and one global move
                require(len(before) == len(after) == width * 2 * (2 * 50 * 16 + 1), f"missing trace rows: {len(before)}, {len(after)}")
                natural = [[row._replace(decision=0, phase_re=0, phase_im=0) for row in rows] for rows in (before, after)]
                require(natural[0] == natural[1],
                        f"width {width} trace changed a draw, weight or ratio after forcing")
                require(before[:-1] == after[:-1] and before[-1] != after[-1], "wrong forced comparison")
                print(f"PASS width {width}, {len(after)} original draws and one forced toggle")
            return

        check_harness(root)
        if not enabled:
            run("disabled", "record", refuse=True)
            print("PASS replay disabled")
            return

        if recorder:
            run("record-on-device", "record", refuse=REFUSED_RECORD)
        records = "replay_decisions.txt"
        checks = "replay_check.txt"
        run0 = run("record", "record")
        rows = (run0 / records).read_text().splitlines()
        require({int(row.split()[0]) for row in rows} == {1, 5}, "need local and global events")
        require(sum(row.startswith("5 ") for row in rows) == 2, "one global move per bin")
        require({row.split()[1] for row in rows} == {"0", "1"}, "need accepts and rejects")
        replay = run("replay", "replay", {records: rows})
        require((replay / "confout_0").read_bytes() == (run0 / "confout_0").read_bytes(), "state after replay")

        def compare(record, check):
            require(len(record) == len(check) > 0, "missing or doubled check write")
            for raw, observed in zip(record, check):
                site, take, weight = raw.split()
                which, forced, natural, unforced = observed.split()
                if recorder and site == "1":
                    # the device takes the decision: the check holds no weight (walker-replay-trace compares them)
                    require((which, forced, natural, unforced) == (site, take, "-1", "-1"), "device event mismatch")
                    require(math.isfinite(gate.decision_weight(weight)), "recorded weight")
                    continue
                require((which, forced, natural) == (site, take, take), "event mismatch")
                require(math.isfinite(gate.decision_weight(weight)) and weight == unforced, "unforced weight changed")

        compare(rows, (replay / checks).read_text().splitlines())
        # ES24.16 also represents a three-digit exponent without a marker.
        extreme = rows.copy()
        # a row whose check holds a weight: any on the host, a global move when the device decides the local ones
        k = max(i for i, row in enumerate(rows) if not recorder or row.startswith("5 "))
        extreme[k] = " ".join(rows[k].split()[:2]) + " 1.2500000000000000+100"
        wide = run("wide-exponent", "replay", {records: extreme})
        observed, _ = gate.check_events(wide, wide, device_local=bool(recorder))
        require(observed[k] == 1.25e100, "markerless exponent in the input")
        lines = (wide / checks).read_text().splitlines()
        lines[k] = " ".join(lines[k].split()[:3]) + " 1.2500000000000000-100"
        (wide / checks).write_text("\n".join(lines) + "\n")
        _, events = gate.check_events(wide, wide, device_local=bool(recorder))
        require(events[k][3] == 1.25e-100, "markerless exponent in a replay check")
        swapped = rows.copy()
        swapped[0], swapped[1] = swapped[1], swapped[0]
        require(swapped[0].split()[0] != rows[0].split()[0], "ineffective swap")
        mid = len(rows) // 2
        bad = dict(swapped=swapped, extra=rows + rows[-1:], missing=rows[:mid] + rows[mid+1:],
                   duplicate=rows[:mid] + rows[mid-1:], cut=rows[:-1],
                   partial=rows[:-1] + [rows[-1][:-1]],
                   truncated=rows[:-1] + [rows[-1][:-4]],
                   short=rows[:-1] + [" ".join(rows[-1].split()[:2])],
                   toggle=rows[:-1] + [rows[-1].split()[0] + " 2 0.0000000000000000E+00"],
                   surplus=rows[:-1] + [rows[-1] + " 1"])
        for name, damaged in bad.items():
            run(name, "replay", {records: damaged}, refuse=True)

        if refused:
            # This build runs one walker only: the single-walker contract above holds, two walkers must stop.
            run("multi", "record", nw=2, refuse=REFUSAL)
            print(f"PASS two bins, {len(rows)} single-walker decisions, {len(bad)} refusals, several walkers refused")
            return
        multi = run("multi", "record", nw=2)
        require(not (multi / records).exists(), "walkers shared one cursor")
        inputs = {}
        for wid in range(2):
            single = run(f"single-{wid}", "record", seed_index=1-wid)
            name = f"replay_decisions_walker_{wid}.txt"
            if recorder:
                # on the device a group of two rounds its weights differently from a single walker (1e-11): same decisions,
                # weights within the tolerance of decision-records
                a, b = [[row.split() for row in (d / f).read_text().splitlines()] for d, f in ((single, records), (multi, name))]
                require(len(a) == len(b) and all(x[:2] == y[:2] and math.isclose(float(x[2]), float(y[2]), rel_tol=1e-10)
                                                 for x, y in zip(a, b)), "wrong event owner or order")
            else:
                require((single / records).read_bytes() == (multi / name).read_bytes(), "wrong event owner or order")
            require((single / "confout_0").read_bytes() == (multi / f"confout_{wid}").read_bytes(), "wrong field or stream")
            inputs[name] = (single / records).read_text().splitlines()
        require(len(set(tuple(v) for v in inputs.values())) == 2, "indistinguishable streams")
        def check_totals(path):
            info = (path / "info").read_text()
            for kind, name in (("1", "Acceptance"), ("5", "Glob Acceptance")):
                takes = [int(x[1]) for entries in inputs.values() for x in map(str.split, entries) if x[0] == kind]
                match = re.search(r"^\s*" + name + r"\s*:\s*(\S+)", info, re.M)
                require(match and abs(float(match[1]) - sum(takes) / len(takes)) < 1e-12, name)

        check_totals(multi)
        for group in (False, True):
            rerun = run(f"multi-replay-{group}", "replay", inputs, nw=2, grouped=group)
            check_totals(rerun)
            if group:
                info = (rerun / "info").read_text()
                calls = re.search(r"slices done in one slot call per group: (\d+)", info)
                measures = re.search(r"measurements in one slot call per group: (\d+)", info)
                # Two bins at 50 slices. Each sweep measures slice zero just once.
                require(calls and int(calls[1]) == 2 * 2 * 50, "group slice accounting")
                require(measures and int(measures[1]) == 2 * 99, "group measurement accounting")
            for wid in range(2):
                compare(inputs[f"replay_decisions_walker_{wid}.txt"],
                        (rerun / f"replay_check_walker_{wid}.txt").read_text().splitlines())
                require((rerun / f"confout_{wid}").read_bytes() == (multi / f"confout_{wid}").read_bytes(), "replay owner")
        print(f"PASS two bins, {len(rows)} single-walker decisions, two independent streams, {len(bad)} refusals")


if __name__ == "__main__":
    main()
