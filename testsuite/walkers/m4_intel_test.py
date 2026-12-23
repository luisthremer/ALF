#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14/B15 on a machine whose card query is xpu-smi. The fixture xpu-580701.json is the JSON that
xpu-smi printed on a Max 1550 node (job 580701), trimmed. No GPU, no Slurm, no ssh."""
from contextlib import ExitStack, redirect_stderr, redirect_stdout
import io
import itertools
import json
import math
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import m4_dispatch as dispatch
import m4_machine as machine
import rng_session as rng
import science_build as build
import science_suite as suite

CARD = "Intel(R) Data Center GPU Max 1550"
UUID = "00000000-0000-003a-0000-002f0bd58086"
DRIVER = "I915_23.10.83_PSB_231129.91"
MAX = dict(host="supermuc-ng2", access="batch", card=CARD, driver=DRIVER, query="xpu-smi")
NODE = "i20r03c02s10"
# Slurm calls this cluster sng2 (job 580988); the declaration calls the machine supermuc-ng2.
JOB = dict(SLURM_CLUSTER_NAME="sng2", SLURM_JOB_PARTITION="test", SLURM_JOB_ID="580701",
           SLURM_JOB_NODELIST=NODE, SLURMD_NODENAME=NODE, ZE_AFFINITY_MASK="0", ZE_FLAT_DEVICE_HIERARCHY="FLAT",
           M4_MACHINE=json.dumps(MAX))
PLACE = dict(node=NODE, partition="test", card=CARD, uuid=UUID, driver=DRIVER, tile="0", board="0")
IDLE = f"{CARD}, {UUID}, {DRIVER}, 0"
L40 = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
ABSENT = "not available on this machine"
NT = "not tested (no tool on this machine)"


class Intel(unittest.TestCase):
    def setUp(self):
        self.data = json.loads(Path(__file__).with_name("xpu-580701.json").read_text())
        self.card = self.data["xpu-smi discovery -d 0 -j"]
        self.ps = self.data["xpu-smi ps -d 0 -j"]["device_util_by_proc_list"]
        self.tiles = self.data["xpu-smi stats -d 0 -j"]["tile_level"]
        self.rc, self.missing, self.calls = 0, False, []

        def tool(cmd, **_):
            self.calls.append(cmd[0])
            if cmd[0] != "xpu-smi" or self.missing:
                raise FileNotFoundError(cmd[0])
            return SimpleNamespace(returncode=self.rc, stdout=json.dumps(self.data[" ".join(cmd)]))

        for p in (patch.dict(os.environ, JOB, clear=True), patch("platform.node", return_value=NODE),
                  patch.object(subprocess, "run", side_effect=tool), patch.object(rng.monitor, "processes", return_value={}),
                  patch.object(rng.monitor, "cpu_shares", return_value=(0., {}))):
            p.start()
            self.addCleanup(p.stop)

    def test_reader(self):
        self.assertEqual(machine.xpu_card(), (CARD, UUID, DRIVER, 131072))
        self.assertEqual(machine.bind(MAX), PLACE)
        self.assertEqual(machine.check(MAX, PLACE), f"{CARD}, {UUID}, {DRIVER}")
        self.assertEqual(suite.rtx(expected=IDLE), IDLE)
        asked = []

        def capture(*cmd):
            asked.append(cmd[0])
            return "version"

        with patch.object(rng, "capture", side_effect=capture), patch.object(rng.k, "sha"), patch.object(rng, "read"):
            record = rng.identity(True)
        self.assertEqual(record["gpu"], f"{CARD}, {UUID}, {DRIVER}, 131072 MiB")
        self.assertEqual(record["allocation"], PLACE)
        self.assertIn(ABSENT, record["nsys"])
        self.assertIn("ifx", asked)
        self.assertFalse({"nvfortran", "nvidia-smi", "nsys"} & set(asked + self.calls))

    def test_foreign(self):
        self.assertEqual(rng.monitor.foreign_gpu(11), [])  # the query tool lists itself
        rng.monitor.require_idle(10)
        self.ps += [dict(self.ps[0], process_id=314, process_name="python3"),
                    dict(self.ps[0], process_id=42, process_name="ALF.out")]
        with patch.object(rng.monitor, "processes", return_value={42: (11, 0)}):
            self.assertEqual(rng.monitor.foreign_gpu(11), [314])
        with self.assertRaises(ValueError):
            rng.monitor.require_idle(10)
        with self.assertRaisesRegex(suite.Infrastructure, "foreign"):
            suite.rtx(expected=IDLE)
        self.assertEqual(self.calls.count("nvidia-smi"), 0)

    def test_pins(self):
        machine.bind(MAX)
        for key, bad in (("driver_version", DRIVER + "1"), ("device_name", CARD + "A"), ("uuid", UUID[:-1] + "1")):
            with self.subTest(key=key), patch.dict(self.card, {key: bad}), self.assertRaises(ValueError):
                machine.bind(MAX)  # the last one is a second board inside one job
        with patch.dict(self.card, uuid="GPU-12345678-0000-0000-0000-000000000001"), \
                patch.dict(os.environ), self.assertRaises(ValueError):
            del os.environ["M4_GPU_UUID"]
            machine.bind(MAX)
        for key in ("SLURM_CLUSTER_NAME", "ZE_AFFINITY_MASK", "ZE_FLAT_DEVICE_HIERARCHY"):
            with self.subTest(key=key), patch.dict(os.environ, {key: "1"}), self.assertRaises(ValueError):
                machine.bind(MAX)
        # The name of the declaration is not the name Slurm gives the cluster; another cluster's name is refused.
        for name in ("supermuc-ng2", "sng", "julia2"):
            with self.subTest(cluster=name), patch.dict(os.environ, SLURM_CLUSTER_NAME=name), self.assertRaises(ValueError):
                machine.bind(MAX)
        for wrong in (dict(MAX, query="nvidia-smi"), {k: v for k, v in MAX.items() if k != "query"},
                      dict(MAX, card="NVIDIA L40"), dict(MAX, uuid=UUID), dict(MAX, access="ssh", uuid=UUID),
                      dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42", query="xpu-smi")):
            with self.subTest(wrong=wrong), self.assertRaises(ValueError):
                machine.model(wrong)
        for wrong in (dict(PLACE, card=CARD + "A"), dict(PLACE, driver=DRIVER + "1"), dict(PLACE, uuid="GPU-" + UUID),
                      {k: v for k, v in PLACE.items() if k != "tile"}, {k: v for k, v in PLACE.items() if k != "node"},
                      {k: v for k, v in PLACE.items() if k != "board"}, dict(PLACE, board="1"), dict(PLACE, tile="2")):
            with self.subTest(wrong=wrong), self.assertRaises(ValueError):
                machine.check(MAX, wrong)

    def test_unknown(self):
        def unknown(card=True):
            self.assertIsNone(rng.monitor.foreign_gpu(11))  # never [] = idle
            with self.assertRaises(ValueError):
                rng.monitor.require_idle(10)
            with self.assertRaises(suite.Infrastructure):
                suite.rtx(expected=IDLE)
            if card:
                with self.assertRaises(ValueError):
                    machine.bind(MAX)

        self.rc = 46  # the return value of the plain discovery call on that node
        unknown()
        self.rc, self.missing = 0, True
        unknown()
        self.missing = False
        self.assertEqual(rng.monitor.foreign_gpu(11), [])
        for bad in ({"process_id": "314", "process_name": "ALF.out"}, {"process_id": 314}, "text"):
            self.ps.append(bad)
            with self.subTest(bad=bad):
                self.assertIsNone(rng.monitor.foreign_gpu(11))
            self.ps.pop()
        with patch.dict(self.data, {"xpu-smi ps -d 0 -j": {"error": "no device"}}):
            self.assertIsNone(rng.monitor.foreign_gpu(11))
        # The tool always lists itself (jobs 580701 and 580727). Without its row the list does not work: not idle.
        own = self.ps.pop()
        self.assertEqual(self.ps, [])
        unknown(card=False)
        self.ps.append(dict(own, process_id=314, process_name="ALF.out"))
        unknown(card=False)

    def test_samples(self):
        sample = machine.xpu_stats()
        self.assertEqual(sample["power_W"], 217.85)
        self.assertEqual(sample["tiles"][0], dict(utilization_percent=0.0, frequency_MHz=1300, power_W=53.57,
                                                  memory_MiB=202.1484375))
        self.assertEqual(sample["tiles"][1]["memory_MiB"], 192.2734375)
        self.assertIn(ABSENT, sample["temperature_C"])
        use = next(x for x in self.tiles[1]["data_list"] if x["metrics_type"] == "XPUM_STATS_GPU_UTILIZATION")
        for value in (0.01, 100.5, None, -1, "0"):  # the second tile is busy or unreadable
            use["value"] = value
            with self.subTest(value=value), self.assertRaises(suite.Infrastructure):
                suite.rtx(expected=IDLE)
        use["value"] = 0.0
        self.tiles.pop()
        self.assertIsNone(machine.xpu_stats())
        with self.assertRaises(suite.Infrastructure):
            suite.rtx(expected=IDLE)

    def test_query_cost(self):
        """A call takes 1.0 to 1.6 s on the node (job 580752). What each guard may spend on it."""
        real = subprocess.run.side_effect

        spans = {}

        def slow(cmd, **kwargs):
            start = time.monotonic()
            time.sleep(0.3)
            spans[cmd[1]] = (start, time.monotonic())
            return real(cmd, **kwargs)

        # B14 F3: name and process list are asked at the same time, the utilisation alone after them. The card counts
        # the query tool: with all three at once an idle card read above 0 in 12 of 15 checks (job 580994).
        with patch.object(subprocess, "run", side_effect=slow):
            start = time.monotonic()
            self.assertEqual(suite.rtx(expected=IDLE), IDLE)
            self.assertLess(time.monotonic() - start, 0.75)  # one after the other: 0.9 s
        self.assertEqual(sorted(self.calls), ["xpu-smi"] * 3)
        self.assertEqual(sorted(spans), ["discovery", "ps", "stats"])
        for other in ("discovery", "ps"):
            self.assertLessEqual(spans[other][1], spans["stats"][0])  # no other query while the utilisation is read
        # B15 before a process: the answer of the sampler, which update() has just waited for, and no call of its own.
        del self.calls[:]
        watch = rng.Watch(Path("absent/run/monitor.jsonl"), dict(data=True, machine=MAX, cpu=None))
        with patch.object(watch, "update") as update:
            for pids, refused in (([], False), ([314], True), (None, True)):
                watch.samples = [dict(ns=1, gpu_pids=[7], cpu_percent=0.), dict(ns=2, gpu_pids=pids, cpu_percent=0.)]
                with self.subTest(pids=pids):
                    if refused:
                        with self.assertRaisesRegex(rng.Busy, "foreign GPU process or unreadable query"):
                            watch.before()
                    else:
                        watch.before()
            self.assertEqual(update.call_count, 3)
            self.assertLessEqual(time.time_ns() - update.call_args[0][0], 2_000_000_000)  # the 1.5 s of the code
        self.assertEqual(self.calls, [])
        nvidia = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
        watch = rng.Watch(Path("absent/run/monitor.jsonl"), dict(data=True, machine=nvidia, cpu=None))
        watch.samples = [dict(ns=2, gpu_pids=[], cpu_percent=0.)]
        with patch.object(watch, "update"), patch.object(rng.monitor, "foreign_gpu", return_value=[]) as direct:
            watch.before()
        self.assertEqual(direct.call_count, 1)  # as before
        # B15 sampler: the ten-second values come from the stream, never from a call inside the one-second loop.
        self.assertEqual(machine.xpu_dump(10), ["xpu-smi", "dump", "-d", "0", "-m", "0,1,2,3,18", "-i", "10"])
        ticks = iter(range(11))

        def tick(seconds):
            if next(ticks, None) is None:
                raise KeyboardInterrupt

        stream = SimpleNamespace(latest=lambda: dict(row="20:34:13.092,    0, 0.00"))
        with tempfile.TemporaryDirectory() as work, patch.object(rng.monitor, "Stream", return_value=stream) as start, \
                patch.object(rng.monitor, "card_pids", return_value=([], [])), \
                patch.object(rng.monitor, "reading", return_value=(0, {})), \
                patch.object(rng.monitor.time, "sleep", side_effect=tick), self.assertRaises(KeyboardInterrupt):
            log = Path(work) / "monitor.jsonl"
            try:
                rng.monitor.main(str(log), 11, False)
            finally:
                samples = [json.loads(line) for line in log.read_text().splitlines()]
        self.assertEqual(start.call_args[0][0], machine.xpu_dump(10))
        self.assertEqual([i for i, sample in enumerate(samples) if "gpu" in sample], [0, 10])
        self.assertEqual(samples[10]["gpu"], stream.latest())
        self.assertEqual(self.calls, [])

    def test_watcher_and_check(self):
        """The trial's board watcher asks `ps` from its own thread. None of its queries may run while a check reads the
        utilisation: together they make an idle card read above 0 (job 580994; trial 581101 stopped at its first check)."""
        real = subprocess.run.side_effect
        spans, done = [], threading.Event()

        def slow(cmd, **kwargs):
            start = time.monotonic()
            time.sleep(0.05)
            out = real(cmd, **kwargs)
            spans.append((cmd[1], threading.get_ident(), start, time.monotonic()))
            return out

        def watch():
            while not done.is_set():
                machine.xpu_own(os.getpid())

        with patch.object(subprocess, "run", side_effect=slow):
            watcher = threading.Thread(target=watch, daemon=True)
            watcher.start()
            try:
                for _ in range(5):
                    self.assertEqual(suite.rtx(expected=IDLE), IDLE)  # F3 itself: declared card, empty list, exactly 0
            finally:
                done.set()
                watcher.join(10)
        stats = [span for span in spans if span[0] == "stats"]
        self.assertEqual(len(stats), 5)
        for _, _, begin, end in stats:
            self.assertFalse([span for span in spans if span[0] != "stats" and span[2] < end and span[3] > begin],
                             "another query ran while the utilisation was read")
        self.assertTrue([span for span in spans if span[0] == "ps" and span[1] == watcher.ident])  # the watcher did ask

    def test_step_limits(self):
        """#376 addendum of 2026-12-23: a step limit of this machine is twice its planned launches times the measured
        time per launch with its card checks, never below the declared limit. Trial rehearsal 581116: 147 launches in
        896.1 s, 6.1 s per launch. S5 has 432 launches here, without the HDF5 rows. Other machines keep the declared
        limits."""
        per_launch, launches = 6.1, {1: 36, 2: 16, 3: 376, 4: 128, 5: suite.launches()}
        self.assertEqual(launches[5], 432)
        self.assertLessEqual(896.1 / 147, per_launch)
        declared = {1: 900, 2: 3600, 3: 1800, 4: 1800, 5: 900, 6: 600}
        self.assertEqual(suite.LIMITS, declared)
        expected = {**declared, **{step: max(declared[step], math.ceil(2 * n * per_launch)) for step, n in launches.items()}}
        self.assertEqual(expected, {1: 900, 2: 3600, 3: 4588, 4: 1800, 5: 5271, 6: 600})
        self.assertEqual(suite.limits(), expected)
        self.assertEqual(dispatch.XPU["trial"], math.ceil((expected[5] + 300) / 60))
        self.assertEqual(dispatch.XPU["device"], math.ceil((sum(expected.values()) + 1200) / 60))
        self.assertEqual((dispatch.XPU["trial"], dispatch.XPU["device"]), (93, 300))
        with patch.dict(os.environ, M4_MACHINE=json.dumps(L40)):
            self.assertEqual(suite.limits(), declared)
            self.assertEqual(suite.launches(), 864)

    def test_hdf5_rows(self):
        """The GPU build of this machine refuses the HDF5 rows of S5. They leave its device rows by name, nobody else's."""
        cross, forced = [4, 5, 6, 7, 9, 11, 12, 13], [9, 11, 13, 14]
        names = {f"{rng}-{how}hdf5-{case}-{route}": items for rng in ("fortran", "philox") for case in ("mz1", "su2_1")
                 for how, routes, items in (("", ("HH", "DD", "HD", "DH"), cross), ("forced-", ("HD", "DH"), forced))
                 for route in routes}
        self.assertEqual(len(names), 24)
        device, trial_rows, initial = (suite.catalog(phase) for phase in ("device", "trial", "initial"))
        self.assertEqual((len(device), len(trial_rows)), (124, 24))
        self.assertFalse([key for key in (*device, *trial_rows) if "hdf5" in key])
        self.assertEqual({key: row["items"] for key, row in suite.unsupported().items()}, names)
        with patch.dict(os.environ, M4_MACHINE=json.dumps(L40)):
            full = suite.catalog("device")
            self.assertEqual((len(full), len(suite.catalog("trial")), suite.unsupported()), (148, 48, {}))
            self.assertEqual(suite.catalog("device", MAX), device)  # the declaration decides, not the reader's shell
            self.assertEqual(suite.catalog("initial"), initial)  # the CPU phases do not depend on the machine
        self.assertEqual({**device, **suite.unsupported()}, full)
        self.assertLessEqual(names.keys(), initial.keys())

    def test_hdf5_report(self):
        """The report runs on another computer without M4_MACHINE. It counts the 24 rows as unsupported, nothing else."""
        names = suite.unsupported()
        reason = ("not supported on this machine: the GPU=intel build refuses several walkers and Philox with HDF5 "
                  "checkpoints (limits walkers_builds, philox_builds)")
        with patch.dict(os.environ):
            del os.environ["M4_MACHINE"]
            for m, refused in ((MAX, names), (L40, {})):
                with self.subTest(m=m["host"]):
                    listed, items, table, failures, _ = report(m, suite.catalog("device", m))
                    declared = {k: v for k, v in listed.items() if not k.startswith("device/")}
                    self.assertEqual(declared, suite.LIMITATIONS)
                    self.assertEqual({k: v for k, v in listed.items() if k not in declared},
                                     {f"device/{k}: {reason}": row["items"] for k, row in refused.items()})
                    self.assertEqual([row["key"] for kind in failures.values() for row in kind], ["independent-review"])
                    for i in range(1, 17):
                        part = [k for k, ids in listed.items() if i in ids]
                        self.assertEqual(items[i]["unsupported"], part)
                        self.assertFalse({"device/" + k for k in refused} & {row["key"] for row in items[i]["required"]})
                        n = str(len(items[i]["required"]))
                        columns = ("planned", "attempted", "passed", "failed", "missing", "unsupported", "status")
                        row = [table[i][k] for k in columns]
                        self.assertEqual([*row[:-1], row[-1].split(",")[0]], [n, n, n, "0", "0", str(len(part)), "PASS"])
            # Only these rows are excused: a missing text row and a run with other rows than the declared machine's fail.
            _, _, table, failures, _ = report(MAX, suite.catalog("device", MAX), gone="philox-text-mz1-DD")
            self.assertEqual((table[9]["missing"], table[9]["status"].split(",")[0]), ("1", "FAIL"))
            self.assertIn("device/philox-text-mz1-DD", [row["key"] for row in failures["missing"]])
            for m, other in ((MAX, L40), (L40, MAX)):
                _, _, table, failures, _ = report(m, suite.catalog("device", other))
                self.assertEqual(table[9]["status"].split(",")[0], "FAIL")
                self.assertIn("wrong ledger", {row["failure"] for kind in failures.values() for row in kind})

    def test_hdf5_not_tested(self):
        """An item that lost HDF5 rows on this machine says NOT TESTED in words: in its file, in the table and in
        limits.json. Its verdict over the rows that ran stays; on another machine nothing is added."""
        text = "HDF5 restart on the device NOT TESTED on this machine"
        lost = {4: 16, 5: 16, 6: 16, 7: 16, 9: 24, 11: 24, 12: 16, 13: 24, 14: 8}
        with patch.dict(os.environ):
            del os.environ["M4_MACHINE"]
            _, items, table, _, untested = report(MAX, suite.catalog("device", MAX))
            for i in range(1, 17):
                with self.subTest(item=i):
                    note = f"{text}: {lost[i]} rows not supported" if i in lost else None
                    self.assertEqual(items[i].get("not_tested"), note)
                    self.assertEqual(table[i]["status"], f"PASS, {note}" if note else "PASS")
            self.assertEqual(untested, [f"{text}: 24 rows not supported, items A4, A5, A6, A7, A9, A11, A12, A13, A14"])
            _, _, table, _, _ = report(MAX, suite.catalog("device", MAX), gone="philox-text-mz1-DD")
            self.assertEqual(table[9]["status"], f"FAIL, {text}: 24 rows not supported")
            _, items, table, _, untested = report(L40, suite.catalog("device", L40))
            self.assertEqual(untested, [])
            self.assertFalse([i for i in range(1, 17) if "not_tested" in items[i] or table[i]["status"] != "PASS"])

    def test_stream(self):
        # The lines that `xpu-smi dump` printed in job 580701, from a stand-in that keeps running like the tool.
        lines = ("Timestamp, DeviceId, GPU Utilization (%), GPU Power (W), GPU Frequency (MHz), GPU Core Temperature "
                 "(Celsius Degree), GPU Memory Utilization (%), GPU Memory Used (MiB)",
                 "20:34:13.092,    0, 0.00, 265.61, 1300.00,  N/A, 0.30, 394.42",
                 "20:34:14.092,    0, 0.00, 191.26, 0.00,  N/A, 0.30, 394.42")
        script = "sleep 0.3; " + "; ".join(f"echo '{line}'" for line in lines) + "; sleep 30"
        stream = rng.monitor.Stream(["bash", "-c", script])
        self.addCleanup(stream.child.kill)
        self.assertIsNone(stream.latest())  # nothing yet: recorded as null, not invented
        until = time.monotonic() + 10
        while (stream.latest() or {}).get("row") != lines[2] and time.monotonic() < until:
            time.sleep(0.05)
        latest = stream.latest()
        self.assertEqual((latest["header"], latest["row"]), (lines[0], lines[2]))
        self.assertLess(latest["age_s"], 5)
        time.sleep(0.2)
        self.assertGreater(stream.latest()["age_s"], latest["age_s"])  # the age of the line is on record
        self.assertIsNone(rng.monitor.Stream(["/nonexistent/xpu-smi"]).latest())

    def test_profile(self):
        reason = "profile refused: nsys .* not available on this machine"
        with self.assertRaisesRegex(ValueError, reason):
            dispatch.script(SimpleNamespace(stage="profile"), MAX, "a" * 40)
        with self.assertRaisesRegex(ValueError, reason):
            rng.session(Path("absent"), {"data": True, "machine": MAX}, "d" * 64, None, "profile")
        machine.profile_tool(dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42"))

    def tables(self, on=MAX, root=Path("absent"), pins=None, selected=(), load=None, failures=None, kernel=None):
        """The judge on one device kernel cell and one production cell without any profile."""
        rows = [dict(key=f"{g}-{i}-{route}", process_s=2., sweeps_s=1., demand=dict(proposals=8))
                for i in range(4) for g in "FP" for route in rng.prod.ROUTES]
        rows = [dict(row, start_ns=2*n + 1, end_ns=2*n + 2) for n, row in enumerate(rows)]
        d = dict(machine=on, data=True, allocation={}, commit="a", cells=[dict(id="k", target="device")],
                 production=[dict(id="p", generators="FP", phase="production",
                                  order=[dict(key="P-0-" + route) for route in rng.prod.ROUTES])])
        entry = dict(status="valid", reasons=[], attempts=[], rates={"P": 1}, speed_P_over_F=dict(median=2.), verdict="gain",
                     F={"median_ns": 2}, P={"median_ns": 1})
        entry.update(kernel or {})
        stage = {"run": {"p": dict(load=load, partial=False, start_ns=0, end_ns=100)}}
        samples = [dict(ns=t, cost_s=0.) for t in (1, 2)]
        with patch.object(rng, "verify_inventory", return_value=list(selected)), \
                patch.object(rng, "attempts", return_value=stage), \
                patch.object(rng, "production_attempt", return_value=(rows, {}, failures or {})), \
                patch.object(rng.k, "kernel_report", return_value={"cells": {"k": entry}}), \
                patch.object(rng.k, "grouping_effect"), patch.object(rng, "read", return_value={"allocation": {}}), \
                patch.object(rng, "graphics_clients", return_value=[]), \
                patch.object(rng.k, "monitor_samples", return_value=samples):
            return rng.assess(root, d, "D", SimpleNamespace(pins=pins or {}))

    def test_tables(self):
        tables = self.tables()
        for table in tables:
            self.assertEqual(table["monitor"]["profile"]["status"], NT)
            # V14 and the comparison at tolerance 0 need no nsys, but they are part of the profile stage and are lost
            # with it on this machine: the tables must say so (review of PR 435).
            self.assertEqual(set(table["plan_rows"]),
                             {"A3", "A4", "M11", "M22", "M24", "M25", "V7", "V14", "R", "profile against timed"})
            self.assertIn("unfused width-one diagnostic", table["plan_rows"]["V14"]["value"])
            self.assertIn("tolerance 0", table["plan_rows"]["profile against timed"]["value"])
            self.assertTrue(all(row["status"] == NT for row in table["plan_rows"].values()))
            self.assertIn(ABSENT, table["monitor"]["run"]["graphics_pids_advisory"])
        # Owner's directive of 2026-12-23: the absent tool is on record and does not withhold the ranking.
        entry = tables[0]["cells"]["k"]
        self.assertEqual((entry["status"], entry["reasons"], entry["profile"]), ("valid", [], dict(status=NT)))
        self.assertEqual((entry["speed_P_over_F"], entry["verdict"], entry["rates"]), (dict(median=2.), "gain", {"P": 1}))
        self.assertEqual((entry["F"], entry["P"]), ({"median_ns": 2}, {"median_ns": 1}))
        self.assertIn("profile " + NT, entry["profile_note"])
        for route in rng.prod.ROUTES:
            for kind in ("trace", "memory"):
                self.assertEqual(tables[1]["untimed"]["p"][f"{kind}/P-0-{route}"], dict(status=NT, data=False))
            row = tables[1]["cells"]["p/" + route]
            self.assertEqual((row["status"], row["reasons"]), ("valid", []))
            self.assertIn("speed_P_over_F", row["process_s"])
            self.assertIn("profile " + NT, row["profile_note"])

    def test_tables_withheld(self):
        """Only the absent tool is excused. Every other fault, and a missing profile elsewhere, counts as before."""
        nvidia = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
        with tempfile.TemporaryDirectory() as work:
            (Path(work) / "profile").mkdir()
            for name, case in (("NVIDIA", dict(on=nvidia)), ("pin", dict(pins=dict(profile="0"*64))),
                               ("folder", dict(root=Path(work)))):
                with self.subTest(name=name):
                    kernel, full = self.tables(**case)
                    entry = kernel["cells"]["k"]
                    self.assertEqual(entry["status"], "missing")
                    self.assertFalse({"rates", "speed_P_over_F", "verdict", "F", "P", "profile_note"} & set(entry))
                    for row in full["cells"].values():
                        self.assertEqual(row["status"], "missing")
                        self.assertFalse({"process_s", "profile_note"} & set(row))
        for name, case, status, reason in (("load", dict(load="foreign CPU"), "missing", "foreign CPU"),
                                           ("repeat", dict(selected=["p"]), "missing", "incomplete repeat")):
            with self.subTest(name=name):
                for row in self.tables(**case)[1]["cells"].values():
                    self.assertEqual(row["status"], status)
                    self.assertIn(reason, str(row["reasons"]))
                    self.assertFalse({"process_s", "profile_note"} & set(row))
        cells = self.tables(failures={"P-1-2": "wrong state"})[1]["cells"]
        self.assertEqual({cid: row["status"] for cid, row in cells.items()},
                         {"p/host": "valid", "p/1": "valid", "p/2": "invalid", "p/4": "valid"})
        self.assertNotIn("process_s", cells["p/2"])
        for status in ("invalid", "missing"):
            entry = self.tables(kernel=dict(status=status, reasons=["fault"]))[0]["cells"]["k"]
            self.assertEqual((entry["status"], entry["reasons"], entry["profile"]["status"]), (status, ["fault"], NT))
            self.assertNotIn("profile_note", entry)


class Control(unittest.TestCase):
    """Positive control. xpu-580727.json holds the process lists of boards 0 and 1 of job 580727, sampled while ALF
    ran on FLAT tile 0, 2 and 1 (launched wrapper and its child ALF.out), and of the idle boards afterwards."""
    def setUp(self):
        self.runs = json.loads(Path(__file__).with_name("xpu-580727.json").read_text())
        self.run, self.asked = "tile 0", []
        parents = {39485: 39482, 46794: 46791, 50298: 50294}

        def tool(cmd, **_):
            self.asked.append(" ".join(cmd))
            return SimpleNamespace(returncode=0, stdout=json.dumps(self.runs[self.run][" ".join(cmd)]))

        for p in (patch.dict(os.environ, JOB, clear=True), patch.object(subprocess, "run", side_effect=tool),
                  patch("platform.node", return_value=NODE),
                  patch.object(machine, "parent", side_effect=lambda pid: parents.get(pid, 1))):
            p.start()
            self.addCleanup(p.stop)

    def test_board(self):
        for tile, board in (("0", "0"), ("1", "0"), ("2", "1"), ("3", "1")):
            with self.subTest(tile=tile), patch.dict(os.environ, ZE_AFFINITY_MASK=tile):
                self.assertEqual(machine.board(), board)
                machine.xpu_pids()
                self.assertEqual(self.asked[-1], f"xpu-smi ps -d {board} -j")
        with patch.dict(os.environ, M4_GPU_UUID=UUID):
            self.assertEqual(machine.allocation(MAX), PLACE)
        del os.environ["ZE_AFFINITY_MASK"]
        self.assertIsNone(machine.xpu_pids())  # no tile, no board: unknown

    def test_own_process(self):
        self.assertEqual(machine.xpu_own(39482), [39485])  # the child of the launch, not the launch itself
        machine.seen(machine.xpu_own(39482), "trial")
        self.assertEqual(machine.xpu_own(39485), [])
        self.assertEqual(machine.xpu_own(1234), [])  # listed, but not a process of this launch
        self.run = "tile 1"  # the second tile of the same board
        self.assertEqual(machine.xpu_own(50294), [50298])
        refusal = "trial refused: no own ALF process was seen on board 0 of xpu-smi .tile 0."
        self.run = "tile 2"  # this run was on board 1, the guard of tile 0 watches board 0
        self.assertEqual(machine.xpu_own(46791), [])
        with self.assertRaisesRegex(ValueError, refusal):
            machine.seen(machine.xpu_own(46791), "trial")
        with patch.dict(os.environ, ZE_AFFINITY_MASK="2"):
            self.assertEqual(machine.xpu_own(46791), [46794])
        self.run = "idle"  # never seen
        self.assertEqual(machine.xpu_own(39482), [])
        with self.assertRaisesRegex(ValueError, refusal):
            machine.seen(machine.xpu_own(39482), "trial")
        with patch.dict(self.runs["idle"], {"xpu-smi ps -d 0 -j": {"device_util_by_proc_list": []}}):
            self.assertIsNone(machine.xpu_own(39482))
            with self.assertRaisesRegex(ValueError, refusal):
                machine.seen(machine.xpu_own(39482), "trial")

    def test_own_record(self):
        """B15, "a process not of this session" is foreign: a process that the stage started itself is of this session
        also after it has ended. Job 581158: a kernel check of the stage lived 0.5 s, the card query that listed it took
        0.9 s, the process was gone at the lookup and counted as foreign. The stage records every process it has run."""
        with tempfile.TemporaryDirectory() as work, patch.object(rng.monitor, "RECORD_WAIT", 0.):
            log = Path(work) / "own.jsonl"
            good = json.dumps(dict(pid=4242, start_ns=100, end_ns=150)) + "\n"
            log.write_text(good)
            listed, table = [4242], {}

            def card(since, session=11):
                with patch.object(machine, "xpu_pids", return_value=list(listed)), \
                        patch.object(rng.monitor, "processes", return_value=dict(table)), \
                        patch.object(machine, "own", return_value=[]):  # the lookup by parents finds nothing
                    return rng.monitor.card_pids(session, log, since)

            # 1 The case of job 581158: gone at the lookup, recorded, ended after this query began (150 >= 120).
            self.assertEqual(card(120), ([], [4242]))
            self.assertEqual(card(150), ([], [4242]))
            # 2 A PID that the stage did not record is foreign as before, with or without a recorded one beside it.
            listed[:] = [4242, 999]
            self.assertEqual(card(120), ([999], [4242]))
            listed[:] = [999]
            self.assertEqual(card(120), ([999], []))
            # 3 A recorded PID used again by another process is foreign: the recorded process had ended before this
            # query began (the other one gone at the lookup), or the PID is alive in another session (the record is
            # never asked for a live process).
            listed[:] = [4242]
            self.assertEqual(card(151), ([4242], []))
            self.assertEqual(card(300), ([4242], []))
            table[4242] = (55, 0)
            self.assertEqual(card(120), ([4242], []))
            # A live process of this session is not foreign, recorded or not, as before.
            table[4242] = (11, 0)
            self.assertEqual(card(300), ([], []))
            table.clear()
            # 4 An unreadable complete line voids the whole record, wherever it stands and whatever it was: nothing is
            # excused then. (Review of PR 439: a damaged end of a record must not leave a PID excused for ever.)
            for bad in ('{"pid": 4242, "start_ns": 100, "end_ns"\n', "\n", '{"pid": 4242, "start_ns": 100}\n',
                        '{"pid": "4242", "start_ns": 100, "end_ns": 150}\n', '{"pid": 7, "start_ns": 9, "end_ns": 5}\n',
                        "[1, 2, 3]\n"):
                for text in (bad + good, good + bad, good + bad + good):
                    log.write_text(text)
                    with self.subTest(text=text):
                        self.assertEqual(card(120), ([4242], []))
            # A last line without its end is still being written: it alone does not count, the lines before it do.
            log.write_text(good + '{"pid": 999, "start_ns": 100, "end')
            listed[:] = [4242, 999]
            self.assertEqual(card(120), ([999], [4242]))
            # A record that begins in the future is not of this stage's clock.
            log.write_text(json.dumps(dict(pid=4242, start_ns=2**62, end_ns=2**62 + 5)) + "\n")
            listed[:] = [4242]
            self.assertEqual(card(120), ([4242], []))
            # 5 The stage writes the line right after it has reaped the process and read its clocks: the sampler looks
            # once more after a short wait before it calls a gone PID foreign. Without a line it stays foreign.
            log.unlink()
            with patch.object(rng.monitor.time, "sleep", side_effect=lambda seconds: log.write_text(good)) as wait:
                self.assertEqual(card(120), ([], [4242]))
            self.assertEqual(wait.call_count, 1)
            log.unlink()
            with patch.object(rng.monitor.time, "sleep") as wait:
                self.assertEqual(card(120), ([4242], []))
            self.assertEqual(wait.call_count, 1)
            # No wait when nothing is in doubt, and an unreadable query is still no answer.
            log.write_text(good)
            with patch.object(rng.monitor.time, "sleep") as wait:
                self.assertEqual(card(120), ([], [4242]))
                table[999] = (11, 0)
                listed[:] = [999]
                self.assertEqual(card(120), ([], []))
            self.assertEqual(wait.call_count, 0)
            with patch.object(machine, "xpu_pids", return_value=None):
                self.assertEqual(rng.monitor.card_pids(11, log, 120), (None, None))

    def test_own_record_written(self):
        """The stage writes the record itself, one line per process, and the file is sealed with the stage's logs."""
        with tempfile.TemporaryDirectory() as work:
            dest = Path(work)
            watch = rng.Watch(dest / "monitor.jsonl", dict(data=True, machine=MAX, cpu=None))
            watch.launched(4242, 100, 150)
            watch.launched(4243, 160, 170)
            self.assertEqual([json.loads(line) for line in (dest / "own.jsonl").read_text().splitlines()],
                             [dict(pid=4242, start_ns=100, end_ns=150), dict(pid=4243, start_ns=160, end_ns=170)])
            self.assertEqual(rng.monitor.recorded(dest / "own.jsonl"), {4242: [(100, 150)], 4243: [(160, 170)]})
            self.assertIn("own.jsonl", rng.load_record(dest))
            # Another machine keeps its files as they were.
            nvidia = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
            other = rng.Watch(dest / "other" / "monitor.jsonl", dict(data=True, machine=nvidia, cpu=None))
            other.launched(4242, 100, 150)
            self.assertFalse((dest / "other").exists())

    def test_record_outside_the_clocks(self):
        """No write of the record may lie between the clock readings of a launch: process_s, monotonic_ns, start_ns and
        end_ns are judged or sealed quantities (review of PR 439). The record is written after the last reading, with
        the two wall readings that the launch has taken anyway."""
        with tempfile.TemporaryDirectory() as work:
            dest = Path(work)
            (dest / "run").mkdir()
            watch = rng.Watch(dest / "monitor.jsonl", dict(data=True, machine=MAX, cpu=None))
            watch.before = lambda: None
            events = []
            real = dict(wall=time.time_ns, mono=time.perf_counter_ns, launched=watch.launched)

            def note(name):
                def call(*args):
                    events.append(name)
                    return real[name](*args)
                return call

            with patch.object(rng.time, "time_ns", side_effect=note("wall")), \
                    patch.object(rng.time, "perf_counter_ns", side_effect=note("mono")), \
                    patch.object(watch, "launched", side_effect=note("launched")), \
                    patch.object(rng.rng_profile, "command", side_effect=lambda argv, *_: argv):
                row = rng.process(watch, [sys.executable, "-c", "pass"], dest / "run", "timed", 60)
            self.assertEqual(row["rc"], 0)
            self.assertEqual(events, ["wall", "mono", "mono", "wall", "launched"])
            line = json.loads((dest / "own.jsonl").read_text())
            self.assertEqual(line, dict(pid=row["pid"], start_ns=row["start_ns"], end_ns=row["end_ns"]))
            timing = watch.timings["run"]
            self.assertEqual((timing["start_ns"], timing["end_ns"]), (row["start_ns"], row["end_ns"]))

    def test_time_bound_reaches_the_sampler(self):
        """Every sample passes its own beginning as the time bound: without it an old record would excuse a PID for
        the rest of the stage."""
        calls = []
        ticks = iter(range(3))

        def tick(seconds):
            if next(ticks, None) is None:
                raise KeyboardInterrupt

        def card(session, own, since):
            calls.append((session, own, since))
            return [], []

        stream = SimpleNamespace(latest=lambda: None)
        with tempfile.TemporaryDirectory() as work, patch.object(rng.monitor, "Stream", return_value=stream), \
                patch.object(rng.monitor, "card_pids", side_effect=card), \
                patch.object(rng.monitor, "reading", return_value=(0, {})), \
                patch.object(rng.monitor.time, "sleep", side_effect=tick), self.assertRaises(KeyboardInterrupt):
            log = Path(work) / "monitor.jsonl"
            try:
                rng.monitor.main(str(log), 11, False)
            finally:
                samples = [json.loads(line) for line in log.read_text().splitlines()]
        self.assertGreaterEqual(len(samples), 2)
        self.assertEqual([c[:2] for c in calls], [(11, log.parent / "own.jsonl")] * len(calls))
        self.assertEqual([c[2] for c in calls][:len(samples)], [sample["ns"] for sample in samples])
        self.assertTrue(all(c[2] > 10**18 for c in calls))

    def test_correctness(self):
        # B15: the sampler is a child of the stage process, and so is every ALF run of the stage.
        with patch.object(os, "getppid", return_value=39482), \
                patch.object(rng.monitor, "processes", return_value={39485: (11, 0)}):
            self.assertEqual(rng.monitor.card_pids(11), ([], [39485]))
            self.assertEqual(rng.monitor.card_pids(12), ([39485], [39485]))
            self.run = "tile 2"
            self.assertEqual(rng.monitor.card_pids(11), ([], []))
            self.run = "idle"
            self.assertEqual(rng.monitor.card_pids(11), ([], []))
            with patch.dict(self.runs["idle"], {"xpu-smi ps -d 0 -j": {"device_util_by_proc_list": []}}):
                self.assertEqual(rng.monitor.card_pids(11), (None, None))

        def watch(*own):
            return SimpleNamespace(update=lambda end: None, samples=[dict(ns=1, own_gpu_pids=o) for o in own])

        rng.card_watched(watch([], None, [39485], []))
        for never in (watch(), watch([], []), watch(None), SimpleNamespace(update=lambda end: None, samples=[dict(ns=1)])):
            with self.assertRaisesRegex(ValueError, "correctness refused: no own ALF process was seen on board 0"):
                rng.card_watched(never)

    def test_trial(self):
        # B14: the trial polls the watched board while its rows run.
        launches = {run: row.get("launch", 39482) for run, row in self.runs.items()}
        # Last case: ALF of another launch is on the right board, but it is not a process of this trial.
        for run, launch, expected in (("tile 0", launches["tile 0"], True), ("tile 1", launches["tile 1"], True),
                                      ("tile 2", launches["tile 2"], False), ("idle", launches["idle"], False),
                                      ("tile 0", 1234, False)):
            self.run = run
            done, found, polls = threading.Event(), [], iter(range(3))
            with self.subTest(run=run, launch=launch), patch.object(os, "getpid", return_value=launch), \
                    patch.object(done, "wait", side_effect=lambda seconds: next(polls, None) is None):
                suite.watch_board(done, found)
                self.assertEqual(bool(found), expected)
                if not expected:
                    with self.assertRaisesRegex(ValueError, "trial refused"):
                        machine.seen(found, "trial")


def report(m, ran, gone=None):
    """The B16 table of a session on machine m in which every row passed. The device phase ran the rows of ran; the row
    gone left no evidence. Returns the unsupported list, the item files, the table, the failures and what limits.json
    names as untested."""
    with tempfile.TemporaryDirectory() as work, ExitStack() as stack:
        root = Path(work)
        args = SimpleNamespace(keep=root, rehearse=False, commit="C", require_merged=["a", "b"], freeze="F", declaration="D")
        same = dict(rehearsal=False, commit="C", seeds={}, scripts={}, files={}, require_merged=["a", "b"], freeze="F",
                    declaration="D")
        for phase in (*suite.CPU_PHASES, "device", "trial"):
            folder, results = root / phase, {}
            folder.mkdir()
            rows = ran if phase == "device" else {} if phase == "trial" else suite.catalog(phase)
            for key in rows:
                (folder / key).mkdir()
                (folder / key / "log").touch()
                path = folder / key / "result.json"
                suite.matrix.write_json(path, dict(key=key, passed=True, reason=None, diagnostic=False,
                                                   files={"log": suite.runner.sha(folder / key / "log")}))
                results[key] = suite.runner.sha(path)
                if key == gone and phase == "device":
                    path.unlink()
            suite.matrix.write_json(folder / "plan.json", dict(same, phase=phase, rows=rows))
            suite.matrix.write_json(folder / "end.json", dict(plan=suite.runner.sha(folder / "plan.json"), failed=[],
                                                              diagnostics=[], results=results))
        suite.matrix.write_json(root / "rtx.json", dict(stage_cards={}))
        stack.enter_context(redirect_stdout(io.StringIO()))
        for name, value in dict(declaration=dict(machine=m, cohort={}), frozen_phase=dict(files={}), device_card=PLACE,
                                seed_book={}, scripts={}).items():
            stack.enter_context(patch.object(suite, name, return_value=value))
        suite.report(args)
        header, *lines = [line.split("\t") for line in (root / "B16.tsv").read_text().splitlines()]
        items = {i: json.loads((root / f"A{i}.json").read_text()) for i in range(1, 18)}
        limits = json.loads((root / "limits.json").read_text())
        return (limits["unsupported"], items, {i: dict(zip(header, line)) for i, line in enumerate(lines, 1)},
                json.loads((root / "failures.json").read_text()), limits["hardware_untested"])


def trial(test, found, guard=False, launches=432):
    """The trial phase of B14 on the Max 1550 with stand-ins for the rows, the card and the declaration."""
    asked = []

    def trial_row(args, directory, key, row):
        (directory / key).mkdir()
        (directory / key / "result.json").write_text("{}")
        args.offload("mock")
        if guard:  # as restart_matrix.checked does for every launch
            args.guard()
            args.guard(4242)
        return True

    def watch_board(done, own):
        own.extend([True] * found)

    with tempfile.TemporaryDirectory() as work, ExitStack() as stack:
        root = Path(work)
        args = SimpleNamespace(phase="trial", keep=root, builds=root, lock=root / "lock", compiler="ifx", freeze="",
                               declaration="", device_sha256="", rehearse=False)
        stack.enter_context(redirect_stdout(io.StringIO()))
        stack.enter_context(patch.dict(os.environ, dict(JOB, OMP_TARGET_OFFLOAD="MANDATORY", M4_GPU_UUID=UUID), clear=True))
        stack.enter_context(patch("platform.node", return_value=NODE))
        stack.enter_context(patch.object(suite.machine, "folder", return_value=root))
        stack.enter_context(patch.object(suite.machine, "bind", side_effect=suite.machine.allocation))
        stack.enter_context(patch("rng_monitor.require_idle"))
        stack.enter_context(patch.object(Path, "rglob", return_value=range(launches)))
        stack.enter_context(patch.object(suite, "run_row", side_effect=trial_row))
        stack.enter_context(patch.object(suite, "watch_board", side_effect=watch_board))
        stack.enter_context(patch.object(suite, "configure", side_effect=lambda a: setattr(a, "target", "device")))
        stack.enter_context(patch.object(suite, "rtx", side_effect=lambda ended=None, expected=None: asked.append(ended) or IDLE))
        for name in ("declaration", "offload", "pins", "scripts", "phase_plan", "frozen_phase"):
            result = dict(files={}, scripts={}, machine=MAX) if name in ("phase_plan", "frozen_phase") else {}
            stack.enter_context(patch.object(suite, name, return_value=result))
        result = suite.acquire(args)
        test.assertEqual(json.loads((root / "trial/plan.json").read_text())["allocation"], PLACE)
        return result, asked, len(suite.catalog("trial"))


def build_modules():
    """The module lines of the Phase 2 case of configure.sh, in order, and the HDF5 one."""
    text = (Path(__file__).resolve().parents[2] / "configure.sh").read_text()
    case = text.split("SUPERMUCNG2|PVC)")[1].split(";;")[0]
    lines = [line.split("#")[0].strip() for line in case.splitlines() if line.strip().startswith("module ")]
    return [line for line in lines if "hdf5" not in line], [line for line in lines if "hdf5" in line]


class Scripts(unittest.TestCase):
    def test_build_shell(self):
        version = "ifx (IFX) 2025.3.0 20251010"
        with tempfile.TemporaryDirectory() as work, patch.object(machine, "compiler", return_value=version):
            record = Path(work) / build.COMPILER
            record.parent.mkdir(parents=True)
            with self.assertRaises(ValueError):
                build.build_compiler(Path(work), MAX)  # the build shell left no record
            record.write_text(version + "\n")
            self.assertEqual(build.build_compiler(Path(work), MAX), version)
            record.write_text("ifx (IFX) 2025.2.0 20250605\n")
            with self.assertRaisesRegex(ValueError, "another compiler than the build shell"):
                build.build_compiler(Path(work), MAX)
            nvidia = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
            self.assertEqual(build.build_compiler(Path(work), nvidia), version)  # as before: this shell

    def test_hdf5_module(self):
        """The dh build of a machine whose set-up loads HDF5 as a module (job scripts of Phase 2)."""
        nvidia = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
        self.assertEqual((machine.hdf5(MAX), machine.hdf5(nvidia)), ("hdf5/1.14.5-intel25", None))
        config = "\t    HDF5 Version: 1.14.5\n   Installation point: /prefix\n\t Fortran Compiler: {}\n"
        with tempfile.TemporaryDirectory() as work:
            prefix = Path(work).resolve() / "hdf5"
            (prefix / "lib").mkdir(parents=True)
            (prefix / "bin").mkdir()
            tools = {name: prefix / "bin" / name for name in ("h5fc", "h5dump")}

            def install(compiler="/opt/intel/compiler/2025.3/bin/ifx", rc=0):
                tools["h5fc"].write_text("#!/bin/bash\n[[ $1 == -showconfig ]] || exit 2\nprintf '%s' '"
                                         + config.format(compiler).replace("\t", " ") + f"'\nexit {rc}\n")
                for tool in tools.values():
                    tool.touch()
                    tool.chmod(0o700)

            install()
            loaded = dict(HDF5_LIBDIR=str(prefix / "lib"), PATH=f"{prefix}/bin:/usr/bin:/bin")
            expected = dict(lib=str(prefix / "lib"), h5fc=str(tools["h5fc"]), h5dump=str(tools["h5dump"]),
                            version="1.14.5", compiler="/opt/intel/compiler/2025.3/bin/ifx")
            with patch.dict(os.environ, loaded, clear=True), \
                    patch.object(machine, "compiler", return_value="ifx (IFX) 2025.3.0 20251010"):
                self.assertEqual(build.module_hdf5("ifx"), expected)
                # The receipt of dh carries it next to the compiler; dev has no HDF5; NVIDIA is as before.
                for name, m, keys in (("dh", MAX, {"compiler", "hdf5"}), ("dev", MAX, {"compiler"}),
                                      ("dh", nvidia, {"compiler"})):
                    base = Path(work) / name
                    (base / build.COMPILER).parent.mkdir(parents=True, exist_ok=True)
                    (base / build.COMPILER).write_text("ifx (IFX) 2025.3.0 20251010\n")
                    record = build.build_tools(base, m)
                    self.assertEqual(set(record), keys)
                    self.assertEqual(record.get("hdf5", expected), expected)
                install("/usr/bin/mpiifx")
                self.assertEqual(build.module_hdf5("ifx")["compiler"], "/usr/bin/mpiifx")
                for wrong in ("/usr/bin/gfortran", "/opt/intel/bin/ifort", ""):
                    install(wrong)
                    with self.subTest(wrong=wrong), self.assertRaisesRegex(ValueError, "dh build refused: .*compiler"):
                        build.module_hdf5("ifx")
                install(rc=1)  # no usable -showconfig: the settings file next to the library says the same
                with self.assertRaisesRegex(ValueError, "dh build refused: .*configuration"):
                    build.module_hdf5("ifx")
                (prefix / "lib/libhdf5.settings").write_text(config.format("/opt/intel/compiler/2025.3/bin/ifx"))
                self.assertEqual(build.module_hdf5("ifx"), expected)
                install()
                tools["h5dump"].unlink()
                with self.assertRaisesRegex(ValueError, "dh build refused: .*h5dump"):
                    build.module_hdf5("ifx")
                install()
                for gone in ({"HDF5_LIBDIR": ""}, {"HDF5_LIBDIR": str(prefix / "absent")}):
                    with self.subTest(gone=gone), patch.dict(os.environ, gone), \
                            self.assertRaisesRegex(ValueError, "dh build refused: .*no HDF5 module"):
                        build.module_hdf5("ifx")
                del os.environ["HDF5_LIBDIR"]  # planted: the module variable is missing
                with self.assertRaisesRegex(ValueError, "dh build refused: .*no HDF5 module .*no --hdf5"):
                    build.module_hdf5("ifx")

    def test_trial_stage(self):
        # The first B14 stage on the card ends only if the watched board listed a process of the trial.
        self.assertEqual(trial(self, found=True)[0], 0)
        with self.assertRaisesRegex(ValueError, "trial refused: no own ALF process was seen on board 0"):
            trial(self, found=False)
        for launches in (431, 433, 864):  # exactly the launches of the text rows
            with self.subTest(launches=launches), self.assertRaisesRegex(ValueError, "incomplete S5 trial"):
                trial(self, found=True, launches=launches)
        # F3: every launch has its own check before it and one after its child. No answer serves two checks, however
        # much a query costs on this card ("No subsequent launch can use this allowance").
        _, asked, rows = trial(self, found=True, guard=True)
        self.assertEqual(asked.count(4242), rows)
        self.assertGreaterEqual(asked.count(None), rows)
        for place, ended in enumerate(asked):
            if ended == 4242:
                self.assertIsNone(asked[place - 1], f"launch {place} began without its own check")
        self.assertFalse(hasattr(suite, "rtx_once"))

    def test_correctness_stage(self):
        # The first B15 stage on the card: session() itself refuses before passed.json.
        watch = SimpleNamespace(before=lambda: None, update=lambda end: None, check_streak=lambda: None, shared=False,
                                samples=[dict(ns=1, own_gpu_pids=[]), dict(ns=2, own_gpu_pids=None)])

        class Watch:
            def __init__(self, *_):
                pass

            def __enter__(self):
                return watch

            def __exit__(self, *_):
                return False

        with tempfile.TemporaryDirectory() as work, ExitStack() as stack:
            root = Path(work)
            d = dict(data=True, machine=MAX, cpu=min(os.sched_getaffinity(0)), schedules="s")
            stack.enter_context(patch.dict(os.environ, JOB, clear=True))
            control = stack.enter_context(patch.object(rng, "control"))
            for name, value in (("lock_dir", root), ("check_pins", None), ("all_ids", []), ("claim", None),
                                ("session_record", dict(attempt=0)), ("write", None), ("Watch", Watch)):
                stack.enter_context(patch.object(rng, name, **(dict(new=value) if name == "Watch" else dict(return_value=value))))
            stack.enter_context(patch.object(rng.monitor, "require_idle"))
            stack.enter_context(patch.object(rng.k, "write_schedules", return_value="s"))
            users = SimpleNamespace(stdout="")
            stack.enter_context(patch.object(subprocess, "run", return_value=users))
            with self.assertRaisesRegex(ValueError, "correctness refused: no own ALF process was seen on board 0"):
                rng.session(root, d, "d" * 64, SimpleNamespace(pins={}), "correctness")
            self.assertEqual(control.call_count, 1)
            self.assertFalse((root / "correctness/passed.json").exists())

    def test_build_record(self):
        # The shell that builds writes its compiler next to the build; the receipt is taken after that.
        ran = []

        def shell(cmd, **kwargs):
            ran.append((cmd, kwargs))
            return SimpleNamespace(returncode=0)

        with tempfile.TemporaryDirectory() as work, ExitStack() as stack:
            stack.enter_context(patch.dict(os.environ, {"M4_MACHINE": json.dumps(MAX)}))
            stack.enter_context(patch.object(Path, "cwd", return_value=Path(work)))
            for name in ("real_git", "check_tree", "merged"):
                stack.enter_context(patch.object(build.runner, name))
            stack.enter_context(patch.object(build, "pristine"))
            stack.enter_context(patch.object(build, "module_hdf5"))
            stack.enter_context(patch.object(build, "receipt", side_effect=lambda *_: dict(after=len(ran))))
            stack.enter_context(patch.object(subprocess, "run", side_effect=shell))
            for name in ("dev", "dh"):
                del ran[:]
                build.build(SimpleNamespace(name=name, commit="a" * 40, rtx=True))
                (cmd, kwargs), = ran
                self.assertEqual(cmd[:2], ["bash", "-c"])
                self.assertEqual(cmd[3:], ["_", "SuperMUCNG2", "noMPI", "DEBUG", "GPU=intel"] + ["HDF5"] * (name == "dh"))
                self.assertTrue(cmd[2].endswith(" && ifx --version >" + build.COMPILER), cmd[2])
                self.assertLess(cmd[2].index("cmake --build"), cmd[2].index("ifx --version"))
                self.assertEqual(kwargs["cwd"], Path(work) / name)
                self.assertEqual(json.loads((Path(work) / (name + "-build.json")).read_text()), dict(after=1))

    def test_job_lines(self):
        """What the two guarded lines of the set-up do in a shell with the options of the job script."""
        def run(body, **env):
            done = subprocess.run(["bash", "-c", "set -eo pipefail\nmodule() { echo \"module $*\"; return 1; }\n"
                                   + body + "\necho reached"], env=dict(PATH="/usr/bin:/bin", **env),
                                  capture_output=True, text=True, timeout=10)
            return done.returncode, done.stdout, done.stderr

        setup = dispatch.SETUP["supermuc-ng2"].splitlines()
        unload = next(line for line in setup if line.startswith("module unload"))
        self.assertEqual(run(unload)[:2], (0, "module unload intel-mkl\nreached\n"))  # a failing unload goes on
        self.assertNotEqual(run("module unload intel-mkl")[0], 0)  # the bare line would stop the job
        a = SimpleNamespace(stage="build", pins=[], partition="test", account="pr94vu", seconds=None, job=None,
                            setup=None, qos=None, hdf5=None)
        lines = [line for line in dispatch.script(a, MAX, "a" * 40).splitlines() if "HDF5_LIBDIR" in line]
        rc, out, err = run("\n".join(lines))
        self.assertNotEqual(rc, 0)  # the module variable is missing: the job stops with this line
        self.assertEqual(out, "")
        self.assertIn("the HDF5 module set no HDF5_LIBDIR", err)
        self.assertEqual(run("\n".join(lines) + "\necho $PATH", HDF5_LIBDIR="/m/hdf5/lib")[:2],
                         (0, "/m/hdf5/bin:/usr/bin:/bin\nreached\n"))

    def test_slurm(self):
        # Scratch, not work: on a compute node /hppfs/work created 300 small files in 202 s (job 580737).
        work = "/hppfs/scratch/0C/di38zuw/alf-gpu-check"
        modules, hdf5 = build_modules()
        self.assertEqual((len(modules), len(hdf5)), (3, 1))
        for stage, limit in dispatch.MINUTES.items():
            if stage == "profile":
                continue
            pins = [] if stage in ("probe", "build") else ["b" * 40] if stage == "prepare" else ["d" * 64]
            if stage in dispatch.B14 and stage != "build":
                pins = ["b" * 40] * 3 + ["d" * 64] * (1 if stage == "declare-device" else 2)
            # The two ifx builds with all test programs need 26 min on this machine (jobs 581009, 581020): twice that.
            # Trial and device follow the step limits of this machine (test_step_limits): S5 + 300 s, the sum + 1200 s.
            limit = {"build": 55, "trial": 93, "device": 300}.get(stage, limit)
            a = SimpleNamespace(stage=stage, pins=pins, partition="general", account="pr94vu", seconds=limit * 60,
                                job=None, setup=None, qos=None, hdf5=None)
            with self.subTest(stage=stage):
                script = dispatch.script(a, MAX, "a" * 40)
                if stage == "build":
                    self.assertIn("export M4_SECONDS=3300\n", script)
                    self.assertIn("exec timeout 3300 bash -ec ", script)
                subprocess.run(["bash", "-n"], input=script, text=True, check=True, timeout=5)
                head = [line for line in script.splitlines() if line.startswith("#SBATCH")]
                expected = ["partition=general", "account=pr94vu", "nodes=1", "ntasks=1", "cpus-per-task=112",
                            "export=NONE", "get-user-env", "no-requeue", f"time={limit}",
                            f"output={work}/jobs/{stage}.%j.out"] + ["exclusive"] * (stage in ("run", "repeat"))
                self.assertEqual(sorted(head), sorted("#SBATCH --" + flag for flag in expected))
                for item in ("nvfortran", "pgfortran", "$HOME", "nvidia"):
                    self.assertNotIn(item, script)
                package = "b14" if stage in dispatch.B14 else "b15"
                for item in (f'cd "{work}/gate/{package}-{"a" * 40}"', "module load slurm_setup cmake/3.30.0 git/2.47.0",
                             "/lrz/sys/spack/release/sles15.5/24.5.0/views/python/3.10.12-extended/bin",
                             "ALF_INTEL_AOT=pvc ZE_FLAT_DEVICE_HIERARCHY=FLAT ZE_AFFINITY_MASK=0 ZES_ENABLE_SYSMAN=1 "
                             "OMP_TARGET_OFFLOAD=MANDATORY"):
                    self.assertIn(item, script)
                # The python of the cluster and the tile selection come before the first tool call.
                self.assertLess(script.index("module load"), script.index("python3 -B"))
                # Every stage loads what configure.sh loads for the build, in its order (job 580727: the default
                # MKL of a job is 2025.2.0, the build links 2025.3.0).
                lines = script.splitlines()
                # A module that is not loaded must not stop the script (set -e): the unload cannot fail.
                self.assertIn("module unload intel-mkl || true", lines)
                self.assertFalse([line for line in lines if line.startswith("module unload") and "|| true" not in line])
                places = [lines.index(line + " || true" if "unload" in line else line) for line in modules]
                self.assertEqual(places, sorted(places))
                self.assertLess(places[-1], next(i for i, line in enumerate(lines) if "python3 -B" in line))
                # B14: HDF5 comes from the module of the set-up, its tools in the PATH, and never from --hdf5.
                self.assertEqual(hdf5[0] in lines, stage in dispatch.B14)
                tools = [': "${HDF5_LIBDIR:?the HDF5 module set no HDF5_LIBDIR}"',
                         'export PATH="$(dirname "$HDF5_LIBDIR")/bin:$PATH"']
                self.assertEqual([line for line in lines if "HDF5_LIBDIR" in line], tools if stage in dispatch.B14 else [])
                self.assertNotIn("ALF_HDF5_DIR", script)
                if stage in dispatch.B14:
                    self.assertLess(lines.index(hdf5[0]), next(i for i, line in enumerate(lines) if "python3 -B" in line))
                    with self.assertRaisesRegex(ValueError, "HDF5 from its module"):
                        dispatch.script(SimpleNamespace(**dict(vars(a), hdf5="/h5")), MAX, "a" * 40)
                if stage != "probe":
                    self.assertIn('"query": "xpu-smi"', script)
                if stage in ("declare-device", "trial", "device"):
                    self.assertIn('"$(ifx --version)"', script)
            with self.subTest(stage=stage, setup="own"), self.assertRaises(ValueError):
                dispatch.script(SimpleNamespace(**dict(vars(a), setup="module load other")), MAX, "a" * 40)

    def test_build_line(self):
        with patch.dict(os.environ, {"M4_MACHINE": json.dumps(MAX)}):
            self.assertEqual(machine.BUILD[machine.query()], ("SuperMUCNG2", "GPU=intel", "ifx", "-DALF_LA_ONEMKL"))
        with patch.dict(os.environ, clear=True):
            self.assertEqual(machine.BUILD[machine.query()], ("PGI", "GPU=nvidia", "nvfortran", "-DALF_LA_CUDA"))


class Limits(unittest.TestCase):
    """B15 run-time estimate and cap of this machine: every size at its own measured time, 48 h (PLAN 377 section 6)."""
    NVIDIA = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
    TIMES = {4: dict(host=5., **{"1": 6., "2": 6., "4": 6.}), 8: dict(host=7., **{"1": 8., "2": 8., "4": 8.}),
             # Process seconds of the calibration rehearsal, job 581164.
             12: dict(host=80.1, **{"1": 67.5, "2": 64.7, "4": 59.5}),
             16: dict(host=105.2, **{"1": 104.6, "2": 116.5, "4": 106.7})}

    def test_estimate(self):
        guard = rng.guard
        run = sum(4 * (2 if side == 16 else 1) * (22 * t["host"] + 8 * sum(t.values())) for side, t in self.TIMES.items())
        profile = sum(4 * (2 if side == 16 else 1) * (4 * sum(t.values()) + 2 * t["1"]) for side, t in self.TIMES.items())
        limits = guard.budgets(self.TIMES)
        self.assertEqual(limits, dict(run=math.ceil(2 * run + 3600), repeat=math.ceil(2 * run + 3600),
                                      profile=math.ceil(2 * profile + 3600)))
        old = guard.budgets({side: self.TIMES[side] for side in (12, 16)})
        # The sealed limit of that job, L4 and L8 at the L12 times. The times above are rounded to 0.1 s.
        self.assertAlmostEqual(old["run"], 190524, delta=100)
        self.assertLess(limits["run"], 140000)
        self.assertEqual(guard.bound("run", limits, MAX), limits["run"])
        for sides in ((4, 12, 16), (8, 12, 16), (4, 8), ()):
            with self.subTest(sides=sides), self.assertRaisesRegex(ValueError, "incomplete calibration"):
                guard.budgets({side: self.TIMES[side] for side in sides})

    def test_cap(self):
        bound = rng.guard.bound
        with patch.dict(os.environ, M4_MACHINE=json.dumps(MAX)):  # the machine is an argument, never the environment
            for m, stage, cap in ((MAX, "run", 172800), (MAX, "repeat", 172800), (MAX, "profile", 36000),
                                  (self.NVIDIA, "run", 57600), (self.NVIDIA, "repeat", 57600), (self.NVIDIA, "profile", 36000),
                                  (None, "run", 57600), (None, "repeat", 57600), (None, "profile", 36000)):
                with self.subTest(m=m, stage=stage):
                    self.assertEqual(bound(stage, {stage: cap}, m), cap)
                    with self.assertRaisesRegex(ValueError, f"outside cap {cap} s, owner decision required"):
                        bound(stage, {stage: cap + 1}, m)

    def test_sealed_limit(self):
        """The limit that the supervisor reads from the sealed calibration has the cap of the declared machine."""
        for m, ok in ((MAX, True), (self.NVIDIA, False)):
            with self.subTest(m=m), tempfile.TemporaryDirectory() as work, ExitStack() as stack:
                root = Path(work)
                (root / "calibrate").mkdir()
                record = dict(seconds=dict(run=172800))
                rng.write(root / "declared.json", dict(data=True, machine=m))
                rng.write(root / "calibrate/limits.json", record)
                for name, value in (("check_pins", None), ("validate_session", None), ("calibration_record", record)):
                    stack.enter_context(patch.object(rng, name, return_value=value))
                digest = rng.k.sha(root / "declared.json")
                if ok:
                    self.assertEqual(rng.calibrated_seconds(root, digest, {}, "run"), 172800)
                else:
                    with self.assertRaisesRegex(ValueError, "owner decision required"):
                        rng.calibrated_seconds(root, digest, {}, "run")

    def test_sizes(self):
        def cell(args, side, name, phase):
            return dict(id=f"L{side}-{name}", side=side, phase=phase)

        with patch.object(rng.prod, "specification", side_effect=cell):
            for real, m, sides in ((True, MAX, [4, 8, 12, 16]), (True, self.NVIDIA, [12, 16]), (False, {}, [4])):
                cells = rng.calibration_cells(None, real, m)
                self.assertEqual(cells, [cell(None, side, "su2_0", "calibration") for side in sides])

        def record(data, m, sides):
            with tempfile.TemporaryDirectory() as work:
                root = Path(work)
                rng.write(root / "session.json", dict(gpu="card"))
                for side in sides:
                    (root / f"L{side}").mkdir()
                    (root / f"L{side}/runs.jsonl").write_text("".join(json.dumps(dict(
                        key="F-" + route, route=route, rc=0, binary="exe", process_s=self.TIMES[side][route])) + "\n"
                        for route in rng.prod.ROUTES))
                d = dict(data=data, commit="c", exe="exe", binary="b",
                         calibration=[dict(id=f"L{side}", side=side) for side in sides])
                return rng.calibration_record(dict(d, machine=m) if data else d, "digest", root)["seconds"]

        for data, m, sides in ((True, MAX, (4, 8, 12, 16)), (True, self.NVIDIA, (12, 16)), (False, None, (4,))):
            self.assertEqual(record(data, m, sides), rng.guard.budgets({side: self.TIMES[side] for side in sides}))
        for data, m, sides in ((True, MAX, (12, 16)), (True, self.NVIDIA, (4, 8, 12, 16)), (True, MAX, (4,)),
                               (False, None, (4, 8, 12, 16))):
            with self.subTest(m=m, sides=sides), self.assertRaisesRegex(ValueError, "wrong calibration sizes"):
                record(data, m, sides)

    def test_batch_time(self):
        a = SimpleNamespace(stage="run", pins=["d" * 64], partition="general", account="pr94vu", seconds=133596,
                            job=None, setup=None, qos=None, hdf5=None)
        for stage in ("run", "repeat"):
            a.stage = stage
            for a.seconds, limit in ((133596, "37:06:36"), (172800, "48:00:00")):
                script = dispatch.script(a, MAX, "a" * 40)
                self.assertIn(f"#SBATCH --time={limit}\n", script)
                self.assertIn(f"export M4_SECONDS={a.seconds}\n", script)
            a.seconds = 172801
            with self.assertRaisesRegex(ValueError, "owner decision required"):
                dispatch.script(a, MAX, "a" * 40)
        nvidia = SimpleNamespace(**dict(vars(a), setup="module load x", qos="normal", seconds=57601))
        with self.assertRaisesRegex(ValueError, "outside cap 57600 s"):
            dispatch.script(nvidia, self.NVIDIA, "a" * 40)


class Refusal(unittest.TestCase):
    """What an idle or busy check records when it refuses (seven stages of 2026-12-23 left no reason)."""
    OLD = "foreign CPU load, GPU busy or unreadable"

    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        for pid, name in ((314, "python3"), (42, "ALF.out"), (7, "kworker/0:1")):
            (self.root / f"proc/{pid}").mkdir(parents=True)
            (self.root / f"proc/{pid}/comm").write_text(name + "\n")
        for p in (patch.dict(os.environ, JOB, clear=True), patch.object(rng.monitor, "PROC", str(self.root / "proc"))):
            p.start()
            self.addCleanup(p.stop)

    @staticmethod
    def second(before, after, busy):
        """One second of the CPU sample with `busy` foreign ticks between two process tables."""
        stack = ExitStack()
        stack.enter_context(patch.object(rng.monitor, "reading", side_effect=[(0, before), (busy, after)]))
        stack.enter_context(patch.object(rng.monitor.time, "sleep"))
        stack.enter_context(patch.object(rng.monitor.time, "monotonic", side_effect=[0., 1.]))
        return stack

    def refused(self, cards, before, after, busy, m=MAX):
        with patch.dict(os.environ, M4_MACHINE=json.dumps(m)), patch.object(os, "getsid", return_value=11), \
                patch.object(rng.monitor, "foreign_gpu", side_effect=cards), self.second(before, after, busy), \
                self.assertRaises(ValueError) as caught:
            rng.monitor.require_idle(10.)
        return str(caught.exception)

    def test_idle_message(self):
        hz = os.sysconf("SC_CLK_TCK")
        for cards, words in (([[314]], ("card list before the CPU sample", "[314]")),
                             ([None], ("card list before the CPU sample", "unreadable")),
                             ([[], [314, 42]], ("card list after the CPU sample", "[314, 42]")),
                             ([[], None], ("card list after the CPU sample", "unreadable"))):
            with self.subTest(cards=cards):
                text = self.refused(cards, {}, {}, 0)
                self.assertTrue(text.startswith(self.OLD + ": "), text)
                for word in words:
                    self.assertIn(word, text[len(self.OLD):])
                self.assertNotIn("one core", text)
        # 42 grew by a quarter, 314 by a tenth, 99 started inside the second and has ended by the time of its name;
        # 11 is of our session and 7 did nothing.
        before = {42: (5, hz), 314: (6, 0), 11: (11, 0), 7: (0, 9)}
        after = {42: (5, hz + hz // 4), 314: (6, hz // 10), 11: (11, hz), 7: (0, 9), 99: (99, hz // 20)}
        text = self.refused([[]], before, after, hz * 2 // 5)
        self.assertEqual(text, self.OLD + ": CPU load 40.0 % of one core, limit 10 %, by ALF.out (PID 42) 25.0 %, "
                                          "python3 (PID 314) 10.0 %, gone (PID 99) 5.0 %")
        # At most eight, the largest first.
        many = {pid: (5, pid - 1000) for pid in range(1001, 1013)}
        text = self.refused([[]], {pid: (5, 0) for pid in many}, many, hz)
        self.assertEqual([int(part.split(")")[0]) for part in text.split("(PID ")[1:]], list(range(1012, 1004, -1)))
        # Load that no living process explains (short processes, kernel) refuses as before and says so.
        self.assertIn("by no process that still runs", self.refused([[]], {}, {}, hz))
        nvidia = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
        self.assertEqual(self.refused([[]], before, after, hz, nvidia), self.OLD)  # every other machine as before

    def test_load(self):
        hz = os.sysconf("SC_CLK_TCK")
        before, after = {42: (5, 0), 11: (11, 0)}, {42: (5, hz // 4), 11: (11, hz)}
        with self.second(before, after, hz // 2):
            self.assertEqual(rng.monitor.cpu_load(11), 50.)
        with self.second(before, after, hz // 2):
            self.assertEqual(rng.monitor.cpu_shares(11), (50., {42: 25.}))
        with patch.object(rng.monitor, "foreign_gpu", return_value=[]), self.second(before, before, hz // 20):
            rng.monitor.require_idle(10.)  # 5 %: idle

    def watch(self, samples, m=MAX):
        base = dict(gpu_pids=[], cpu_percent=0., foreign_percent={})
        watch = rng.Watch(self.root / "run/monitor.jsonl", dict(data=True, machine=m, cpu=None))
        watch.samples = [dict(base, ns=10**9 * i, gpu_end_ns=10**9 * i, **s) for i, s in enumerate(samples)]
        watch.update = lambda end: None
        return watch

    def test_busy_sample(self):
        load = dict(cpu_percent=30., foreign_percent={"42": 25., "99": 5.})

        def stopped(call, message):
            with self.assertRaises(rng.Busy) as caught:
                call()
            self.assertEqual(str(caught.exception), message)  # other code compares these
            return caught.exception.sample

        # Card list of the latest sample, readable or not.
        watch = self.watch([{}, dict(gpu_pids=[314])])
        self.assertEqual(stopped(watch.before, "foreign GPU process or unreadable query"),
                         dict(watch.samples[1], names={"314": "python3"}))
        watch = self.watch([{}, dict(gpu_pids=None)])
        self.assertEqual(stopped(watch.before, "foreign GPU process or unreadable query"), dict(watch.samples[1], names={}))
        # Inside a window, before a launch and after the cell.
        names = {"42": "ALF.out", "99": "gone"}
        watch = self.watch([{}, {}, load])
        watch.window = 10**9
        self.assertEqual(stopped(watch.before, "foreign CPU load"), dict(watch.samples[2], names=names))
        # The window can be lost by an earlier sample than the last one: that one is recorded.
        watch = self.watch([{}, {}, load, {}])
        self.assertEqual(stopped(lambda: watch.after(10**9, 3 * 10**9), "foreign CPU load"),
                         dict(watch.samples[2], names=names))
        # Three samples in a row for another user.
        watch = self.watch([dict(gpu_pids=[42]), dict(gpu_pids=[42]), dict(gpu_pids=[314]), {}])
        self.assertEqual(stopped(watch.check_streak, "stopped for another user"),
                         dict(watch.samples[2], names={"314": "python3"}))
        # Between windows the present use is measured once more, and that measurement refuses.
        watch = self.watch([{}, load])
        with patch.object(rng.monitor, "cpu_shares", return_value=(20., {314: 20.})), \
                patch.object(rng.monitor, "foreign_gpu") as card:
            sample = stopped(watch.before, "machine busy before launch")
        self.assertEqual(card.call_count, 0)  # the order and cost of the two checks are as before
        self.assertEqual({k: sample[k] for k in sample if k != "ns"},
                         dict(cpu_percent=20., foreign_percent={314: 20.}, names={"314": "python3"}))
        with patch.object(rng.monitor, "cpu_shares", return_value=(0., {})), \
                patch.object(rng.monitor, "foreign_gpu", return_value=[42]):
            sample = stopped(watch.before, "machine busy before launch")
        self.assertEqual((sample["gpu_pids"], sample["names"]), ([42], {"42": "ALF.out"}))
        with patch.object(rng.monitor, "cpu_shares", return_value=(0., {})), \
                patch.object(rng.monitor, "foreign_gpu", return_value=[]):
            watch.before()

    def stop_record(self, m):
        """The run stage of session() with stand-ins; the watch is the real one without its sampler process."""
        watch = self.watch([{}, dict(gpu_pids=[314])], m)
        root = self.root
        d = dict(data=True, machine=m, cpu=min(os.sched_getaffinity(0)), schedules="s")
        with ExitStack() as stack, (root / "gpu.lock").open("a") as lock:
            stack.enter_context(patch.dict(os.environ, B15_LOCK_FD=str(lock.fileno()), B15_LIMIT_S="60"))
            for name, value in (("lock_dir", root), ("check_pins", None), ("all_ids", []), ("claim", None),
                                ("session_record", dict(attempt=1)), ("verify_gate", None), ("calibrated_seconds", 60),
                                ("validate_session", None), ("repeats", [])):
                stack.enter_context(patch.object(rng, name, return_value=value))
            stack.enter_context(patch.object(rng.Watch, "__enter__", return_value=watch))
            stack.enter_context(patch.object(rng.Watch, "__exit__", return_value=False))
            stack.enter_context(patch.object(rng, "Watch", side_effect=lambda *given: setattr(self, "given", given) or watch))
            stack.enter_context(patch.object(rng.monitor, "require_idle"))
            stack.enter_context(patch.object(rng.monitor, "foreign_gpu", return_value=[314]))
            stack.enter_context(patch.object(rng.k, "write_schedules", return_value="s"))
            stack.enter_context(patch.object(rng.k, "sha", return_value="0" * 64))
            stack.enter_context(patch.object(subprocess, "run", return_value=SimpleNamespace(stdout="")))
            self.out = stack.enter_context(redirect_stdout(io.StringIO()))
            self.assertEqual(rng.session(root, d, "d" * 64, SimpleNamespace(pins={}), "run"), 3)
        row, = rng.k.jsonl(root / "run/stops.jsonl")
        self.assertEqual(row["stop"], "foreign GPU process or unreadable query")
        return row, watch.samples[1]

    def test_stop_record(self):
        row, sample = self.stop_record(MAX)
        self.assertEqual(set(row), {"ns", "stop", "sample"})
        self.assertEqual(row["sample"], dict(sample, names={"314": "python3"}))

    def test_stop_record_elsewhere(self):
        row, _ = self.stop_record(dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42"))
        self.assertEqual(set(row), {"ns", "stop"})  # as before


PROOF = dict(partition="test", proof="OverSubscribe=EXCLUSIVE")
US, OTHER, SYSTEM = 4344195, 4344196, 472  # users of the cluster and the account of its monitoring service


class Exclusive(unittest.TestCase):
    """A node that the job has alone: only processes of users count for the 10 % limit, never the services of the node,
    whose share is recorded and flagged (decision of 2026-12-23). Everywhere else the old rule."""
    setUp, second, watch, stop_record = Refusal.setUp, staticmethod(Refusal.second), Refusal.watch, Refusal.stop_record
    OLD = Refusal.OLD
    # The processes of the planted PROC folder: 7 root, 42 a system account, 314 a user, 99 has ended.
    OWNERS = {7: 0, 42: SYSTEM, 314: OTHER}

    @staticmethod
    def sample(users, services, **more):
        return dict(dict(exclusive=True, users_percent=users, services_percent=services, cpu_percent=users + services,
                         foreign_percent={}, foreign_uid={}), **more)

    def test_partition(self):
        text = ("PartitionName=test\n   AllowGroups=ALL AllowAccounts=ALL\n   PriorityTier=1 RootOnly=NO {} \n"
                "   State=UP TotalCPUs=4480 TotalNodes=20\n")
        asked = []

        def tool(cmd, **kwargs):
            asked.append((cmd, kwargs["timeout"]))
            if isinstance(answer, Exception):
                raise answer
            return answer

        def done(token, rc=0):
            return SimpleNamespace(returncode=rc, stdout=text.format(token))

        with patch.object(subprocess, "run", side_effect=tool):
            answer = done("OverSubscribe=EXCLUSIVE")
            self.assertEqual(machine.exclusive_node(), PROOF)
            self.assertEqual(asked, [(["scontrol", "show", "partition", "test"], 10)])
            for answer in (done("OverSubscribe=NO"), done("OverSubscribe=FORCE:4"), done("OverSubscribe=YES:4"), done(""),
                           done("OverSubscribe=EXCLUSIVE_NOT"), done("OverSubscribe=EXCLUSIVE", rc=1),
                           FileNotFoundError("scontrol"), subprocess.TimeoutExpired("scontrol", 10)):
                with self.subTest(answer=answer):
                    self.assertFalse(machine.exclusive_node())
            answer = done("OverSubscribe=EXCLUSIVE")
            for name in ("SLURM_JOB_ID", "SLURM_JOB_PARTITION"):
                with self.subTest(gone=name), patch.dict(os.environ):
                    del os.environ[name]
                    self.assertFalse(machine.exclusive_node())

    def test_split(self):
        split = rng.monitor.by_owner
        shares = {7: 20., 42: 15., 314: 3., 315: 4., 99: 2.}
        owners = {**self.OWNERS, 315: US}  # 315: ours, but outside the session of the stage
        with patch.object(rng.monitor, "owner", side_effect=owners.get), \
                patch.object(rng.monitor, "uid_min", return_value=1000):
            self.assertEqual(split(50., shares), dict(exclusive=True, users_percent=7., services_percent=43.,
                                                      foreign_uid={7: 0, 42: SYSTEM, 314: OTHER, 315: US, 99: None}))
            self.assertEqual(split(5., shares)["services_percent"], 0.)  # tick rounding: never negative
            self.assertEqual(split(48.7, {})["services_percent"], 48.7)  # no living process explains it
            first = split(None, {})
            self.assertEqual((first["users_percent"], first["services_percent"]), (None, None))
        # The owner is that of /proc/<pid>, the bound that of login.defs.
        self.assertEqual(rng.monitor.owner(314), os.getuid())
        self.assertIsNone(rng.monitor.owner(99))
        defs = self.root / "login.defs"
        with patch.object(rng.monitor, "LOGIN_DEFS", str(defs)):
            self.assertEqual(rng.monitor.uid_min(), 1000)  # no file
            for line, bound in (("UID_MIN\t\t 500", 500), ("#UID_MIN 500\nSYS_UID_MIN 101", 1000), ("UID_MIN x", 1000)):
                defs.write_text("# comment\n" + line + "\nUID_MAX 60000\n")
                self.assertEqual(rng.monitor.uid_min(), bound)

    def test_window(self):
        def why(**load):
            samples = [dict(dict(ns=10**9 * i, gpu_end_ns=10**9 * i, gpu_pids=[]), **self.sample(0., 0.)) for i in range(5)]
            samples[2].update(load)
            return rng.k.busy(samples, 10**9, 3 * 10**9)

        self.assertIsNone(why(cpu_percent=48.7, services_percent=48.7))
        self.assertEqual(why(cpu_percent=10., users_percent=10.), "foreign CPU load")
        self.assertIsNone(why(users_percent=9.99))
        for bad in (None, math.nan, math.inf, -1., "0"):
            with self.subTest(bad=bad):
                self.assertEqual(why(users_percent=bad), "gap in the monitor log")
        self.assertEqual(why(gpu_pids=[314]), "foreign GPU process")
        # Without the mark the total is judged, whatever else the sample says.
        for mark in (False, None, 1, "true"):
            with self.subTest(mark=mark):
                self.assertEqual(why(exclusive=mark, cpu_percent=48.7), "foreign CPU load")
                self.assertIsNone(why(exclusive=mark, cpu_percent=0., users_percent=48.7))
                self.assertEqual(why(exclusive=mark, cpu_percent=math.nan), "gap in the monitor log")
        lost = [dict(dict(ns=10**9 * i, gpu_end_ns=10**9 * i, gpu_pids=[]), **self.sample(0., 0.)) for i in range(5)]
        del lost[2]["users_percent"]
        self.assertEqual(rng.k.busy(lost, 10**9, 3 * 10**9), "gap in the monitor log")

    def test_before(self):
        spike = self.sample(0., 48.7, foreign_percent={"7": 30.})
        user = self.sample(10., 1., foreign_percent={"314": 10., "7": 1.}, foreign_uid={"314": OTHER, "7": 0})
        for window in (None, 10**9):
            watch = self.watch([{}, self.sample(0., 0.), spike])
            watch.window, watch.exclusive = window, PROOF
            with patch.object(rng.monitor, "cpu_shares", side_effect=AssertionError("measured again")):
                watch.before()
            watch.after(10**9, 2 * 10**9)
        watch = self.watch([{}, self.sample(0., 0.), user, spike])
        watch.exclusive, watch.window = PROOF, 10**9
        with self.assertRaises(rng.Busy) as caught:
            watch.before()
        self.assertEqual(str(caught.exception), "foreign CPU load")
        # The sample of the user is on record, not the later one of the services.
        self.assertEqual(caught.exception.sample, dict(watch.samples[2], names={"314": "python3", "7": "kworker/0:1"}))
        # A gap in the window does not hide a user in the last sample.
        watch = self.watch([{}, self.sample(0., 0., users_percent=None, cpu_percent=None), user])
        watch.exclusive, watch.window = PROOF, 1
        with self.assertRaisesRegex(rng.Busy, "foreign CPU load"):
            watch.before()
        watch = self.watch([{}, self.sample(0., 0., users_percent=None, cpu_percent=None), spike])
        watch.exclusive, watch.window = PROOF, 1
        watch.before()  # the gap and a spike of the services together stop nothing either
        # Between windows the present use is measured once more, with the same split.
        for shares, refused in (({7: 40., 314: 2.}, False), ({314: 12.}, True)):
            watch = self.watch([self.sample(0., 0.), user])
            watch.exclusive = PROOF
            with patch.object(rng.monitor, "cpu_shares", return_value=(48.7, shares)), \
                    patch.object(rng.monitor, "owner", side_effect=self.OWNERS.get), \
                    patch.object(rng.monitor, "foreign_gpu", return_value=[]):
                if not refused:
                    watch.before()
                    continue
                with self.assertRaises(rng.Busy) as caught:
                    watch.before()
            self.assertEqual(str(caught.exception), "machine busy before launch")
            sample = caught.exception.sample
            self.assertEqual((sample["cpu_percent"], sample["users_percent"], sample["foreign_uid"]), (48.7, 12., {314: OTHER}))
        # Not exclusive: the same total refuses.
        old = dict(cpu_percent=48.7, foreign_percent={"7": 30.})
        watch = self.watch([{}, {}, old])
        watch.window = 10**9
        with self.assertRaisesRegex(rng.Busy, "foreign CPU load"):
            watch.before()
        watch = self.watch([{}, old])
        with patch.object(rng.monitor, "cpu_shares", return_value=(48.7, {7: 30.})), \
                self.assertRaisesRegex(rng.Busy, "machine busy before launch") as caught:
            watch.before()
        self.assertNotIn("exclusive", caught.exception.sample)

    def idle(self, load, shares, proof=PROOF, cards=([], []), m=MAX, owners=None):
        with patch.dict(os.environ, M4_MACHINE=json.dumps(m)), patch.object(os, "getsid", return_value=11), \
                patch.object(machine, "exclusive_node", return_value=proof), \
                patch.object(rng.monitor, "foreign_gpu", side_effect=list(cards)), \
                patch.object(rng.monitor, "owner", side_effect=(owners or self.OWNERS).get), \
                patch.object(rng.monitor, "cpu_shares", return_value=(load, shares)):
            return rng.monitor.require_idle(10.)

    TRACE = ("idle check: services 48.7 % of one core, other users 0.0 %, limit 10 % "
             "(exclusive node: services do not refuse)")

    def test_idle(self):
        nvidia = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
        services = {7: 30., 42: 18.}
        for m in (MAX, nvidia):
            with self.subTest(m=m):
                self.assertEqual(self.idle(48.7, services, m=m), self.TRACE)
                self.assertIsNone(self.idle(9., services, m=m))  # nothing to report below the limit
                with self.assertRaises(ValueError) as caught:
                    self.idle(60.7, {**services, 314: 12.}, m=m)
                self.assertEqual(str(caught.exception), self.OLD + ": CPU load of other users 12.0 % of one core, limit 10 %, "
                                 f"by python3 (PID 314, uid {OTHER}) 12.0 %; services 48.7 % (exclusive node, not judged)")
                for proof in (PROOF, None):
                    for cards in ([[314]], [None], [[], [314]], [[], None]):
                        with self.subTest(proof=proof, cards=cards), self.assertRaisesRegex(ValueError, self.OLD):
                            self.idle(0., {}, proof=proof, cards=cards, m=m)
        with self.assertRaises(ValueError) as caught:
            self.idle(48.7, services, proof=None)
        self.assertEqual(str(caught.exception), self.OLD + ": CPU load 48.7 % of one core, limit 10 %, by "
                                                           "kworker/0:1 (PID 7) 30.0 %, ALF.out (PID 42) 18.0 %")
        with self.assertRaises(ValueError) as caught:
            self.idle(48.7, services, proof=None, m=nvidia)
        self.assertEqual(str(caught.exception), self.OLD)

    def test_own_stray(self):
        """A process of our own account outside the session of the stage is no service of the node. The test runs as
        that account, so that code which let its own uid pass would be caught."""
        with patch.object(os, "getuid", return_value=US), \
                self.assertRaisesRegex(ValueError, rf"python3 \(PID 314, uid {US}\) 12.0 %"):
            self.idle(12., {314: 12.}, owners={314: US})

    def test_trace(self):
        """The two callers that print a refusal print the trace as well."""
        with patch.object(rng.monitor, "require_idle", return_value=self.TRACE), \
                patch.object(rng.guard, "supervise", return_value=0), redirect_stderr(io.StringIO()) as err:
            self.assertEqual(rng.guard.launch(self.root, "prepare", ["false"], 5), 0)
            self.assertEqual(err.getvalue(), self.TRACE + "\n")
            with patch.object(sys, "argv", ["rng_guard.py", "--idle"]):
                runpy.run_path(rng.guard.__file__, run_name="__main__")
            self.assertEqual(err.getvalue(), 2 * (self.TRACE + "\n"))

    def monitor(self, *more, table=None, after=None, busy=None):
        """Two samples of the real sampler loop at fixed clock readings: 40 % in all, 10 % of a user, 25 % of root."""
        hz = os.sysconf("SC_CLK_TCK")
        table = table or {7: (7, 0), 314: (314, 0), 11: (11, 0)}
        after = after or {7: (7, hz), 314: (314, hz * 2 // 5), 11: (11, hz)}
        log = self.root / f"monitor{len(more)}{len(after)}.jsonl"
        with patch.dict(os.environ, M4_MACHINE=json.dumps(MAX)), \
                patch.object(rng.monitor, "Stream", return_value=SimpleNamespace(latest=lambda: None)), \
                patch.object(rng.monitor, "card_pids", return_value=([], [])), \
                patch.object(rng.monitor, "owner", side_effect=self.OWNERS.get), \
                patch.object(rng.monitor, "reading", side_effect=[(0, table), (busy or hz * 8 // 5, after)]), \
                patch.object(rng.monitor.time, "monotonic", side_effect=itertools.count()), \
                patch.object(rng.monitor.time, "sleep", side_effect=[None, KeyboardInterrupt]), \
                self.assertRaises(KeyboardInterrupt):
            rng.monitor.main(str(log), 11, False, *more)
        return rng.k.jsonl(log)

    def test_sampler(self):
        old, new = self.monitor(), self.monitor(True)
        keys = {"ns", "gpu_end_ns", "gpu_pids", "cpu_percent", "foreign_percent", "loadavg", "own_gpu_pids", "cost_s"}
        self.assertEqual([set(s) for s in old], [keys | {"gpu"}, keys])
        self.assertEqual([set(s) - set(o) for s, o in zip(new, old)],
                         2 * [{"exclusive", "users_percent", "services_percent", "foreign_uid"}])
        for s, o in zip(new, old):
            self.assertEqual([s[key] for key in ("cpu_percent", "foreign_percent")],
                             [o[key] for key in ("cpu_percent", "foreign_percent")])
            self.assertIs(s["exclusive"], True)
        self.assertEqual((new[0]["users_percent"], new[0]["services_percent"]), (None, None))
        self.assertEqual((new[1]["cpu_percent"], new[1]["users_percent"], new[1]["services_percent"]), (40., 10., 30.))
        self.assertEqual(new[1]["foreign_uid"], {"7": 0, "314": OTHER})

    def test_new_process(self):
        """A process that began in the interval is booked to its owner from its first sample: its owner can be read
        and all its time is new. Review of PR 439: a user process at 7500 % of one core that was in one sample only was
        booked as a service and left the window valid. Only load without a readable owner stays with the services."""
        hz = os.sysconf("SC_CLK_TCK")
        table = {7: (7, 5 * hz), 11: (11, 0)}  # root's process has run before: it is not new in the first sample
        # In the second reading: 314 a user, 42 a system account, 99 a process whose owner cannot be read, all new.
        # The planted clock gives the interval 4 s: 300 s of CPU time are 7500 % of one core.
        after = {7: (7, 6 * hz), 11: (11, hz), 314: (314, 300 * hz), 42: (42, 2 * hz), 99: (99, hz)}
        busy = hz + 300 * hz + 2 * hz + hz
        old = self.monitor(table=table, after=after, busy=busy)
        new = self.monitor(True, table=table, after=after, busy=busy)
        self.assertEqual(new[1]["cpu_percent"], old[1]["cpu_percent"])
        self.assertEqual(new[1]["users_percent"], 7500.)
        self.assertEqual((new[1]["cpu_percent"], new[1]["services_percent"]), (7600., 100.))  # root 25, system 50, no owner 25
        self.assertEqual(new[1]["foreign_uid"], {"7": 0, "314": OTHER, "42": SYSTEM, "99": None})
        self.assertEqual(new[1]["foreign_percent"]["314"], 7500.)
        self.assertEqual(rng.k.busy(new, new[0]["ns"] + 1, new[1]["ns"]), "foreign CPU load")
        # Elsewhere the samples are as they were: a new process is in the total, which is judged, and not in the list.
        self.assertEqual(old[1]["foreign_percent"], {"7": 25.})
        self.assertEqual(rng.k.busy(old, old[0]["ns"] + 1, old[1]["ns"]), "foreign CPU load")
        # The first sample has no interval before it: nothing is "new" there.
        self.assertEqual((new[0]["users_percent"], new[0]["foreign_percent"]), (None, {}))

    def test_stage(self):
        """The stage asks once, records the proof and tells every sampler that it starts."""
        for proof in (PROOF, None):
            with self.subTest(proof=proof), patch.object(machine, "exclusive_node", return_value=proof) as asked:
                self.stop_record(MAX)
                self.assertEqual(asked.call_count, 1)
                self.assertEqual(rng.read(self.root / "run/session.json")["exclusive"], proof)
                self.assertEqual(self.given[-1], proof)
                # No cell had a window in this stage. The operator reads the line before the number of repeats.
                self.assertIn("Cells with a services sample at or above 10 %: not applicable (node not exclusive)\n"
                              "Cells requiring one repeat: 0\n", self.out.getvalue())
                shutil.rmtree(self.root / "run")
                next(self.root.glob("*.sha")).unlink()
            watch = rng.Watch(self.root / "run/monitor.jsonl", dict(data=True, machine=MAX, cpu=None), None, proof)
            with patch.object(subprocess, "Popen") as start:
                start.return_value.poll.return_value = 0
                with watch:
                    watch.segment = 1
                    watch.start_sampler()
            for call, name in zip(start.call_args_list, ("monitor.jsonl", "monitor.1.jsonl"), strict=True):
                self.assertEqual(call.args[0][3:], [str(self.root / "run" / name), str(os.getsid(0)), "real"]
                                 + ["exclusive"] * bool(proof))

    def analyze(self, spike=None, exclusive=True):
        """The analysis of two kernel cells and one production cell. `spike` is the cell with one services sample at 35 %."""
        root = Path(tempfile.mkdtemp(dir=self.root))
        data = rng.k.clean_evidence(root, (rng.k.IDS[1], "kernel/uni-L4/e2e/device/w4"))
        rng.write(root / "declared.json", data["declared"])
        dest = root / "run"
        dest.mkdir()
        ids = [cell["id"] for cell in data["declared"]["cells"]] + ["p"]
        begin = data["rows"][-1]["end_ns"] + 10**9
        windows = [dict(id=cid, start_ns=start, end_ns=end, partial=False) for cid, start, end in zip(
            ids, [r["start_ns"] for r in data["rows"]] + [begin], [r["end_ns"] for r in data["rows"]] + [begin + 10**9])]
        samples = [dict(ns=windows[0]["start_ns"] + (i - 1) * 10**9 // 2, gpu_pids=[], cpu_percent=1., cost_s=0.)
                   for i in range(16)]
        for s in samples:
            s["gpu_end_ns"] = s["ns"]
            if exclusive:
                s.update(self.sample(0., 1.))
        if spike is not None:
            inside = next(s for s in samples if s["ns"] > windows[spike]["start_ns"])
            inside.update(cpu_percent=35., services_percent=35.)
        for name, rows in (("runs", data["rows"]), ("monitor", samples), ("windows", windows)):
            (dest / f"{name}.jsonl").write_text("".join(json.dumps(row) + "\n" for row in rows))
        for name, text in data["outs"].items():
            (dest / name).write_text(text)
        (root / "schedules").rename(dest / "schedules")
        rng.write(dest / "session.json", dict(declared=rng.k.sha(root / "declared.json"), binary=data["declared"]["binary"],
                                              tools=data["declared"]["tools"], check="passed", attempt=1, allocation={},
                                              started=windows[0]["start_ns"] - 1))
        rng.write(dest / "finished.json", dict(end=windows[-1]["end_ns"], stopped=False))
        (root / "correctness").mkdir()
        (root / "calibrate").mkdir()
        for stage in ("correctness", "calibrate"):
            (root / stage / "session.json").write_text(json.dumps(dict(allocation={})))
            (root / stage / "monitor.jsonl").write_text((dest / "monitor.jsonl").read_text())
        rows = [dict(key=f"{g}-{i}-{route}", process_s=2., sweeps_s=1., demand=dict(proposals=8))
                for i in range(4) for g in "FP" for route in rng.prod.ROUTES]
        rows = [dict(row, start_ns=begin + 2 * n + 1, end_ns=begin + 2 * n + 2) for n, row in enumerate(rows)]
        d = dict(data["declared"], machine=MAX, data=True, allocation={}, commit="a",
                 production=[dict(id="p", generators="FP", phase="production",
                                  order=[dict(key="P-0-" + route) for route in rng.prod.ROUTES])])
        with patch.object(rng, "verify_inventory", return_value=[]), \
                patch.object(rng, "attempts", return_value=dict(run=rng.load_windows(dest, ids))), \
                patch.object(rng, "production_attempt", return_value=(rows, {}, {})), \
                redirect_stdout(io.StringIO()) as out, redirect_stderr(io.StringIO()) as err:
            self.assertEqual(rng.final(root, d, "D", SimpleNamespace(pins={})), 0)
        tables = [json.loads(line) for line in out.getvalue().splitlines()]
        self.assertEqual(len(tables), 2)  # the script reads the two tables by line number
        return tables, err.getvalue(), ids

    def test_analysis(self):
        def marks(entry):
            return {key: entry.pop(key) for key in ("services_spike", "services_percent_max") if key in entry}

        def strip(table):
            table.pop("services_flagged")
            table.pop("declaration")
            for entry in table["cells"].values():
                marks(entry)
                for attempt in entry.get("attempts", ()):
                    marks(attempt)
            for history in table.get("attempts", {}).values():
                for attempt in history:
                    marks(attempt)
            return table

        quiet, flagged = dict(services_spike=False, services_percent_max=1.), dict(services_spike=True, services_percent_max=35.)
        plain, line, ids = self.analyze(exclusive=False)
        self.assertEqual([t["services_flagged"] for t in plain], [None, None])
        self.assertFalse(any("services_spike" in json.dumps(t) for t in plain))
        self.assertIn("Cells with a services sample at or above 10 %: not applicable (node not exclusive)\n", line)
        reference = [strip(t) for t in plain]
        for spike in (None, 0, 2):
            with self.subTest(spike=spike):
                tables, line, _ = self.analyze(spike)
                self.assertEqual([t["services_flagged"] for t in tables],
                                 [dict(cells=int(spike == 0), of=2), dict(cells=int(spike == 2), of=1)])
                self.assertIn(f"Cells with a services sample at or above 10 %: {int(spike is not None)} of 3\n", line)
                for i, cid in enumerate(ids[:2]):
                    entry = tables[0]["cells"][cid]
                    self.assertEqual(entry["status"], "valid")
                    self.assertIn("speed_P_over_F", entry)
                    self.assertEqual({key: entry[key] for key in quiet}, flagged if spike == i else quiet)
                for route in rng.prod.ROUTES:
                    entry = tables[1]["cells"]["p/" + route]
                    self.assertEqual(entry["status"], "valid")
                    self.assertIn("speed_P_over_F", entry["process_s"])
                    self.assertEqual({key: entry[key] for key in quiet}, flagged if spike == 2 else quiet)
                # Nothing but the marks differs from the record of the quiet node: no status, reason, time or ratio.
                self.assertEqual([strip(t) for t in tables], reference)

    def test_mark(self):
        """The same samples as the CPU rule of the window: from its start to the first one at or after its end."""
        samples = [dict(self.sample(0., 1.), ns=10 * i, gpu_end_ns=10 * i, gpu_pids=[]) for i in range(6)]
        for i, spike in ((0, False), (1, False), (2, True), (3, True), (4, True), (5, False)):
            changed = [dict(s, services_percent=10. if n == i else 1.) for n, s in enumerate(samples)]
            with self.subTest(i=i):
                self.assertEqual(rng.k.services(changed, 15, 35),
                                 dict(services_spike=spike, services_percent_max=10. if spike else 1.))
        self.assertEqual(rng.k.services([dict(s, exclusive=False) for s in samples], 15, 35), {})


if __name__ == "__main__":
    unittest.main()
