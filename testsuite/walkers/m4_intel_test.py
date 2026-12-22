#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14/B15 on a machine whose card query is xpu-smi. The fixture xpu-580701.json is the JSON that
xpu-smi printed on a Max 1550 node (job 580701), trimmed. No GPU, no Slurm, no ssh."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import threading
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
JOB = dict(SLURM_CLUSTER_NAME="supermuc-ng2", SLURM_JOB_PARTITION="test", SLURM_JOB_ID="580701",
           SLURM_JOB_NODELIST=NODE, SLURMD_NODENAME=NODE, ZE_AFFINITY_MASK="0", ZE_FLAT_DEVICE_HIERARCHY="FLAT",
           M4_MACHINE=json.dumps(MAX))
PLACE = dict(node=NODE, partition="test", card=CARD, uuid=UUID, driver=DRIVER, tile="0", board="0")
IDLE = f"{CARD}, {UUID}, {DRIVER}, 0"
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
                  patch.object(rng.monitor, "cpu_load", return_value=0.)):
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

    def test_profile(self):
        reason = "profile refused: nsys .* not available on this machine"
        with self.assertRaisesRegex(ValueError, reason):
            dispatch.script(SimpleNamespace(stage="profile"), MAX, "a" * 40)
        with self.assertRaisesRegex(ValueError, reason):
            rng.session(Path("absent"), {"data": True, "machine": MAX}, "d" * 64, None, "profile")
        machine.profile_tool(dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42"))

    def test_tables(self):
        d = dict(machine=MAX, data=True, allocation={}, commit="a", cells=[dict(id="k", target="device")],
                 production=[dict(id="p", order=[dict(key="P-0-1")])])
        entry = dict(status="valid", reasons=[], attempts=[], rates={"P": 1})
        stage = {"run": {"p": dict(missing=True, load="busy")}}
        samples = [dict(ns=t, cost_s=0.) for t in (1, 2)]
        with patch.object(rng, "verify_inventory", return_value=[]), patch.object(rng, "attempts", return_value=stage), \
                patch.object(rng.k, "kernel_report", return_value={"cells": {"k": entry}}), \
                patch.object(rng.k, "grouping_effect"), patch.object(rng, "read", return_value={"allocation": {}}), \
                patch.object(rng.k, "monitor_samples", return_value=samples):
            tables = rng.assess(Path("absent"), d, "D", SimpleNamespace(pins={}))
        for table in tables:
            self.assertEqual(table["monitor"]["profile"]["status"], NT)
            self.assertEqual(set(table["plan_rows"]), {"A3", "A4", "M11", "M22", "M24", "M25", "V7", "R"})
            self.assertTrue(all(row["status"] == NT for row in table["plan_rows"].values()))
            self.assertIn(ABSENT, table["monitor"]["run"]["graphics_pids_advisory"])
        self.assertEqual(entry["profile"]["status"], NT)
        self.assertNotIn("rates", entry)  # PLAN section 5 is unchanged: no ranking without its profile
        self.assertEqual(tables[1]["untimed"]["p"]["trace/P-0-1"]["status"], NT)
        self.assertEqual(tables[1]["untimed"]["p"]["memory/P-0-1"]["status"], NT)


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
        work = "/hppfs/work/pn93la/di38zuw/alf-gpu-check"
        modules, hdf5 = build_modules()
        self.assertEqual((len(modules), len(hdf5)), (3, 1))
        for stage, limit in dispatch.MINUTES.items():
            if stage == "profile":
                continue
            pins = [] if stage in ("probe", "build") else ["b" * 40] if stage == "prepare" else ["d" * 64]
            if stage in dispatch.B14 and stage != "build":
                pins = ["b" * 40] * 3 + ["d" * 64] * (1 if stage == "declare-device" else 2)
            a = SimpleNamespace(stage=stage, pins=pins, partition="general", account="pr94vu", seconds=limit * 60,
                                job=None, setup=None, qos=None, hdf5=None)
            with self.subTest(stage=stage):
                script = dispatch.script(a, MAX, "a" * 40)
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


if __name__ == "__main__":
    unittest.main()
