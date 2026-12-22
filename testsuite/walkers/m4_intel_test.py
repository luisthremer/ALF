#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14/B15 on a machine whose card query is xpu-smi. The fixture xpu-580701.json is the JSON that
xpu-smi printed on a Max 1550 node (job 580701), trimmed. No GPU, no Slurm, no ssh."""
import json
import os
from pathlib import Path
import subprocess
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import m4_dispatch as dispatch
import m4_machine as machine
import rng_session as rng
import science_suite as suite

CARD = "Intel(R) Data Center GPU Max 1550"
UUID = "00000000-0000-003a-0000-002f0bd58086"
DRIVER = "I915_23.10.83_PSB_231129.91"
MAX = dict(host="supermuc-ng2", access="batch", card=CARD, driver=DRIVER, query="xpu-smi")
NODE = "i20r03c02s10"
JOB = dict(SLURM_CLUSTER_NAME="supermuc-ng2", SLURM_JOB_PARTITION="test", SLURM_JOB_ID="580701",
           SLURM_JOB_NODELIST=NODE, SLURMD_NODENAME=NODE, ZE_AFFINITY_MASK="0", ZE_FLAT_DEVICE_HIERARCHY="FLAT",
           M4_MACHINE=json.dumps(MAX))
PLACE = dict(node=NODE, partition="test", card=CARD, uuid=UUID, driver=DRIVER, tile="0")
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
                      {k: v for k, v in PLACE.items() if k != "tile"}, {k: v for k, v in PLACE.items() if k != "node"}):
            with self.subTest(wrong=wrong), self.assertRaises(ValueError):
                machine.check(MAX, wrong)

    def test_unknown(self):
        def unknown():
            self.assertIsNone(rng.monitor.foreign_gpu(11))  # never [] = idle
            with self.assertRaises(ValueError):
                rng.monitor.require_idle(10)
            with self.assertRaises(suite.Infrastructure):
                suite.rtx(expected=IDLE)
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


class Scripts(unittest.TestCase):
    def test_slurm(self):
        work = "/hppfs/work/pn93la/di38zuw/alf-gpu-check"
        for stage, limit in dispatch.MINUTES.items():
            if stage == "profile":
                continue
            pins = [] if stage in ("probe", "build") else ["b" * 40] if stage == "prepare" else ["d" * 64]
            if stage in dispatch.B14 and stage != "build":
                pins = ["b" * 40] * 3 + ["d" * 64] * (1 if stage == "declare-device" else 2)
            a = SimpleNamespace(stage=stage, pins=pins, partition="general", account="pr94vu", seconds=limit * 60,
                                job=None, setup=None, qos=None, hdf5="/h5")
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
