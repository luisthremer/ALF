#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14/B15 machine controls. No real GPU, Slurm, or ssh."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import science_suite as suite
import rng_session as rng

UUID = "GPU-12345678-0000-0000-0000-000000000001"
A30 = dict(host="nividia", access="ssh", card="NVIDIA A30", uuid=UUID, driver="555.42")
H100 = dict(A30, host="helma", access="batch", card="NVIDIA H100 80GB HBM3")
JOB = dict(SLURM_JOB_ID="123", SLURM_JOB_NODELIST="g01", SLURMD_NODENAME="g01",
           SLURM_JOB_GPUS="2", CUDA_VISIBLE_DEVICES="2")


class Machine(unittest.TestCase):
    def test_declarations(self):
        from contextlib import ExitStack
        import m4_machine as machine
        for m in (A30, H100):
            with self.subTest(m=m), tempfile.TemporaryDirectory() as work, ExitStack() as stack:
                root = Path(work).resolve()
                spec = root / "machine.json"
                spec.write_text(json.dumps(m))
                args = SimpleNamespace(phase="declare", machine=spec, keep=root, builds=root, rehearse=False,
                                       commit="a"*40, require_merged=["b"*40, "c"*40], compiler="test")
                for tree in ("cpu", "dev"):
                    probe = root / tree / "testsuite/check/Lowrank.tests/walkers-seed-layout"
                    probe.parent.mkdir(parents=True)
                    probe.touch()
                stack.enter_context(patch.object(suite, "phase_plan", return_value={}))
                stack.enter_context(patch.object(suite.runner, "make_ledger"))
                stack.enter_context(patch("builtins.print"))
                suite.declare(args)
                self.assertEqual(rng.read(root / "declaration/manifest.json")["machine"], m)
                stack.enter_context(patch.dict(os.environ, dict(JOB, M4_MACHINE=json.dumps(m), HOME=work)))
                stack.enter_context(patch("platform.node", return_value="g01"))
                parent = machine.folder(m) / "gate" / ("b15-" + args.commit)
                parent.mkdir(parents=True)
                args.cpu, args.rehearsal, args.flags = 1, False, "-DALF_LA_CUDA"
                build = dict(machine=m, commit=args.commit, merged=args.require_merged, flags=args.flags, compiler="test")
                stack.enter_context(patch.object(os, "sched_getaffinity", return_value={0, 1}, create=True))
                stack.enter_context(patch.object(rng, "REPO", parent / "work"))
                stack.enter_context(patch.object(rng, "identity", return_value=dict(machine=machine.current(), build=build, compiler="test")))
                stack.enter_context(patch.object(machine, "bind"))
                stack.enter_context(patch.object(rng, "parameters"))
                stack.enter_context(patch.object(rng.monitor, "require_idle"))
                stack.enter_context(patch.object(rng, "seed_layout", return_value=SimpleNamespace(widths=[], limit=1)))
                stack.enter_context(patch.object(rng.k, "declaration", return_value=([], [])))
                stack.enter_context(patch.object(rng.k, "write_schedules", return_value={}))
                stack.enter_context(patch.object(rng.prod, "specification", return_value={}))
                rng.declare(parent / "evidence", args)
                self.assertEqual(rng.read(parent / "evidence/declared.json")["machine"], m)

    def test_science_cards(self):
        for m in (A30, H100):
            idle = f"{m['card']}, {UUID}, 555.42, 0"
            with self.subTest(m=m), patch.object(subprocess, "check_output", side_effect=[idle, ""]):
                self.assertEqual(suite.rtx(expected=idle), idle)
            for bad in (idle.replace(UUID, UUID[:-1]+"2"), idle.replace("555", "556"), idle.replace("NVIDIA", "Other")):
                with patch.object(subprocess, "check_output", side_effect=[bad, ""]), self.assertRaises(suite.Infrastructure):
                    suite.rtx(expected=idle)

    def test_rng_cards(self):
        for m in (A30, H100):
            actual = f"{m['card']}, {UUID}, 555.42, 81920 MiB"
            with self.subTest(m=m), patch.object(rng, "capture", side_effect=lambda *cmd: actual if cmd[0] == "nvidia-smi" else "version"), \
                    patch.object(rng.k, "sha", return_value="hash"), patch.object(rng, "read", return_value={}), \
                    patch.dict(os.environ, dict(JOB, M4_MACHINE=json.dumps(m)), clear=True), patch("platform.node", return_value="g01"):
                self.assertEqual(rng.identity(True)["machine"], m)
                for bad in (actual.replace("NVIDIA", "Other"), actual.replace("555", "556"), actual.replace(UUID, UUID[:-1]+"2")):
                    with patch.object(rng, "capture", return_value=bad), self.assertRaises(ValueError):
                        rng.identity(True)

    def test_judges(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            args = SimpleNamespace(keep=root, freeze="F", declaration="D", frozen={"machine": A30})
            idle = f"NVIDIA A30, {UUID}, 555.42, 0"
            spec = dict(machine=A30, gpu=idle)
            device = root / "rtx.json"
            device.write_text(json.dumps(dict(freeze="F", declaration="D", machine=A30, plans={"device": spec})))
            args.device_sha256 = rng.k.sha(device)
            self.assertEqual(suite.frozen_phase(args, "device"), spec)
            spec["gpu"] = idle.replace("555", "556")
            device.write_text(json.dumps(dict(freeze="F", declaration="D", machine=A30, plans={"device": spec})))
            args.device_sha256 = rng.k.sha(device)
            with self.assertRaisesRegex(ValueError, "declared GPU"):
                suite.frozen_phase(args, "device")
            declared = dict(binary="exe", tools={}, schedules={}, machine=A30, gpu=idle)
            path = root / "declared.json"
            path.write_text(json.dumps(declared))
            run = dict(declared, declared=rng.k.sha(path), check="passed", attempt=1)
            for edit in ({}, {"machine": H100}, {"gpu": idle.replace("555", "556")}, {"gpu": None}):
                (root / "session.json").write_text(json.dumps(dict(run, **edit)))
                self.assertEqual(rng.k.session_faults(declared, path, root, 1), ["wrong declared GPU"] if edit else [])

    def test_workstations(self):
        import m4_dispatch as dispatch
        import m4_machine as machine
        import fcntl
        for m, folder in ((A30, "alf-gpu"), (dict(A30, host="maksim", card="NVIDIA GeForce RTX 4060"), "alf-gpu-check")):
            with tempfile.TemporaryDirectory() as work, patch.dict(os.environ, HOME=work):
                spec = Path(work) / "machine.json"
                spec.write_text(json.dumps(m))
                with patch.object(dispatch, "commit", return_value="d"*40), patch.object(subprocess, "run") as ssh:
                    dispatch.main(["--machine", str(spec), "prepare", "a"*40])
                    self.assertIn(m["host"], ssh.call_args.args[0])
                    self.assertIn(f"$HOME/{folder}/gate/b15-", ssh.call_args.kwargs["input"])
                directory = Path(work) / folder
                directory.mkdir()
                lock = directory / "gpu.lock"
                lock.write_text("someone else")
                with lock.open("a") as held, patch.object(machine, "bind") as probe:
                    fcntl.flock(held, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    self.assertEqual(rng.guard.launch(machine.folder(m), "prepare", ["false"], 1, m), 4)
                    probe.assert_not_called()
                    self.assertEqual(lock.read_text(), "someone else")
                    self.assertTrue(os.path.samefile(held.fileno(), lock))

    def test_allocation(self):
        import m4_machine as machine
        with patch.dict(os.environ, JOB, clear=True), patch("platform.node", return_value="g01"):
            row = f"2, {H100['card']}, {UUID}, 555.42"
            with patch.object(subprocess, "check_output", return_value=row) as query:
                machine.bind(H100)
                self.assertEqual(query.call_args.args[0][1:3], ["-i", "2"])
                self.assertEqual(os.environ["CUDA_VISIBLE_DEVICES"], UUID)
                with patch.object(subprocess, "run", return_value=SimpleNamespace(stdout="19", returncode=0)) as compute:
                    self.assertEqual(rng.monitor.foreign_gpu(-1), [19])
                    self.assertEqual(compute.call_args.args[0][1:3], ["-i", "2"])
            with patch.object(subprocess, "check_output", return_value=row.replace(UUID, UUID[:-1]+"2")), self.assertRaises(ValueError):
                machine.bind(H100)

    def test_batch_node(self):
        import m4_machine as machine
        for env, node in (({}, "g01"), (JOB, "login01"), (dict(JOB, SLURM_JOB_GPUS="1,2"), "g01"),
                          (dict(JOB, SLURM_STEP_ID="0"), "g01"), (dict(JOB, CUDA_VISIBLE_DEVICES="3"), "g01"),
                          (dict(JOB, SLURMD_NODENAME="login01", SLURM_JOB_NODELIST="login01"), "login01")):
            with patch.dict(os.environ, env, clear=True), patch("platform.node", return_value=node), self.assertRaises(ValueError):
                machine.node(H100)
        with patch.dict(os.environ, JOB, clear=True), patch("platform.node", return_value="g01"):
            machine.node(H100)

    def test_scripts(self):
        import m4_dispatch as dispatch
        for stage, args, limit, cpus in (("prepare", ["a"*40], 60, 3), ("correctness", ["b"*64], 40, 2),
                                           ("build", [], 30, 2), ("declare-device", ["a"*40]*3+["b"*64], 15, 1),
                                           ("trial", ["a"*40]*3+["b"*64]*2, 20, 1),
                                           ("device", ["a"*40]*3+["b"*64]*2, 180, 1),
                                           ("run", ["b"*64, "calibrate="+"c"*64], "01:30:11", 2)):
            with self.subTest(stage=stage), tempfile.TemporaryDirectory() as work:
                root = Path(work)
                spec, job = root / "machine.json", root / "job"
                spec.write_text(json.dumps(H100))
                argv = ["--machine", str(spec), "--job", str(job), "--account", "acct", "--partition", "part",
                        "--qos", "qq", "--setup", "touch setup-ran", "--hdf5", "/installed"]
                if stage == "run":
                    argv += ["--seconds", "5411"]
                with patch.object(dispatch, "commit", return_value="d"*40):
                    dispatch.main([*argv, stage, *args])
                script = job.read_text()
                self.assertEqual(script.count("--gres="), 1)
                self.assertIn("#SBATCH --gres=gpu:h100:1\n", script)
                self.assertNotIn("sbatch ", script)
                for option in ("account=acct", "partition=part", "qos=qq"):
                    self.assertIn("#SBATCH --" + option + "\n", script)
                self.assertIn(f"#SBATCH --time={limit}\n", script)
                self.assertIn(f"#SBATCH --cpus-per-task={cpus}\n", script)
                self.assertIn("#SBATCH --exclusive\n", script)
                group, tree = ("b14", "dev") if stage in dispatch.B14 else ("b15", "work")
                base = root / "alf-gpu-check/gate" / (group + "-" + "d"*40)
                (base / tree / "testsuite").mkdir(parents=True)
                (base / tree / "testsuite/walkers").symlink_to(Path(__file__).resolve().parent)
                for env in ({}, dict(JOB, SLURMD_NODENAME="login01")):
                    result = subprocess.run(["bash", job], env=dict(env, HOME=work, PATH=os.environ["PATH"]),
                                            cwd=root, timeout=10, capture_output=True, text=True)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("Slurm compute node", result.stderr)
                    self.assertFalse((base / "setup-ran").exists())


if __name__ == "__main__":
    unittest.main()
