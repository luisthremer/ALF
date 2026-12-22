#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14/B15 machine controls. No real GPU, Slurm, or ssh."""
import contextlib
import io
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
H100 = dict(host="helma", access="batch", card="NVIDIA H100 80GB HBM3", driver="555.42")
L40 = dict(H100, host="julia2", card="NVIDIA L40")
TEST = dict(node="g01", partition="test", card=L40["card"], uuid=UUID, driver=L40["driver"])
STANDARD = dict(TEST, node="g02", partition="standard", uuid=UUID[:-1]+"2")
JOB = dict(SLURM_JOB_PARTITION="test", SLURM_CLUSTER_NAME="helma", SLURM_JOB_ID="123", SLURM_JOB_NODELIST="g01", SLURMD_NODENAME="g01",
           SLURM_JOB_GPUS="2", CUDA_VISIBLE_DEVICES="2")


def wrong_cards(place):
    yield dict(place, card="NVIDIA L40S")
    yield dict(place, driver="556.42")
    for field in ("node", "uuid", "partition"):
        yield {key: value for key, value in place.items() if key != field}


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
                place = dict(TEST, card=m["card"], partition="ssh" if m == A30 else "test")
                build = dict(machine=m, allocation=place, commit=args.commit, merged=args.require_merged, flags=args.flags, compiler="test")
                stack.enter_context(patch.object(os, "sched_getaffinity", return_value={0, 1}, create=True))
                stack.enter_context(patch.object(rng, "REPO", parent / "work"))
                live = dict(machine=machine.current(), allocation=place, build=build, compiler="test",
                            host="g01", lscpu=["first"], gpu=f"{m['card']}, {UUID}, 555.42, 81920 MiB")
                stack.enter_context(patch.object(rng, "identity", side_effect=lambda real: live.copy()))
                stack.enter_context(patch.object(machine, "bind"))
                stack.enter_context(patch.object(rng, "parameters"))
                stack.enter_context(patch.object(rng.monitor, "require_idle"))
                stack.enter_context(patch.object(rng, "seed_layout", return_value=SimpleNamespace(widths=[], limit=1)))
                stack.enter_context(patch.object(rng.k, "declaration", return_value=([], [])))
                stack.enter_context(patch.object(rng.k, "write_schedules", return_value={}))
                stack.enter_context(patch.object(rng.prod, "specification", return_value={}))
                stack.enter_context(patch.object(rng.prod, "NAMES", []))
                stack.enter_context(patch.object(rng.k, "cells", return_value=([], [])))
                evidence = parent / "evidence"
                rng.declare(evidence, args)
                self.assertEqual(rng.read(evidence / "declared.json")["machine"], m)
                digest = rng.k.sha(evidence / "declared.json")
                live.update(host="g02", lscpu=["second"], gpu=live["gpu"].replace(UUID, STANDARD["uuid"]),
                            allocation=dict(place, node="g02", uuid=STANDARD["uuid"]))
                if m == A30:
                    with self.assertRaises(ValueError):
                        rng.listing(evidence, digest)
                else:
                    self.assertEqual(rng.listing(evidence, digest)["_live"]["allocation"], live["allocation"])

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
                    patch.dict(os.environ, dict(JOB, M4_MACHINE=json.dumps(m), CUDA_VISIBLE_DEVICES=UUID), clear=True), patch("platform.node", return_value="g01"):
                self.assertEqual(rng.identity(True)["machine"], m)
                for bad in (actual.replace("NVIDIA", "Other"), actual.replace("555", "556"), actual.replace(UUID, UUID[:-1]+"2")):
                    with patch.object(rng, "capture", return_value=bad), self.assertRaises(ValueError):
                        rng.identity(True)

    def test_judges(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            args = SimpleNamespace(keep=root, freeze="F", declaration="D", frozen={"machine": A30})
            idle = f"NVIDIA A30, {UUID}, 555.42, 0"
            place = dict(TEST, card=A30["card"], partition="ssh")
            cards = {"build": place, "declare-device": place}
            spec = dict(machine=A30, gpu=idle)
            device = root / "rtx.json"
            device.write_text(json.dumps(dict(freeze="F", declaration="D", machine=A30, plans={"device": spec}, stage_cards=cards)))
            args.device_sha256 = rng.k.sha(device)
            self.assertEqual(suite.frozen_phase(args, "device"), spec)
            moved = dict(place, uuid=STANDARD["uuid"])
            for bad in (dict(place, driver="556.42"), moved):
                spec["gpu"] = f"NVIDIA A30, {bad['uuid']}, {bad['driver']}, 0"
                device.write_text(json.dumps(dict(freeze="F", declaration="D", machine=A30, plans={"device": spec},
                                                  stage_cards={"build": place, "declare-device": bad})))
                args.device_sha256 = rng.k.sha(device)
                with self.assertRaisesRegex(ValueError, "declared GPU"):
                    suite.frozen_phase(args, "device")
            declared = dict(binary="exe", tools={}, schedules={}, machine=A30, gpu=idle, host="g01",
                            allocation=dict(TEST, card=A30["card"], partition="ssh"))
            path = root / "declared.json"
            path.write_text(json.dumps(declared))
            run = dict(declared, declared=rng.k.sha(path), check="passed", attempt=1)
            for edit in ({}, {"machine": H100}, {"gpu": idle.replace("555", "556")}, {"gpu": None},
                         dict(allocation=moved, gpu=idle.replace(UUID, moved["uuid"]))):
                (root / "session.json").write_text(json.dumps(dict(run, **edit)))
                self.assertEqual(rng.k.session_faults(declared, path, root, 1), ["wrong declared GPU"] if edit else [])

    def test_sealed_batch(self):
        # One synthetic paired kernel cell. Only a busy first window permits the second card.
        with tempfile.TemporaryDirectory() as work, patch.dict(os.environ, HOME=work), \
                patch.object(rng, "check_control", return_value={}), patch.object(rng, "graphics_clients", return_value=[]), \
                patch.object(rng, "profile_kernel", return_value={}):
            root = Path(work).resolve() / "evidence"
            root.mkdir()
            fixture = rng.k.clean_evidence(root, [rng.k.IDS[1]])
            cell, = fixture["declared"]["cells"]
            d = dict.fromkeys("commit exe probe demand flags compiler ctest python uname nsys".split(), "fixed")
            d.update(fixture["declared"], sources={}, env={}, ranks=1, cpu=1, lscpu=["cpu"],
                     machine=L40, host="g01", allocation=TEST, gpu=f"NVIDIA L40, {UUID}, 555.42, 46068 MiB",
                     production=[], schedules={})
            rng.write(root / "declared.json", d)
            digest = rng.k.sha(root / "declared.json")
            folder = rng.lock_dir(root, d)
            folder.mkdir()
            args = SimpleNamespace(pins={}, binary="kernel")
            gate = None
            for i, stage in enumerate(rng.STAGES):
                place = STANDARD if stage in ("run", "profile") else TEST
                dest = root / stage
                dest.mkdir()
                rng.claim(folder, digest, stage, dest)
                d["_live"] = dict(host=place["node"], gpu=d["gpu"].replace(UUID, place["uuid"]),
                                  allocation=place, lscpu=[place["node"]])
                record = rng.session_record(d, digest, stage)
                t = i*10+1
                row = dict(record, started=t, check="passed" if gate else "pending", gate=gate, selected=[cell["id"]])
                rng.write(dest / "session.json", row)
                samples = [dict(ns=n, gpu_end_ns=n, cpu_percent=0, gpu_pids=[], cost_s=0.) for n in (t,t+5)]
                timings = {}
                if stage in ("run", "repeat"):
                    if stage == "run":
                        samples[-1]["cpu_percent"] = rng.k.CPU_LIMIT
                    folder0 = dest / "runs/0"
                    folder0.mkdir(parents=True)
                    (folder0 / "out").write_text(fixture["outs"]["0.out"])
                    (folder0 / "err").touch()
                    (folder0 / "exit").write_text("0")
                    timings["runs/0"] = dict(start_ns=t+2, end_ns=t+3, raw=rng.k.sha(folder0 / "out"))
                    rng.write(dest / "windows.jsonl", dict(id=cell["id"], start_ns=t+1, end_ns=t+4, partial=False))
                    rng.write(dest / "runs.jsonl", dict(fixture["rows"][0], start_ns=t+2, end_ns=t+3,
                              attempt=record["attempt"], out="runs/0/out", err="runs/0/err",
                              argv=rng.kernel_cmd(args, dest, cell)))
                (dest / "monitor.jsonl").write_text("".join(json.dumps(x)+"\n" for x in samples))
                end = dict(begin=t+1, end=t+4, stopped=False, timings=timings, logs=rng.load_record(dest))
                rng.write(dest / "finished.json", end)
                args.pins[stage] = rng.k.sha(dest / "finished.json")
                rng.write(rng.seal_path(root, d, digest, stage), args.pins[stage])
                if stage == "correctness":
                    rng.write(dest / "passed.json", dict(record, check="passed", end=t+4, evidence={}))
                    gate = rng.k.sha(dest / "passed.json")
                if stage == "run":
                    self.assertFalse(rng.k.session_faults(d, root / "declared.json", dest, 1))
            tables = rng.assess(root, d, digest, args)
            self.assertEqual(tables[0]["cells"][cell["id"]]["status"], "valid")
            for table in tables:
                self.assertEqual(table["stage_cards"]["correctness"], TEST)
                self.assertEqual(table["stage_cards"]["run"], STANDARD)
                self.assertEqual(table["stage_cards"]["repeat"], TEST)
            proof = root / "correctness/passed.json"
            original = rng.read(proof)
            for edit in (dict(binary="other"), dict(commit="other"), d["_live"]):
                proof.write_text(json.dumps(dict(original, **edit)))
                with self.assertRaisesRegex(ValueError, "correctness record"):
                    rng.verify_gate(root, d, digest, args)
            proof.write_text(json.dumps(original))
            for stage in args.pins:
                dest = root / stage
                original = rng.read(dest / "session.json")
                for bad in wrong_cards(original["allocation"]):
                    with self.subTest(stage=stage, bad=bad):
                        # Recompute the local seal to exercise the judge itself.
                        (dest / "session.json").write_text(json.dumps(dict(original, allocation=bad)))
                        end = rng.read(dest / "finished.json")
                        end.update(logs=rng.load_record(dest))
                        (dest / "finished.json").write_text(json.dumps(end))
                        rng.seal_path(root, d, digest, stage).write_text(json.dumps(rng.k.sha(dest / "finished.json")))
                        with self.assertRaises(ValueError):
                            rng.validate_session(root, d, digest, stage)

    def test_science_batch(self):
        with tempfile.TemporaryDirectory() as work, contextlib.redirect_stdout(io.StringIO()):
            root = Path(work)
            args = SimpleNamespace(keep=root, freeze="F", declaration="D", commit="C", require_merged=["a","b"],
                                   frozen={"machine": L40}, rehearse=False)
            args.target, args.compiler = "device", "test"
            plans = {}
            with patch.object(suite.machine, "current", return_value=L40), patch.object(suite, "pins", return_value={}), \
                    patch.object(suite, "catalog", return_value={}), patch.object(suite, "scripts", return_value={}), \
                    patch.object(suite, "seed_book", return_value={}):
                for args.phase in ("trial", "device"):
                    with patch("platform.node", return_value="g01"):
                        plans[args.phase] = suite.phase_plan(args)
                    with patch("platform.node", return_value="g02"):
                        self.assertEqual(plans[args.phase], suite.phase_plan(args))
            path = root / "rtx.json"
            rng.write(path, dict(freeze="F", declaration="D", machine=L40, plans=plans,
                                 stage_cards={"build": TEST, "declare-device": TEST}))
            args.device_sha256 = rng.k.sha(path)
            for stage, place in (("trial", TEST), ("device", STANDARD)):
                self.assertEqual(suite.frozen_phase(args, stage), plans[stage])
                dest = root / stage
                dest.mkdir()
                book = dict(plans[stage], host=place["node"], allocation=place, gpu=f"NVIDIA L40, {place['uuid']}, 555.42, 0",
                            freeze="F", declaration="D", device_sha256=args.device_sha256, offload="MANDATORY")
                rng.write(dest / "plan.json", book)
                rng.write(dest / "end.json", dict(plan=rng.k.sha(dest / "plan.json"), diagnostics=[], results={}))
                for bad in wrong_cards(place):
                    with self.subTest(stage=stage, bad=bad), self.assertRaises(ValueError):
                        suite.device_card(args, dict(book, allocation=bad), stage)
            with patch.object(suite, "declaration", return_value=args.frozen), patch.object(suite, "catalog", return_value={}), \
                    patch.object(suite, "seed_book", return_value={}), patch.object(suite, "scripts", return_value={}):
                suite.report(args)
            for place in (TEST, STANDARD):
                self.assertIn(place["uuid"], (root / "B16.tsv").read_text())

    def test_probe_and_default_job(self):
        import m4_dispatch as dispatch
        import m4_machine as machine
        with tempfile.TemporaryDirectory() as work, patch.dict(os.environ, dict(JOB, HOME=work), clear=True), \
                patch.object(dispatch, "commit", return_value="d"*40), patch("platform.node", return_value="g01"):
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                dispatch.main(["--cluster", "helma", "--account", "a", "--qos", "q", "--partition", "test",
                               "--setup", "true", "probe"])
            job = Path(output.getvalue().strip())
            self.assertEqual(job.parent, Path(work) / "alf-gpu-check/jobs")
            self.assertIn(f"#SBATCH --output={job.parent}/", job.read_text())
            self.assertNotIn("--exclusive", job.read_text())
            output = io.StringIO()
            with patch.object(subprocess, "check_output", return_value=f"2, {H100['card']}, {UUID}, 555.42"), \
                    contextlib.redirect_stdout(output):
                machine.probe("helma")
            for word in ("g01", "test", H100["card"], UUID, "555.42", "SLURM_JOB_GPUS", "CUDA_VISIBLE_DEVICES",
                         "home_symlink", "flock", "gpu.lock"):
                self.assertIn(word, output.getvalue())

    @unittest.skipUnless(Path("/proc/self/fd").is_dir(), "Linux receiver")
    def test_dirty_prepare(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            tree = root / "work/testsuite/walkers"
            tree.mkdir(parents=True)
            (tree / "rng_guard.py").touch()  # stand-in idle check
            git = root / "git"
            git.write_text("#!/bin/bash\ncase $1 in\nrev-parse) echo HEAD;;\n"
                           "status) echo ' M changed';;\nls-files) echo slurm-123.out;;\nesac\n")
            git.chmod(0o700)
            with (root / "gpu.lock").open("a") as lock:
                env = dict(os.environ, M4_ROOT=work, B15_LOCK_FD=str(lock.fileno()), PATH=work+":"+os.environ["PATH"])
                result = subprocess.run(["bash", rng.HERE / "rng_rtx.sh", "--guarded", "prepare", "HEAD", "a"*40, "b"*40],
                                        cwd=work, env=env, pass_fds=(lock.fileno(),), capture_output=True, timeout=10, text=True)
            self.assertEqual(result.returncode, 4)
            self.assertIn("slurm-123.out", result.stderr)
            self.assertIn("changed", result.stderr)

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
        for env, node in (({}, "g01"), (dict(JOB, SLURM_CLUSTER_NAME="julia2"), "g01"),
                          (dict(JOB, SLURM_JOB_PARTITION=""), "g01"), (JOB, "login01"), (dict(JOB, SLURM_JOB_GPUS="1,2"), "g01"),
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
                                           ("calibrate", ["b"*64], 30, 2), ("analyze", ["b"*64], 180, 1),
                                           ("pack", ["b"*64], 180, 1),
                                           *((stage, ["b"*64, "calibrate="+"c"*64], "01:30:11", 2)
                                             for stage in ("run", "repeat", "profile"))):
            with self.subTest(stage=stage), tempfile.TemporaryDirectory() as work:
                root = Path(work)
                spec, job = root / "machine.json", root / "job"
                spec.write_text(json.dumps(H100))
                argv = ["--machine", str(spec), "--job", str(job), "--account", "acct", "--partition", "part",
                        "--qos", "qq", "--setup", "touch setup-ran", "--hdf5", "/installed"]
                if stage in ("run", "repeat", "profile"):
                    argv += ["--seconds", "5411"]
                with patch.object(dispatch, "commit", return_value="d"*40), contextlib.redirect_stdout(io.StringIO()):
                    dispatch.main([*argv, stage, *args])
                subprocess.run(["bash", "-n", job], check=True, timeout=5)
                script = job.read_text()
                self.assertEqual(script.count("--gres="), 1)
                self.assertIn("#SBATCH --gres=gpu:h100:1\n", script)
                self.assertNotIn("sbatch ", script)
                for option in ("account=acct", "partition=part", "qos=qq"):
                    self.assertIn("#SBATCH --" + option + "\n", script)
                self.assertIn(f"#SBATCH --time={limit}\n", script)
                self.assertIn(f"#SBATCH --cpus-per-task={cpus}\n", script)
                self.assertEqual("#SBATCH --exclusive\n" in script, stage in ("run", "repeat"))
                self.assertIn(f"#SBATCH --output={root}/", script)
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
