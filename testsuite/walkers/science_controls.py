#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Negative controls on the B14 drivers, using only artificial files."""
from pathlib import Path
import tempfile
import json
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import science_plan as plan
import science_run as runner
import science_v2 as decoder


class Controls(unittest.TestCase):
    def test_clean_build(self):
        import science_build as build
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            (root / "Prog").mkdir()
            (root / "Prog/ALF.out").touch()
            with self.assertRaisesRegex(ValueError, "unbuilt"):
                build.pristine(root, lambda *args: "Prog/ALF.out")

    def test_frozen_inputs(self):
        import science_suite as suite
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            (root / "inputs").mkdir()
            data = root / "inputs/parameters"
            data.write_text("ham_U=4")
            saved = suite.cohort_hashes(root)
            data.write_text("ham_U=2")
            self.assertNotEqual(saved, suite.cohort_hashes(root))

    def test_undeclared_phase(self):
        import science_suite as suite
        with tempfile.TemporaryDirectory() as work:
            args = SimpleNamespace(keep=Path(work), phase="controls", rehearse=True,
                                   commit=None, compiler="fixture", require_merged=None, builds=Path(work))
            with self.assertRaisesRegex(ValueError, "declaration"):
                suite.acquire(args)
            self.assertFalse((args.keep / "controls").exists())

    def test_stale_row(self):
        import science_suite as suite
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            exe = root / "Prog/ALF.out"
            exe.parent.mkdir()
            exe.write_text("declared")
            args = SimpleNamespace(cpu=root, pinned={str(exe): runner.sha(exe)})
            exe.write_text("stale")
            key = "fortran-exact-free"
            with patch.object(suite, "dispatch") as launch:
                with self.assertRaisesRegex(suite.Infrastructure, "binary"):
                    suite.run_row(args, root, key, suite.catalog("cpu")[key])
                launch.assert_not_called()

    def test_declaration_commit(self):
        import science_suite as suite
        with tempfile.TemporaryDirectory() as work:
            root = Path(work).resolve() / "declaration"
            (root / "cohort").mkdir(parents=True)
            data = root / "cohort/ledger.json"
            data.write_text("{}")
            path = root / "manifest.json"
            path.write_text(json.dumps(dict(commit="b"*40, require_merged=list(runner.REQUIRED), rehearsal=False,
                                            cohort=suite.cohort_hashes(data.parent))))
            args = SimpleNamespace(keep=root.parent, commit="b"*40, require_merged=list(runner.REQUIRED),
                                   rehearse=False, declaration="a"*40, freeze=runner.sha(path))
            files = ["manifest.json"]
            def git(*cmd):
                if cmd[0] == "ls-files":
                    return "\0".join(files)
                if cmd[0] == "status":
                    return ""
                return str(root) if cmd[1] == "--show-toplevel" else "a"*40
            with patch.object(runner, "real_git", return_value=git):
                with self.assertRaisesRegex(ValueError, "uncommitted"):
                    suite.declaration(args)
                files.append("cohort/ledger.json")
                suite.declaration(args)
                data.write_text("changed")
                with self.assertRaisesRegex(ValueError, "changed cohort"):
                    suite.declaration(args)

    def test_manifest_message(self):
        import restart_matrix as matrix
        def run(*args, **kw):
            if "refusal" in kw:
                self.assertIn("confout.manifest is missing or changed:", kw["refusal"])
        for fault in ("swap", "damage"):
            with self.subTest(fault=fault):
                matrix.incompatible(run, fault)

    def test_nwrap(self):
        import restart_matrix as matrix
        notice = " WARNING: restart Nwrap old=6 new=3\n"
        def check(info=notice, err=notice, out="", change=(6, 3), status=0):
            with tempfile.TemporaryDirectory() as work:
                root = Path(work)
                (root / "info").write_text(" RNG mode=continue input=v2-text\n" + info)
                (root / "stderr").write_text(err)
                (root / "stdout").write_text(out)
                with patch.object(runner, "command", return_value=status):
                    matrix.checked(["/usr/bin/true"], root, nwrap_change=change)
        check()
        check(err="", out=notice)
        check(info="", err="", change=None)
        for fault in (dict(info=""), dict(err=""), dict(info=notice*2), dict(out=notice),
                      dict(change=None), dict(change=(5, 3)), dict(status=1),
                      dict(info=notice+"Warning: unstable"), dict(out="Warning: unstable"),
                      dict(err=notice+"Warning: unstable")):
            with self.subTest(fault=fault), self.assertRaises(ValueError):
                check(**fault)

    def test_settling(self):
        import science_suite as suite
        card = "NVIDIA GeForce RTX 4060, GPU-1, 555, "
        idle = card + "0"
        samples = iter([card+"7", "12", idle, ""])
        def slow_query(*args, **kwargs):
            clock.return_value += 1.1
            return next(samples)
        with patch.object(suite.time, "monotonic", return_value=0.) as clock, \
                patch.object(suite.subprocess, "check_output", side_effect=slow_query):
            self.assertEqual(suite.rtx(ended=12), idle)
        for busy, pid, ended in ((idle, "13", 12), (idle, "12\n13", 12), (card+"9", "", None),
                                 (card+"N/A", "", 12), (idle, "N/A", 12)):
            with self.subTest(pid=pid), patch.object(suite.subprocess, "check_output", side_effect=[busy, pid]):
                with self.assertRaises(suite.Infrastructure):
                    suite.rtx(ended=ended)
        with patch.object(suite.subprocess, "check_output", side_effect=[card+"1", ""]), \
                patch.object(suite.time, "monotonic", side_effect=[0., 3., 3., 3.]):
            with self.assertRaises(suite.Infrastructure):
                suite.rtx(ended=12)

    def test_guard_failure_preserves_exit(self):
        import science_suite as suite
        seen = []
        def guard(ended=None):
            if ended is not None:
                seen.append(ended)
                raise suite.Infrastructure("foreign GPU process")
            return 10
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            with self.assertRaisesRegex(suite.Infrastructure, "foreign GPU"):
                suite.matrix.checked(["/usr/bin/true"], folder, guard=guard)
            record = json.loads((folder / "exit.json").read_text())
            self.assertEqual(seen, [record["pid"]])
            self.assertEqual(record["status"], 0)

    def test_trial(self):
        import science_suite as suite
        rows = suite.catalog("trial")
        self.assertEqual(rows, {k:v for k,v in suite.catalog("device").items() if v["step"] == 5})
        self.assertEqual(len(rows), 48)
        self.assertEqual(suite.LIMITS[5], 900)

    def test_trial_failure_kept_without_diagnostics(self):
        import os
        import science_suite as suite
        import io
        from contextlib import ExitStack, redirect_stdout
        rows = suite.catalog("trial")
        failed = next(iter(rows))

        def trial_row(args, directory, key, row):
            (directory / key).mkdir()
            (directory / key / "result.json").write_text("{}")
            args.offload("mock")
            return key != failed

        with tempfile.TemporaryDirectory() as work, ExitStack() as stack:
            root = Path(work)
            args = SimpleNamespace(phase="trial", keep=root, builds=root, lock=root / "lock",
                                   compiler="25.5 cc89", freeze="", declaration="", device_sha256="", rehearse=False)
            stack.enter_context(redirect_stdout(io.StringIO()))
            m = dict(host="julia2", access="batch", card="NVIDIA L40", driver="555.42")
            uuid = "GPU-12345678-0000-0000-0000-000000000001"
            stack.enter_context(patch.dict(os.environ, dict(OMP_TARGET_OFFLOAD="MANDATORY", CUDA_VISIBLE_DEVICES=uuid,
                                                           SLURM_JOB_PARTITION="test"), clear=True))
            stack.enter_context(patch.object(suite.machine, "folder", return_value=root))
            stack.enter_context(patch.object(suite.machine, "bind", side_effect=suite.machine.allocation))
            stack.enter_context(patch("rng_monitor.require_idle"))
            stack.enter_context(patch.object(Path, "rglob", return_value=range(864)))
            stack.enter_context(patch.object(suite, "run_row", side_effect=trial_row))
            stack.enter_context(patch.object(suite, "configure", side_effect=lambda a: setattr(a, "target", "device")))
            for name in ("declaration", "rtx", "offload", "pins", "scripts", "phase_plan", "frozen_phase"):
                result = dict(files={}, scripts={}, machine=m) if name in ("phase_plan", "frozen_phase") else {}
                stack.enter_context(patch.object(suite, name, return_value=result))
            self.assertEqual(suite.acquire(args), 1)
            self.assertEqual(json.loads((root / "trial/plan.json").read_text())["allocation"]["uuid"], uuid)
            end = json.loads((root / "trial/end.json").read_text())
            self.assertEqual(end["failed"], [failed])
            self.assertEqual(end["diagnostics"], [])
            self.assertEqual(set(end["results"]), set(rows))

    def test_used(self):
        for line in (1100, 1107, 1201, 1259, 1261, 1309, 1401, 1514, 1546, 1984, 1994):
            with self.subTest(line=line):
                self.assertTrue(any(a <= line <= b for a, b in plan.USED_NOT_DATA))

    def test_fresh(self):
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            (folder / "confout.manifest").touch()
            with self.assertRaisesRegex(ValueError, "restart files"):
                runner.execute("/usr/bin/false", folder, "test", "test")

    def test_missing_arm(self):
        self.assertEqual(len(runner.planned(None)), 96)

    def test_merge(self):
        def incompatible(*args):
            if args[:2] == ("merge-base", "--is-ancestor") and args[2] == runner.REQUIRED[1]:
                raise ValueError("unmerged B13")
        with self.assertRaisesRegex(ValueError, "unmerged"):
            runner.merged(incompatible, "c"*40, runner.REQUIRED)

    def test_frame(self):
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Prog.tests"))
        import restart_fixtures as fixtures
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            path = root / "confout_0.g7"
            fixtures.text_record(fixtures.example(0), path)
            data = path.read_bytes()
            digest = "%016X" % decoder.fnv1a64(data)
            text = f"ALF-restart-manifest 1\nowner 0 0 7 . - {len(data)} {digest} 3 9 18 9\nend\n"
            manifest = root / "confout.manifest"
            manifest.write_text(text)
            decoder.decode_manifest(manifest, root)
            for a, b in (("manifest 1", "manifest 2"), (" . ", " ../ "), (" . ", " Temp_0 "),
                         (" - ", " h5 "), (" - ", " .g7 "), (digest, digest.lower()),
                         ("end", "end extra"), ("end\n", "end"), ("owner ", "owner  ")):
                manifest.write_text(text.replace(a, b))
                with self.subTest(change=b), self.assertRaises(ValueError):
                    decoder.decode_manifest(manifest, root)

    def test_restart(self):
        import restart_matrix as matrix
        matrix.controls()

    def test_offload(self):
        import science_suite as suite
        with self.assertRaisesRegex(suite.Infrastructure, "kernel"):
            suite.offload("GPU execution observed schedule=individual target=initial sweeps=8")

    def test_inventory(self):
        import science_suite as suite
        cpu = suite.catalog("cpu")
        for key, items in (("a1-fields", [1, 4, 6, 7, 15]), ("exact-mala-tau", [1, 5, 12, 15]),
                           ("exact-mala-sequential", [1, 5, 12, 15])):
            for rng in plan.GENERATORS:
                with self.subTest(row=f"{rng}-{key}"):
                    self.assertEqual(cpu[f"{rng}-{key}"]["items"], items)
        self.assertEqual(len(cpu), 114)
        self.assertEqual(sum(len(suite.catalog(p)) for p in ("controls", "cpu", "initial", "device", "ensemble")), 434)
        self.assertIn("dev", suite.catalog("controls"))
        self.assertIn("dh", suite.catalog("controls"))

    def test_limitations(self):
        """No refusal is claimed for the rows that run, and the type 4 row is no physical reference."""
        import science_suite as suite
        self.assertFalse([k for k in suite.LIMITATIONS if "refusal" in k or "MALA" in k])
        found = {k: v for k, v in suite.LIMITATIONS.items() if "ype 4 fields" in k}
        self.assertEqual(list(found.values()), [[1, 4, 6, 7, 12, 15]])  # every item the a1-fields rows feed, and 12
        self.assertIn("SELF only, no exact reference", *found)

    def test_payload(self):
        import science_suite as suite
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work) / "trial"
            folder.mkdir()
            (folder / "log").touch()
            file = folder / "result.json"
            suite.matrix.write_json(file, dict(key="trial", passed=True, diagnostic=False,
                                               files={"log": runner.sha(folder / "log")}))
            (folder / "unexpected").touch()
            with self.assertRaisesRegex(ValueError, "inventory"):
                suite.score(folder.parent, "trial", runner.sha(file))

    def test_metadata(self):
        import restart_matrix as matrix
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            bins = {"Pot_scal": ([1.], [2., 3.])}
            def trial(which):
                folder = root / which
                folder.mkdir()
                (folder / "Pot_scal_info").write_text(which)
                (folder / "Pot_scal").write_text("2 (2.,3.) 1.")
                return matrix.Result(folder, "", [], [], [((1,), (2,))], bins, [], {})
            with self.assertRaisesRegex(ValueError, "metadata"):
                matrix.compare(trial("a"), trial("b"), 1.e-11)

    def test_outputs(self):
        import science_analysis
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            (folder / "Ener_scal").write_text("2 (1.,0.) 1.\n" * 10)
            with self.assertRaisesRegex(ValueError, "observable files"):
                science_analysis.full_output(folder, "L8_su2_1")
            with self.assertRaisesRegex(ValueError, "sign"):
                science_analysis.unit_signs({"Green_tau": ([.5, 1, 16, 21, .1], [])}, 16)

    def test_review(self):
        import restart_matrix as matrix
        import restart_fixtures
        rec = restart_fixtures.example(0)
        with self.assertRaisesRegex(ValueError, "independent decoder"):
            matrix.check_independent(rec, {"walker_id": 1})

    def test_table(self):
        import argparse
        import contextlib
        import io
        import json
        import science_suite as suite
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            args = argparse.Namespace(keep=folder, rehearse=True)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(suite.report(args), 1)
            lines = (folder / "NOT-DATA.tsv").read_text().splitlines()
            self.assertEqual(len(lines), 18)
            self.assertTrue(all(line.endswith("FAIL") for line in lines[1:]))
            self.assertIn("unsupported", lines[0])
            self.assertIn("reduced_stat_fail", lines[0])
            self.assertIn("missing", json.loads((folder / "failures.json").read_text()))
            self.assertEqual(suite.category("ValueError: stream corruption: next draws"), "stream")
            self.assertEqual(suite.category("ValueError: trajectory divergence: fields"), "trajectory")
            self.assertEqual(suite.category("ValueError: physical discrepancy"), "numerical")

    def test_false_refusal(self):
        """A generator change on restart is still a declared refusal: a run or another error must not pass for it."""
        import restart_matrix as matrix
        import science_suite as suite
        self.assertEqual(suite.catalog("cpu")["philox-text-rng"]["args"], ["text", "mz1", "rng"])
        reasons = []
        matrix.incompatible(lambda *args, **kw: reasons.append(kw.get("refusal")), "rng")
        reason = reasons[-1]
        self.assertTrue(reason)

        def check(status, text):
            with tempfile.TemporaryDirectory() as work:
                root = Path(work)
                (root / "stdout").touch()
                (root / "stderr").write_text(text)
                with patch.object(runner, "command", return_value=status):
                    matrix.checked(["/usr/bin/true"], root, refusal=reason)
        check(1, reason)
        for status, text in ((0, ""), (0, reason), (1, "another reason")):
            with self.subTest(status=status, text=text), self.assertRaisesRegex(ValueError, "expected " + reason):
                check(status, text)

    def test_mala_rows(self):
        """Philox runs the same driver command as Fortran, and only exit 0 passes. The planted-bias control too: it is
        the control of the sequential rows of both generators."""
        import science_exact
        for name in ("mala-sequential", "mala-tau", "mala-bias"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as work:
                folder = Path(work)
                args = SimpleNamespace(repo=folder, cpu=folder, rehearse=False)
                commands = {}
                for rng in plan.GENERATORS:
                    with patch.object(runner, "command", return_value=0) as command:
                        science_exact.exact(args, folder, rng, name)
                    commands[rng] = list(map(str, command.call_args[0][0]))
                got = commands["philox"]
                self.assertEqual(got[got.index("--rng") + 1], "philox")
                self.assertEqual([{"philox": "fortran"}.get(x, x) for x in got], commands["fortran"])

    def test_mala_refusal_fails(self):
        """The old refusal of ALF, sent through the real driver, now fails the row."""
        import science_exact
        repo = Path(__file__).resolve().parents[2]
        for name in ("mala-sequential", "mala-tau"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as work:
                folder = Path(work).resolve()
                exe = folder / "Prog/ALF.out"
                exe.parent.mkdir()
                exe.write_text("#!/bin/sh\necho 'no sequential or global-tau MALA' >&2\nexit 1\n")
                exe.chmod(0o755)
                root = folder / "row"
                root.mkdir()
                with self.assertRaisesRegex(ValueError, f"{name} exited 1"):
                    science_exact.exact(SimpleNamespace(repo=repo, cpu=folder, rehearse=True), root, "philox", name)
                self.assertIn("no sequential or global-tau MALA", (root / "stderr").read_text())

    def test_mala_verified(self):
        """exact_lib launches both generators alike and always verifies the finished run."""
        import shutil
        import sys
        import restart_matrix as matrix
        import science_exact
        repo = Path(__file__).resolve().parents[2]
        edits = dict(ham_U="2.d0", NBin="321", NSweep="100")
        with patch.object(sys, "path", [str(repo / "testsuite/Exact.tests"), *sys.path]):
            import exact_lib
            for label in ("mala_sequential", "mala_global_tau"):
                options = {}
                for rng in plan.GENERATORS:
                    with self.subTest(label=label, rng=rng), tempfile.TemporaryDirectory() as work, \
                            patch.object(sys, "argv", ["driver", "--rng", rng, "--keep", work]), \
                            patch.object(matrix, "checked") as launch, patch.object(science_exact, "verify") as verify:
                        shutil.rmtree(exact_lib.run_alf("ALF.out", repo / "Scripts_and_Parameters_files/Start", edits, label))
                        options[rng] = launch.call_args[1]
                        self.assertIsNone(options[rng].get("refusal"))
                        verify.assert_called_once()
                        self.assertEqual(verify.call_args[0][1], rng)
                        self.assertEqual({k: verify.call_args[0][3][k] for k in edits}, edits)
                self.assertEqual(options.get("philox"), options.get("fortran"))

    def test_type4_groups(self):
        """The type 4 row makes the same launches and comparisons as another Philox A1 row."""
        import restart_matrix as matrix
        import walker_reference as ref

        def launches(label):
            calls = []

            def run(name, width=1, **kw):
                calls.append((name, width, kw))
                return SimpleNamespace(name=name, states=[0, int(name == "perturb"), 0, 0])
            run.case, run.rng, run.ids, run.perturb = ref.CASES[label], "philox", (1, 2, 3, 4), (1, 5, 3, 4)
            with patch.object(matrix, "compare") as compare, patch.object(matrix, "match") as match:
                matrix.a1(run)
            pairs = [tuple(x.name for x in c[0]) for c in (*compare.call_args_list, *match.call_args_list)]
            return calls, pairs
        calls, pairs = launches("fields")
        self.assertEqual((calls, pairs), launches("mz1"))
        self.assertFalse([name for name, _, kw in calls if kw.get("refusal") or not kw.get("words")])
        self.assertEqual({name: width for name, width, kw in calls if not kw.get("ranks")},
                         {"group-1": 1, "group-2": 2, "group-4": 4, "perturb": 4, "part-2": 2, "part-4": 4})
        self.assertTrue(all(width == 1 and kw["ranks"] == 4 for _, width, kw in calls if kw.get("ranks")))
        self.assertTrue({("group-1", "controls"), ("group-2", "controls"), ("group-4", "controls"),
                         ("perturb", "altered"), ("part-4", "group-1")} <= set(pairs))

    def test_overlap(self):
        seeds = plan.read_seeds(Path(__file__).resolve().parents[2])
        seeds[1100-1] = seeds[198-1]
        with self.assertRaisesRegex(ValueError, "test seed"):
            plan.seed_map(seeds)

    def test_progress(self):
        import restart_matrix as matrix
        import restart_fixtures
        rec = restart_fixtures.example(0)
        rec["rng/position"] = 2
        with self.assertRaisesRegex(ValueError, "cursor"):
            matrix.check_cursor(rec)

    def test_manifest_state(self):
        import restart_matrix
        import restart_fixtures
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            path = folder / "test"
            rec = restart_fixtures.example(1)
            rec["rng/p"] = 4
            rec["rng/counter"][:2] = [2**32-1] * 2
            restart_fixtures.text_record(rec, path)
            self.assertEqual(decoder.decode_record(path)["rng/p"], 4)
            for name, value in (("rng/counter", [0, 0, 0, 0]), ("rng/key", [1, 1])):
                rec = restart_fixtures.example(1)
                rec[name] = value
                path = folder / name.split("/")[-1]
                restart_fixtures.text_record(rec, path)
                with self.assertRaisesRegex(ValueError, "stream"):
                    decoder.decode_record(path)

    def test_wrong_workload(self):
        import resident_benchmark
        from unittest.mock import patch
        repo = Path(__file__).resolve().parents[2]
        wrong = resident_benchmark.workload(4, "mz0")
        wrong.edits["Beta"] = 1.
        with tempfile.TemporaryDirectory() as work, patch.object(resident_benchmark, "workload", return_value=wrong):
            with self.assertRaisesRegex(ValueError, "workload"):
                runner.make_inputs(repo, Path(work) / "bad", "L4_mz0", (1,), 1)

    def test_pairing(self):
        import science_suite as suite
        rows = [dict(key="initial/philox-text-su2_1-HD", failure="trajectory divergence", attempted=True),
                dict(key="initial/philox-forced-text-su2_1-HD", failure=None, attempted=True)]
        pair, = suite.paired(rows)
        self.assertEqual(pair["forced"], "PASS")
        self.assertEqual(pair["natural"], "trajectory")
        rows[-1]["failure"] = "stream corruption"
        self.assertEqual(suite.paired(rows)[0]["forced"], "stream")

    def test_missing(self):
        import science_suite
        science_suite.controls()


if __name__ == "__main__":
    unittest.main()
