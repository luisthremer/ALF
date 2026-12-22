#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Negative controls on the B14 drivers, using only artificial files."""
from pathlib import Path
import tempfile
import unittest

import science_plan as plan
import science_run as runner
import science_v2 as decoder


class Controls(unittest.TestCase):
    def test_used(self):
        for line in (1100, 1107, 1201, 1259, 1261):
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
        for key in ("philox-a1-fields", "philox-exact-mala-tau", "philox-exact-mala-sequential"):
            self.assertEqual(suite.catalog("cpu")[key]["items"], [10, 15])
        self.assertIn("dev", suite.catalog("controls"))
        self.assertIn("dh", suite.catalog("controls"))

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
            self.assertIn("missing", json.loads((folder / "failures.json").read_text()))
            self.assertEqual(suite.category("ValueError: stream corruption: next draws"), "stream")
            self.assertEqual(suite.category("ValueError: trajectory divergence: fields"), "trajectory")
            self.assertEqual(suite.category("ValueError: physical discrepancy"), "numerical")

    def test_false_refusal(self):
        import argparse
        import science_exact
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work)
            args = argparse.Namespace(repo=folder, cpu=folder, rehearse=True)
            (folder / "stderr").write_text("ValueError: expected sequential or global-tau MALA, rc=0")
            with patch.object(runner, "command", return_value=1):
                with self.assertRaisesRegex(ValueError, "missing specific"):
                    science_exact.exact(args, folder, "philox", "mala-tau")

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
