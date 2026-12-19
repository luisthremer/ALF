#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Check stopped-run diagnostics without an ALF executable or an MPI launcher."""
import io
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import compare_schemes


START = Path(__file__).resolve().parents[2] / "Scripts_and_Parameters_files" / "Start"
TRACE = ("At line 42 of file example.F90\nFortran runtime error: End of file\n\n"
         "Error termination. Backtrace:\n#0  read_record\n#1  read_data\n#2  initialise\n#3  main\n"
         "::warning::launcher message\n" + "MPI cleanup\n" * 40 + "rank 1 exited with code 2")


class Diagnostics(unittest.TestCase):
    def run_case(self, scenario, stops, *options):
        def simulate(cmd, cwd, stdout, stderr, **kwargs):
            self.assertEqual(stderr, subprocess.STDOUT)
            directory = Path(cwd)
            scheme = directory.name
            if scenario == "Hubbard_restart" and not (directory / "confin").exists():
                (directory / "confout").touch()
                stdout.write("first stage of %s\n" % scheme)
                return subprocess.CompletedProcess(cmd, 0)
            if scheme not in stops:
                stdout.write("successful run\n")
                return subprocess.CompletedProcess(cmd, 0)
            stdout.buffer.write(scheme.encode() + b"\xff\n" + TRACE.encode())
            return subprocess.CompletedProcess(cmd, 2)

        log = io.StringIO()
        with tempfile.TemporaryDirectory() as work:
            args = ["compare_schemes.py", "--exe", "ALF.out", "--start", str(START), "--work", work,
                    "--only", scenario, "--n-delay", "0", "--jobs", "1", *options]
            with patch.object(sys, "argv", args), patch.object(subprocess, "run", simulate), redirect_stdout(log):
                self.assertEqual(compare_schemes.main(), 1)
        output = log.getvalue()
        self.assertNotIn("successful run", output)
        for scheme in stops:
            with self.subTest(scheme=scheme):
                self.assertIn("      | %s\ufffd\n      | %s\n" % (scheme, TRACE.replace("\n", "\n      | ")), output)
        return output

    def test_tempering(self):
        log = self.run_case("Hubbard_tempering", ["standard", "delayed"],
                            "--build", "tempering", "--mpiexec", "mpiexec")
        self.assertIn("standard run stops with exit code 2", log)
        self.assertIn("delayed also stopped with exit code 2", log)
        self.assertIn("0 scenario/scheme combinations compared, 1 failed", log)

    def test_restart(self):
        log = self.run_case("Hubbard_restart", ["delayed", "submatrix"])
        self.assertIn("first stage of delayed", log)
        self.assertNotIn("first stage of standard", log)
        self.assertIn("0 scenario/scheme combinations compared, 2 failed", log)

    def test_missing_stdout(self):
        log = io.StringIO()
        with tempfile.TemporaryDirectory() as work, redirect_stdout(log):
            compare_schemes.print_run_output(work)
        self.assertIn("(no stdout:", log.getvalue())


if __name__ == "__main__":
    unittest.main()
