#!/usr/bin/env python3
"""The tools that compare runs must reject what is missing, not finite or not what was asked for: gpu_e2e.compare and
gpu_cases.compare (KNOWN_ISSUES CX16), exact_lib.bins (CX18), rank_r_precision.wrong_scheme (CX24)."""
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
for folder in ("GPU.tests", "Exact.tests", "Lowrank.tests"):
    sys.path.insert(0, os.path.join(HERE, "..", folder))
import exact_lib  # noqa: E402
import gpu_cases  # noqa: E402
import gpu_e2e  # noqa: E402
import rank_r_precision  # noqa: E402

ROW = "         2 ( %s, 0.00000000000000000E+000)  0.10000000000000000E+001\n"
GOOD = {"confout_0": "1\n", "Ener_scal": ROW % "-0.5E+000", "Green_tau": "0.1 0.2\n"}


class Folder(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = tmp.name

    def folder(self, name, files):
        d = os.path.join(self.root, name)
        os.makedirs(d, exist_ok=True)
        for f, text in files.items():
            with open(os.path.join(d, f), "w") as out:
                out.write(text)
        return d


class Compare(Folder):
    def bad(self, active, reference, strict=False):
        a, b = self.folder("a", active), self.folder("b", reference)
        first = gpu_e2e.compare(a, b, strict)[0]
        self.assertEqual(bool(first), bool(gpu_cases.compare(a, b, strict, 1e-11)[0]))
        return first

    def test_equal(self):
        self.assertEqual(self.bad(GOOD, GOOD), [])

    def test_small_and_large_difference(self):
        self.assertEqual(self.bad(dict(GOOD, Green_tau="0.1 0.2000000000001\n"), GOOD), [])
        self.assertEqual(len(self.bad(dict(GOOD, Green_tau="0.1 0.3\n"), GOOD)), 1)

    def test_observable_missing_in_the_active_run(self):
        self.assertEqual(self.bad({"confout_0": "1\n"}, GOOD),
                         ["Ener_scal (only in the reference)", "Green_tau (only in the reference)"])

    def test_observable_missing_in_the_reference(self):
        self.assertEqual(self.bad(GOOD, {"confout_0": "1\n"}), ["Ener_scal (missing)", "Green_tau (missing)"])

    def test_same_nan_in_both(self):
        for word in ("NaN", "Infinity", "-Inf", "*" * 25):
            files = dict(GOOD, Ener_scal=ROW % word)
            self.assertEqual(self.bad(files, files), ["Ener_scal (NaN or Inf)"], word)
            self.assertEqual(self.bad(files, files, strict=True), ["Ener_scal (NaN or Inf)"], word)

    def test_no_output(self):
        self.assertEqual(self.bad({}, {}), ["no output file"])

    def test_hdf5_without_h5diff(self):
        files = {"data.h5": "x"}
        with mock.patch.object(gpu_e2e.shutil, "which", return_value=None):
            self.assertEqual(len(self.bad(files, files)), 1)

    def test_hdf5_nan_and_difference(self):
        def tools(nan, status):
            def run(cmd, **_):
                return subprocess.CompletedProcess(cmd, 0, stdout="(0): 1.5, %s\n" % ("nan" if nan else "2"))
            return (mock.patch.object(gpu_e2e.shutil, "which", return_value="/tool"),
                    mock.patch.object(gpu_e2e.subprocess, "run", side_effect=run),
                    mock.patch.object(gpu_e2e.subprocess, "call", return_value=status))
        for nan, status, wrong in ((False, 0, 0), (True, 0, 1), (False, 1, 1), (False, 2, 1)):
            a, b, c = tools(nan, status)
            with a, b, c:
                self.assertEqual(len(self.bad({"data.h5": "x"}, {"data.h5": "x"})), wrong)


class Bins(Folder):
    def read(self, text, nbin=3, **options):
        d = self.folder("run", {"parameters": "&VAR_QMC\nNwrap = 10\nNBin = %d  ! bins\n/\n" % nbin, "Ener_scal": text})
        return exact_lib.bins(d, "Ener_scal", **options)

    def test_good(self):
        self.assertEqual(self.read(ROW % "-0.5D+000" + ROW % "1.0" + ROW % "3"), [(-0.5, 1.0), (1.0, 1.0), (3.0, 1.0)])
        self.assertEqual(len(self.read(ROW % "1.0", expect=1)), 1)

    def test_bad_rows_and_counts(self):
        good = ROW % "0.5"
        for text in (good + ROW % "NaN" + ROW % "NaN", good + ROW % "Infinity" + good, good + good, 4*good, good + good + good[:40],
                     good + good + "\n", good + good + ROW % "0.5E", ""):
            with self.assertRaises(SystemExit):
                self.read(text)


class Scheme(Folder):
    INFO = " Sequential scheme: delayed, N_delay = 4\n Low-rank update counts (host path): %s\n"

    def test_scheme(self):
        with mock.patch.object(rank_r_precision, "lowrank_counts", side_effect=lambda d: self.counts):
            d = self.folder("run", {"info": self.INFO})
            for counts, scheme, wrong in (((90, 40), "delayed", False), ((90, 40), "submatrix", True), ((0, 0), "delayed", True),
                                          ((90, 0), "delayed", True), ((0, 0), "standard", False), ((90, 40), "standard", True)):
                self.counts = counts
                self.assertEqual(rank_r_precision.wrong_scheme(d, scheme) is not None, wrong, (counts, scheme))
            self.counts = (90, 40)
            self.assertIsNotNone(rank_r_precision.wrong_scheme(self.folder("empty", {}), "delayed"))


if __name__ == "__main__":
    unittest.main(warnings="ignore")
