#!/usr/bin/env python3
"""CI check "every reduction variable of a target construct is mapped tofrom" (ticket luisthremer/ALF#108, KNOWN_ISSUES
G13): check_target_reduction.findings() on small trees, and one run on the real repository. Expected values from the
OpenMP 4.5 rule (a scalar on a target construct is firstprivate unless mapped), not from the code."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_target_reduction as chk  # noqa: E402


def write(root, path, text):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


class TargetReduction(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def test_unmapped_reduction_fails(self):
        # the G13 pattern (gpu_measure_mod k_terms)
        write(self.root, "Prog/a_mod.F90", "    s = 0\n    !$omp target teams distribute parallel do reduction(+:s)\n")
        r = chk.findings(self.root)
        self.assertEqual(len(r), 1)
        self.assertIn("Prog/a_mod.F90:2", r[0])
        self.assertIn(" s ", r[0])

    def test_mapped_reduction_passes(self):
        write(self.root, "Prog/a_mod.F90",
              "  !$omp target teams distribute parallel do reduction(+:isum_d) map(tofrom: isum_d)\n"
              "  !$OMP TARGET TEAMS DISTRIBUTE PARALLEL DO REDUCTION(+:S) MAP(FROM:S)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_two_clauses_one_unmapped_fails(self):
        write(self.root, "Libraries/l_mod.F90",
              "  !$omp target teams distribute parallel do reduction(max:xm) reduction(+:na, nb) map(tofrom: xm, na)\n")
        r = chk.findings(self.root)
        self.assertEqual(len(r), 1)
        self.assertIn("nb", r[0])
        self.assertNotIn("xm", r[0])

    def test_continuation_line_is_read(self):
        write(self.root, "Prog/a_mod.F90",
              "  !$omp target teams distribute parallel do private(z) &\n  !$omp& reduction(+:s)\n"
              "  !$omp target teams distribute parallel do reduction(+:t) &\n  !$omp map(tofrom: t)\n")
        r = chk.findings(self.root)
        self.assertEqual(len(r), 1)
        self.assertIn("Prog/a_mod.F90:1", r[0])

    def test_reduction_inside_a_target_region_passes(self):
        # a nested parallel do reduction is not on a target construct: the variable lives on the device
        write(self.root, "Prog/a_mod.F90",
              "  !$omp target teams distribute private(s1)\n  do m = 1, n\n  !$omp parallel do reduction(+:s1)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_comment_is_not_a_directive(self):
        write(self.root, "Prog/a_mod.F90", "  ! !$omp target teams reduction(+:s)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_repository_is_clean(self):
        root = os.path.join(HERE, "..", "..")
        self.assertEqual(chk.findings(os.path.abspath(root)), [])


if __name__ == "__main__":
    unittest.main()
