#!/usr/bin/env python3
"""check_vertex_rules.py on small trees with planted copies, and one report on the repository (luisthremer/ALF#407)."""
import contextlib
import io
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_vertex_rules as chk  # noqa: E402

# the forms in which the rules stand in the code today
FORTRAN = """\
        Weight = S0 * abs(  real(Phase_st * Ratiotot, kind=Kind(0.d0))/real(Phase_st,kind=Kind(0.d0)) )
        ! a comment: Weight > ranf_val
        if ( Weight > comparison )  Then
           Phase = Phase * Ratiotot/sqrt(Ratiotot*conjg(Ratiotot))
        toggle = T0 .gt. ranf_wrap()
"""
CXX = """\
      const double weight = rw[2] * rw[3] * VX_FABS(pr_.x / phs.x);  // weight > draw
      if (weight > rw[4]) {
        phs = phs * rt / mk(VX_SQRT(nrm.x), 0.0);
"""
CLEAN = """\
        if (mc_step_weight > 0.d0) x = weighted > y
        force = real( Phase*force_new,kind(0.d0)) / Real(Phase,kind(0.d0))
        call Rule_decide(weight, draw, accept)
"""


class VertexRules(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, path, text):
        p = os.path.join(self.root, path)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as f:
            f.write(text)

    def run_main(self, *args):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            rc = chk.main([*args, self.root])
        return rc, out.getvalue()

    def test_fortran_copies(self):
        self.write("Prog/a_mod.F90", FORTRAN)
        self.assertEqual([c[1:] for c in chk.copies(self.root)],
                         [(1, "weight"), (3, "decision"), (4, "phase"), (5, "decision")])

    def test_cxx_copies(self):
        self.write("Libraries/accelerate/backends/shared/b.h", CXX)
        self.assertEqual([c[1:] for c in chk.copies(self.root)], [(1, "weight"), (2, "decision"), (3, "phase")])

    def test_rule_file_and_callers_are_clean(self):
        self.write(chk.RULE_FILE, "  RULE_LET(accept, weight > draw)\n")
        self.write("Prog/a_mod.F90", CLEAN)
        self.assertEqual(chk.copies(self.root), [])
        self.assertEqual(self.run_main("--strict")[0], 0)

    def test_only_strict_fails(self):
        self.write("Prog/a_mod.F90", FORTRAN)
        rc, text = self.run_main()
        self.assertEqual(rc, 0)
        self.assertIn("Prog/a_mod.F90:3: decision", text)
        self.assertEqual(self.run_main("--strict")[0], 1)

    def test_report_on_the_repository(self):
        self.assertEqual(chk.main([]), 0)


if __name__ == "__main__":
    unittest.main()
