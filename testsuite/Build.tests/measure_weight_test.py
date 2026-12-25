#!/usr/bin/env python3
"""CI check "one home for the weight, sign and count of a measurement" (luisthremer/ALF#458):
check_measure_weight.findings() on small trees, and one run on the real repository."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_measure_weight as chk  # noqa: E402

# The lines every model had before the rule got one home
OLD = """\
          ZP = PHASE/Real(Phase, kind(0.D0))
          ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
          ZS = ZS*Mc_step_weight
          Do I = 1,Size(dest_scal,1)
             dest_scal(I)%N         =  dest_scal(I)%N + 1
             dest_scal(I)%Ave_sign  =  dest_scal(I)%Ave_sign + Real(ZS,kind(0.d0))
          Enddo
"""
NEW = """\
          ! was: ZP = PHASE/Real(Phase, kind(0.D0))
          Call Obs_weights(Phase, Mc_step_weight, ZP, ZS)
          Call Obs_count_sign(dest_scal, ZS)
          If (dest_scal(1)%Ave_sign == 0.d0) Zrho = Real(ZP)
"""


class MeasureWeight(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        for folder in chk.FOLDERS:
            os.makedirs(os.path.join(self.root, folder))

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, name, text, folder=chk.FOLDERS[0]):
        with open(os.path.join(self.root, folder, name), "w") as f:
            f.write(text)

    def lines(self):
        return [int(x.split(":")[1]) for x in chk.findings(self.root)]

    def test_formula_in_a_model_fails(self):
        self.write("Hamiltonian_A_smod.F90", OLD)
        self.assertEqual(self.lines(), [1, 2, 6])

    def test_calls_of_the_helpers_pass(self):
        self.write("Hamiltonian_A_smod.F90", NEW)
        self.assertEqual(chk.findings(self.root), [])

    def test_continued_and_respelled_formula_fails(self):
        self.write("Hamiltonian_A_smod.F90", "  x = 1\n  ZP = phase / REAL ( &\n     & Phase, 8)\n")
        self.assertEqual(self.lines(), [2])

    def test_template_and_test_models_are_scanned(self):
        for folder, name in [(chk.FOLDERS[0], "Hamiltonian_##NAME##_smod.F90")] + [(f, "Hamiltonian_T_smod.F90") for f in chk.FOLDERS[1:]]:
            self.write(name, OLD, folder)
        found = chk.findings(self.root)
        self.assertEqual(sorted({x.rsplit(":", 2)[0].rsplit("/", 1)[0] for x in found}), sorted(chk.FOLDERS))
        self.assertEqual(len(found), 3 * len(chk.FOLDERS))

    def test_repository_is_clean(self):
        self.assertEqual(chk.findings(os.path.abspath(os.path.join(HERE, "..", ".."))), [])


if __name__ == "__main__":
    unittest.main()
