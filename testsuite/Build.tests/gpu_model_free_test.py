#!/usr/bin/env python3
"""CI check "GPU code knows no model" (ticket luisthremer/ALF#28): check_gpu_model_free.findings() on small trees, and one run
on the real repository."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_gpu_model_free as chk  # noqa: E402


def write(root, path, text):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


class ModelFree(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def run_chk(self, path, text):
        write(self.root, path, text)
        return chk.findings(self.root, allow=[])

    def test_generic_code_is_clean(self):
        self.assertEqual(self.run_chk("Prog/montecarlo/a_mod.F90", "  do i = 1, size(Obs_eq)\n     call walk(Obs_eq(i))\n  enddo\n"), [])

    def test_model_name_in_string(self):
        r = self.run_chk("Prog/montecarlo/a_mod.F90", "  if (trim(hn) == 'Kondo') x = 1\n")
        self.assertEqual(len(r), 1)
        self.assertIn("Prog/montecarlo/a_mod.F90:1: model name", r[0])

    def test_model_name_in_comment_is_ignored(self):
        self.assertEqual(self.run_chk("Prog/montecarlo/a_mod.F90", "  x = 1   ! as for 'Hubbard'\n"), [])
        self.assertEqual(self.run_chk("Libraries/accelerate/backends/hip/k.hip.cpp", "int x; // 'Kondo'\n/* \"tV\"\n \"LRC\" */\n"), [])

    def test_model_module(self):
        self.assertEqual(len(self.run_chk("Prog/montecarlo/a_mod.F90", "  Use Hamiltonian_Hubbard_smod, only: x\n")), 1)

    def test_layout_and_parameter(self):
        r = self.run_chk("Prog/montecarlo/a_mod.F90", "  Obs_scal(2)%Obs_vec(1) = z\n  o_u = ham_U\n  call f('SpinZ')\n")
        self.assertEqual(len(r), 3)

    def test_owner_and_recording_layout(self):
        path = "Prog/observables/gpu_measure_mod.F90"
        write(self.root, path, "  call visit(owner%eq(i), probe%local(j), Obs_tau(k))\n"
              "  call visit(owner%eq(2))\n  call visit(probe % LOCAL ( 1 ))\n"
              "  call visit(dest%tau(3))\n  call visit(view%scal(1))\n"
              "  Obs_scal(1)%Obs_vec(1) = Obs_scal(1)%Obs_vec(1) + G(1,2,1)\n"
              "  & probe%scal(1)%Obs_vec(1) = probe%scal(1)%Obs_vec(1) + G(1,2,1)\n")
        found = chk.findings(self.root)
        self.assertEqual(len(found), 6)
        for i in range(2, 8):
            self.assertTrue(any(f"{path}:{i}: observable layout" in finding for finding in found))

    def test_type_bound_procedure_and_ham_name(self):
        self.assertEqual(self.run_chk("Prog/montecarlo/a_mod.F90", "  Call ham%Ham_set()\n  x = ham_name\n"), [])

    def test_c_string(self):
        self.assertEqual(len(self.run_chk("Libraries/accelerate/backends/cuda/k.cu", "const char *m = \"Spin_Peierls\";\n")), 1)

    def test_allow_entry(self):
        write(self.root, "Prog/montecarlo/v_mod.F90", "  ok = trim(hn) == 'KONDO'\n")
        self.assertEqual(chk.findings(self.root, allow=[("Prog/montecarlo/v_mod.F90", "trim(hn) == 'KONDO'", "#0")]), [])

    def test_stale_allow_entry(self):
        r = chk.findings(self.root, allow=[("Prog/montecarlo/v_mod.F90", "gone", "#0")])
        self.assertEqual(len(r), 1)
        self.assertIn("no longer matches", r[0])

    def test_repository_is_clean(self):
        self.assertEqual(chk.findings(os.path.join(HERE, "..", "..")), [])


if __name__ == "__main__":
    unittest.main()
