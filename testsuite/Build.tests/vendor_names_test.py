#!/usr/bin/env python3
"""CI check "vendor-specific code stays in the backends" (ticket luisthremer/ALF#30): check_vendor_names.findings() on small
trees, and one run on the real repository (its ALLOW list is the checklist of luisthremer/ALF#35)."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_vendor_names as chk  # noqa: E402


def write(root, path, text):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


class VendorNames(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        write(self.root, "Libraries/accelerate/backends/hip/k_mod.F90", "module alf_hipk_mod\nend module alf_hipk_mod\n")
        write(self.root, "Libraries/accelerate/backends/hip/b_mod.F90", "module accel_backend_mod\nend module accel_backend_mod\n")

    def tearDown(self):
        self.tmp.cleanup()

    def run_chk(self, path, text, allow=()):
        write(self.root, path, text)
        return chk.findings(self.root, allow=list(allow))

    def test_generic_code_is_clean(self):
        self.assertEqual(self.run_chk("Prog/montecarlo/a_mod.F90", "  call Sync_to_host('G', n, G_d)\n  ok = shipped\n"), [])

    def test_vendor_word_in_string_and_identifier(self):
        r = self.run_chk("Prog/montecarlo/a_mod.F90", "  write(*,*) 'NVIDIA only'\n  call sycl_gemm(x)\n")
        self.assertEqual(len(r), 2)
        self.assertIn("word nvidia", r[0])
        self.assertIn("word sycl", r[1])

    def test_comment_is_ignored(self):
        self.assertEqual(self.run_chk("Prog/montecarlo/a_mod.F90", "  x = 1   ! as on the A30 (CUDA)\n"), [])

    def test_technology_switch(self):
        r = self.run_chk("Prog/montecarlo/a_mod.F90", "#if defined(ALF_LA_HIP) || defined(ALF_LA_ONEMKL)\n#endif\n")
        self.assertEqual(sorted(x.split(": ")[1] for x in r), ["switch ALF_LA_HIP", "switch ALF_LA_ONEMKL"])

    def test_alf_gpu_only_in_device_modules(self):
        self.assertEqual(len(self.run_chk("Prog/montecarlo/a_mod.F90", "#ifdef ALF_GPU\n#endif\n")), 1)
        os.remove(os.path.join(self.root, "Prog/montecarlo/a_mod.F90"))
        self.assertEqual(self.run_chk("Prog/montecarlo/device_path_mod.F90", "#ifdef ALF_GPU\n#endif\n"), [])
        self.assertEqual(self.run_chk("Libraries/accelerate/config/c_mod.F90", "#ifdef ALF_GPU\n#endif\n"), [])

    def test_backend_module(self):
        r = self.run_chk("Prog/observables/a_mod.F90", "  Use alf_hipk_mod, only: hk_enabled\n  Use accel_backend_mod, only: x\n")
        self.assertEqual(len(r), 1)
        self.assertIn("module alf_hipk_mod", r[0])

    def test_backends_are_not_scanned(self):
        self.assertEqual(self.run_chk("Libraries/accelerate/backends/cuda/x.cu", "// cuda\nint cuda_x;\n"), [])

    def test_allow_counts(self):
        text = "#if defined(ALF_LA_HIP)\n#endif\n#if defined(ALF_LA_HIP)\n#endif\n"
        ok = [("Prog/montecarlo/a_mod.F90", "switch ALF_LA_HIP", 2, "#0")]
        self.assertEqual(self.run_chk("Prog/montecarlo/a_mod.F90", text, ok), [])
        r = self.run_chk("Prog/montecarlo/a_mod.F90", text, [("Prog/montecarlo/a_mod.F90", "switch ALF_LA_HIP", 1, "#0")])
        self.assertEqual(len(r), 2)
        r = self.run_chk("Prog/montecarlo/a_mod.F90", text, [("Prog/montecarlo/a_mod.F90", "switch ALF_LA_HIP", 3, "#0")])
        self.assertEqual(len(r), 1)
        self.assertIn("lower it", r[0])

    def test_repository_is_clean(self):
        self.assertEqual(chk.findings(os.path.join(HERE, "..", "..")), [])


if __name__ == "__main__":
    unittest.main()
