#!/usr/bin/env python3
"""Dependency direction of the library tree (ticket luisthremer/ALF#6): common <- linalg <- accelerate.

Tests of check_library_layers.violations() on small trees, and one run on the real repository.
"""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_library_layers as chk  # noqa: E402


def write(root, path, text="\n"):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


class LibraryLayers(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        write(self.root, "Libraries/common/err_mod.F90", "module err_mod\nend module err_mod\n")
        write(self.root, "Libraries/accelerate/backends/hip/vendor_mod.F90", "module vendor_mod\nend module vendor_mod\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_clean_tree_has_no_violation(self):
        write(self.root, "Libraries/linalg/la_mod.F90", "module la_mod\n  use err_mod, only: e\nend module la_mod\n")
        self.assertEqual(chk.violations(self.root), [])

    def test_hdf5_installation_is_not_vendor_source(self):
        write(self.root, "Libraries/HDF5/GCC_version_15.1.0/include/H5public.h", "/* installed header */\n")
        self.assertEqual(chk.violations(self.root), [])

    def test_a_folder_that_only_starts_with_hdf5_is_checked(self):
        write(self.root, "Libraries/HDF5_extra/x.cu", "/* vendor source */\n")
        self.assertEqual(len(chk.violations(self.root)), 1)

    def test_only_the_named_posix_source_may_sit_in_io(self):
        write(self.root, "Libraries/io/alf_fs.c", "/* POSIX calls, no vendor */\n")
        self.assertEqual(chk.violations(self.root), [])
        write(self.root, "Libraries/io/other.c", "/* anything else */\n")
        write(self.root, "Libraries/linalg/alf_fs.c", "/* same name, other folder */\n")
        self.assertEqual(len(chk.violations(self.root)), 2)

    def test_header_elsewhere_in_libraries_fails(self):
        write(self.root, "Libraries/linalg/vendor.h", "/* header */\n")
        self.assertEqual(len(chk.violations(self.root)), 1)

    def test_linalg_using_accelerate_fails(self):
        write(self.root, "Libraries/linalg/la_mod.F90", "module la_mod\n  USE Vendor_mod, only: v\nend module la_mod\n")
        v = chk.violations(self.root)
        self.assertEqual(len(v), 1)
        self.assertIn("la_mod.F90", v[0])

    def test_commented_use_is_not_a_use(self):
        write(self.root, "Libraries/linalg/la_mod.F90", "module la_mod\n  ! use vendor_mod\nend module la_mod\n")
        self.assertEqual(chk.violations(self.root), [])

    def test_common_using_linalg_fails(self):
        write(self.root, "Libraries/linalg/la_mod.F90", "module la_mod\nend module la_mod\n")
        write(self.root, "Libraries/common/bad_mod.F90", "module bad_mod\n  use la_mod\nend module bad_mod\n")
        self.assertEqual(len(chk.violations(self.root)), 1)

    def test_analysis_using_accelerate_fails(self):
        write(self.root, "Analysis/prog.F90", "program p\n  use vendor_mod\nend program p\n")
        self.assertEqual(len(chk.violations(self.root)), 1)

    def test_analysis_using_parallel_or_simulation_fails(self):
        write(self.root, "Libraries/parallel/par_mod.F90", "module par_mod\nend module par_mod\n")
        write(self.root, "Prog/montecarlo/sim_mod.F90", "module sim_mod\nend module sim_mod\n")
        write(self.root, "Analysis/jackknife/p.F90", "program p\n  use par_mod\n  use sim_mod, only: x\nend program p\n")
        self.assertEqual(len(chk.violations(self.root)), 2)

    def test_analysis_may_use_common_io_lattice_linalg_and_itself(self):
        write(self.root, "Libraries/linalg/la_mod.F90", "module la_mod\nend module la_mod\n")
        write(self.root, "Libraries/io/io_mod.F90", "module io_mod\nend module io_mod\n")
        write(self.root, "Libraries/lattice/lat_mod.F90", "module lat_mod\nend module lat_mod\n")
        write(self.root, "Analysis/maxent/m_mod.F90", "module m_mod\n  use err_mod\nend module m_mod\n")
        write(self.root, "Analysis/jackknife/p.F90",
              "program p\n  use la_mod\n  use io_mod\n  use lat_mod\n  use m_mod\n  use hdf5\nend program p\n")
        self.assertEqual(chk.violations(self.root), [])

    def test_analysis_listed_exceptions_are_allowed(self):
        write(self.root, "Libraries/parallel/par_mod.F90", "module check_omp_num_threads_mod\nend module check_omp_num_threads_mod\n")
        write(self.root, "Prog/model/lat_mod.F90", "module predefined_lattices\nend module predefined_lattices\n")
        write(self.root, "Analysis/p.F90", "program p\n  use check_omp_num_threads_mod\n  use Predefined_Lattices, only: x\nend program p\n")
        self.assertEqual(chk.violations(self.root), [])

    def test_vendor_source_outside_backends_fails(self):
        write(self.root, "Libraries/linalg/kernel.cu")
        write(self.root, "Libraries/Modules/shim.cpp")
        write(self.root, "Libraries/accelerate/backends/cuda/ok.cu")
        self.assertEqual(len(chk.violations(self.root)), 2)

    def test_linalg_with_a_gpu_switch_fails(self):
        write(self.root, "Libraries/linalg/la_mod.F90",
              "module la_mod\n#if defined(ALF_LA_CUDA)\n#endif\n#ifdef ALF_GPU\n#endif\nend module la_mod\n")
        v = chk.violations(self.root)
        self.assertEqual(len(v), 2)
        self.assertIn("GPU switch", v[0])

    def test_linalg_numerical_switch_is_allowed(self):
        write(self.root, "Libraries/linalg/la_mod.F90", "module la_mod\n#if defined(QRREF)\n#endif\nend module la_mod\n")
        self.assertEqual(chk.violations(self.root), [])

    def test_linalg_has_no_listed_exception(self):
        write(self.root, "Libraries/linalg/linalg_mod.F90", "module linalg_mod\n  use vendor_mod\nend module linalg_mod\n")
        self.assertEqual(len(chk.violations(self.root)), 1)


class RealRepository(unittest.TestCase):
    def test_repository_holds_the_rules(self):
        self.assertEqual(chk.violations(os.path.join(HERE, "..", "..")), [])


if __name__ == "__main__":
    unittest.main()
