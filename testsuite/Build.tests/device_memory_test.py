#!/usr/bin/env python3
"""CI check "every host/device copy goes through device_memory_mod" (ticket luisthremer/ALF#21): check_device_memory.findings()
on small trees, and one run on the real repository."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_device_memory as chk  # noqa: E402

OWNER = """module device_memory_mod
  Public :: G_d, Sync_to_device
  Complex (Kind=Kind(0.d0)), Allocatable :: G_d(:,:,:)
contains
  Subroutine Sync_to_device(name, n, x)
    !$omp target update to(x)
  end Subroutine Sync_to_device
  Subroutine Dev_map_state()
    !$omp target enter data map(alloc: G_d)
  end Subroutine Dev_map_state
end module device_memory_mod
"""


def write(root, path, text):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


class DeviceMemory(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        write(self.root, chk.OWNER, OWNER)

    def tearDown(self):
        self.tmp.cleanup()

    def test_owner_alone_is_clean(self):
        self.assertEqual(chk.findings(self.root), [])

    def test_update_in_prog_fails(self):
        write(self.root, "Prog/gpu/a_mod.F90", "x = 1\n    !$OMP target update from(G_d)\n")
        r = chk.findings(self.root)
        self.assertEqual(len(r), 1)
        self.assertIn("Prog/gpu/a_mod.F90:2", r[0])

    def test_update_in_backend_fails(self):
        write(self.root, "Libraries/accelerate/backends/cuda/l_mod.F90", "  !$omp target update from(dnrm(1:n))\n")
        self.assertEqual(len(chk.findings(self.root)), 1)

    def test_enter_exit_in_prog_fails(self):
        write(self.root, "Prog/gpu/a_mod.F90", "  !$omp target enter data map(alloc: X)\n  !$omp target exit data map(delete: X)\n")
        self.assertEqual(len(chk.findings(self.root)), 2)

    def test_backend_workspace_may_be_mapped(self):
        write(self.root, "Libraries/accelerate/backends/cuda/l_mod.F90", "  !$omp target enter data map(alloc: dnrm)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_map_of_an_array_section_in_prog_fails(self):
        write(self.root, "Prog/gpu/a_mod.F90", "  !$omp target teams distribute parallel do map(to: src(1:nel))\n")
        self.assertEqual(len(chk.findings(self.root)), 1)

    def test_continued_directive_is_read_as_one(self):
        # CX26: the clause stands on a continuation line, with and without the leading &
        for start in ("!$omp& ", "!$omp ", "!$OMP & "):
            write(self.root, "Prog/gpu/a_mod.F90", "  x = 1\n  !$omp target teams & ! why\n  !$omp& private(i) &\n  "
                  + start + "map(to: src(1:nel))\n")
            r = chk.findings(self.root)
            self.assertEqual(len(r), 1, start)
            self.assertIn("a_mod.F90:2:", r[0])
        write(self.root, "Prog/gpu/a_mod.F90", "  !$omp target &\n  !$omp& update from(x)\n")
        self.assertEqual(len(chk.findings(self.root)), 1)

    def test_map_of_a_scalar_in_prog_passes(self):
        write(self.root, "Prog/gpu/a_mod.F90", "  !$omp target map(to: ph0)\n  !$omp target teams reduction(+:s) map(tofrom: s)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_test_names_an_owner_array_fails(self):
        # G14: the test uses G_d from the owner and updates it itself
        write(self.root, "testsuite/GPU.tests/53-x.F90",
              "  Use device_memory_mod, only: G_d\n  !$omp target update to(G_d)\n")
        r = chk.findings(self.root)
        self.assertEqual(len(r), 1)
        self.assertIn("G_d", r[0])

    def test_test_with_own_arrays_passes(self):
        write(self.root, "testsuite/GPU.tests/55-x.F90", "  !$omp target enter data map(to: A, C)\n  !$omp target update from(A)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_continuation_and_comment(self):
        write(self.root, "Prog/gpu/a_mod.F90", "  ! !$omp target update to(x) is not code\n  x = 1 ! !$omp target update\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_repository_is_clean(self):
        root = os.path.join(HERE, "..", "..")
        self.assertEqual(chk.findings(os.path.abspath(root)), [])


if __name__ == "__main__":
    unittest.main()
