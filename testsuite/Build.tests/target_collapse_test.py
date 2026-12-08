#!/usr/bin/env python3
"""CI check "collapse only on a combined target construct" (ticket luisthremer/ALF#110, KNOWN_ISSUES QCF3):
check_target_collapse.findings() on small trees, and one run on the real repository. Expected values from runs of these
shapes with ifx 2025.3.0 on the Max 1550 (SuperMUC-NG Phase 2 jobs 574433, 574434, 574435) against the serial loops,
not from the code: wrong = the kernel gave wrong results there, correct = it gave the serial result."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_target_collapse as chk  # noqa: E402

# dev_potrf diagonal kernel (production-QCF-pinning-cholqr3 63df52fb): wrong (max |R - R_serial| = 4.0e-4 for m = 64)
POTRF = """\
       !$omp target parallel private(j, p, q, d, c1)
       do j = kb, ke
          !$omp single
          A(j,j) = cmplx(sqrt(real(A(j,j))), 0.d0, kind(0.d0))
          !$omp end single
          !$omp do
          do q = j+1, ke
             A(j,q) = A(j,q) / real(A(j,j))
          enddo
          !$omp end do
          !$omp do collapse(2)
          do q = j+1, ke
             do p = j+1, ke
                if (p <= q) A(p,q) = A(p,q) - conjg(A(j,p))*A(j,q)
             enddo
          enddo
          !$omp end do
       enddo
       !$omp end target parallel
"""

# the same kernel with a plain !$omp do for the update: correct (single/do barriers inside one target region are kept)
POTRF_NO_COLLAPSE = POTRF.replace("!$omp do collapse(2)", "!$omp do")

# teams distribute with a nested parallel do collapse(2), bounds from the distribute index: wrong (no iteration done)
TEAMS_NESTED = """\
  !$omp target teams distribute map(tofrom: cnt) private(p, q) OMP_TARGET_TL
  do j = 1, 4
     !$omp parallel do &
     !$omp& collapse(2)
     do q = j, 4
        do p = j, 4
           !$omp atomic
           cnt(j) = cnt(j) + 1
        enddo
     enddo
  enddo
"""

# the line's form: one combined kernel, bounds from host values: correct
COMBINED = """\
  do j = 1, 4
     !$omp target teams distribute parallel do collapse(2) map(tofrom: cnt) OMP_TARGET_TL
     do q = j, 4
        do p = j, 4
           cnt(j) = cnt(j) + 1
        enddo
     enddo
  enddo
"""


def write(root, path, text):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


def lines(r):
    return [int(x.split(":")[1]) for x in r]


class TargetCollapse(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def test_dev_potrf_fails_at_the_collapse(self):
        write(self.root, "Prog/gpu_stab_mod.F90", POTRF)
        r = chk.findings(self.root)
        self.assertEqual(lines(r), [11])
        self.assertIn("QCF3", r[0])

    def test_dev_potrf_without_collapse_passes(self):
        write(self.root, "Prog/gpu_stab_mod.F90", POTRF_NO_COLLAPSE)
        self.assertEqual(chk.findings(self.root), [])

    def test_nested_parallel_do_collapse_in_teams_fails(self):
        # the collapse clause is on the continuation line; the directive starts on line 3
        write(self.root, "Libraries/accelerate/k_mod.F90", TEAMS_NESTED)
        self.assertEqual(lines(chk.findings(self.root)), [3])

    def test_combined_target_collapse_passes(self):
        write(self.root, "Prog/gpu_measure_mod.F90", COMBINED.upper())
        self.assertEqual(chk.findings(self.root), [])

    def test_host_only_file_passes(self):
        # observables_mod: host parallel region with !$OMP DO COLLAPSE(3), no target compute construct in the file
        write(self.root, "Prog/observables_mod.F90",
              "  !$OMP PARALLEL\n  !$OMP DO COLLAPSE(3) SCHEDULE(DYNAMIC)\n  !$OMP END DO\n  !$OMP END PARALLEL\n"
              "  !$omp target update to(x)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_comment_is_not_a_directive(self):
        write(self.root, "Prog/a_mod.F90", "  !$omp target teams\n  ! !$omp do collapse(2)\n")
        self.assertEqual(chk.findings(self.root), [])

    def test_repository_is_clean(self):
        root = os.path.join(HERE, "..", "..")
        self.assertEqual(chk.findings(os.path.abspath(root)), [])


if __name__ == "__main__":
    unittest.main()
