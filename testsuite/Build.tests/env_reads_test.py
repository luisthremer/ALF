#!/usr/bin/env python3
"""CI check "no environment read outside accelerate/config" (ticket luisthremer/ALF#18): check_env_reads.reads() on small
trees, and one run on the real repository."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_env_reads as chk  # noqa: E402


def write(root, path, text):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


class EnvReads(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def test_config_folder_may_read(self):
        write(self.root, "Libraries/accelerate/config/debug_mod.F90", "call get_environment_variable('X', v)\n")
        self.assertEqual(chk.reads(self.root), [])

    def test_fortran_read_elsewhere_fails(self):
        write(self.root, "Prog/gpu/a_mod.F90", "x = 1\n  Call GET_ENVIRONMENT_VARIABLE('ALF_X', v)\n")
        r = chk.reads(self.root)
        self.assertEqual(len(r), 1)
        self.assertIn("Prog/gpu/a_mod.F90:2", r[0])

    def test_cpp_getenv_fails(self):
        write(self.root, "Libraries/accelerate/backends/hip/k.cpp", 'int a = 1;\nconst char *e = std::getenv("ALF_X");\n')
        self.assertEqual(len(chk.reads(self.root)), 1)

    def test_c_getenv_fails_in_header(self):
        write(self.root, "Libraries/accelerate/backends/shared/b.h", 'static inline int f() { return getenv("A") != 0; }\n')
        self.assertEqual(len(chk.reads(self.root)), 1)

    def test_python_environ_fails(self):
        write(self.root, "Prog/init/g.py", "import os\nv = os.environ['A']\n")
        self.assertEqual(len(chk.reads(self.root)), 1)

    def test_comments_are_no_reads(self):
        write(self.root, "Prog/a_mod.F90", "! call get_environment_variable('A', v)\nx = 1 ! getenv\n")
        write(self.root, "Prog/k.cpp", '// getenv("A")\n/* getenv("A")\n   still getenv("B") */\nint x; /* getenv */ int y;\n')
        self.assertEqual(chk.reads(self.root), [])

    def test_string_with_comment_mark_is_not_cut(self):
        write(self.root, "Prog/a_mod.F90", "call get_environment_variable('A!', v)\n")
        self.assertEqual(len(chk.reads(self.root)), 1)

    def test_omp_num_threads_exception_is_only_that_variable(self):
        f = "Libraries/parallel/check_omp_num_threads_mod.F90"
        write(self.root, f, 'call get_environment_variable("OMP_NUM_THREADS", value, length)\n')
        self.assertEqual(chk.reads(self.root), [])
        write(self.root, f, 'call get_environment_variable("OMP_NUM_THREADS", value, length)\ncall get_environment_variable("HOME", v)\n')
        self.assertEqual(len(chk.reads(self.root)), 1)
        write(self.root, "Prog/other_mod.F90", 'call get_environment_variable("OMP_NUM_THREADS", value, length)\n')
        self.assertEqual(len(chk.reads(self.root)), 2)

    def test_testsuite_and_scripts_are_not_scanned(self):
        write(self.root, "testsuite/t.py", "import os\nos.environ['A']\n")
        write(self.root, "Scripts_and_Parameters_files/s.py", "import os\nos.getenv('A')\n")
        self.assertEqual(chk.reads(self.root), [])

    def test_real_repository_has_no_read_outside_config(self):
        repo = os.path.abspath(os.path.join(HERE, "..", ".."))
        self.assertEqual(chk.reads(repo), [], "environment read outside Libraries/accelerate/config/")


if __name__ == "__main__":
    unittest.main()
