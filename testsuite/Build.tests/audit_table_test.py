#!/usr/bin/env python3
"""Check "every test directory is in the audit table" (luisthremer/ALF#103): check_audit_table.problems() on small trees,
and one run on the real repository."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_audit_table as chk  # noqa: E402


def write(root, path, text=""):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


class AuditTable(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        write(self.root, "testsuite/A.tests/1-a.F90")
        write(self.root, "testsuite/A.tests/sub/main.F90")

    def tearDown(self):
        self.tmp.cleanup()

    def test_every_directory_named_passes(self):
        write(self.root, "testsuite/AUDIT.md", "| `A.tests/` | x |\n| `A.tests/sub/` | y |\n")
        self.assertEqual(chk.problems(self.root), [])

    def test_directory_missing_from_table_fails(self):
        write(self.root, "testsuite/AUDIT.md", "| `A.tests/` | x |\n")
        self.assertEqual(chk.problems(self.root), ["A.tests/sub/: test directory not in testsuite/AUDIT.md"])

    def test_row_of_removed_directory_fails(self):
        write(self.root, "testsuite/AUDIT.md", "| `A.tests/` | x |\n| `A.tests/sub/` | y |\n| `Gone.tests/` | z |\n")
        self.assertEqual(chk.problems(self.root), ["Gone.tests/: row in testsuite/AUDIT.md, but no such directory"])

    def test_build_tree_and_caches_ignored(self):
        write(self.root, "testsuite/tests/CMakeCache.txt")
        write(self.root, "testsuite/A.tests/__pycache__/x.pyc")
        write(self.root, "testsuite/AUDIT.md", "| `A.tests/` | x |\n| `A.tests/sub/` | y |\n")
        self.assertEqual(chk.problems(self.root), [])

    def test_real_repository(self):
        self.assertEqual(chk.problems(os.path.join(HERE, "..", "..")), [])


if __name__ == "__main__":
    unittest.main()
