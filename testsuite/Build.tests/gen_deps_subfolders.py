#!/usr/bin/env python3
"""gen_deps.py finds sources in sub-folders (ticket luisthremer/ALF#4).

A source named without a folder is looked up below the --search directory, so a file can move into a
sub-folder without changing the source list, the object names or the dependency rules.
"""
import os
import subprocess
import sys
import tempfile
import unittest

GEN_DEPS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Prog", "gen_deps.py")


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def gen_deps(cwd, *args):
    return subprocess.run([sys.executable, GEN_DEPS, *args], cwd=cwd, capture_output=True, text=True)


class GenDepsSubfolders(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        write(os.path.join(self.root, "a", "b", "low_mod.F90"), "module low_mod\nend module low_mod\n")
        write(os.path.join(self.root, "top.F90"), "program top\n  use low_mod, only: x\nend program top\n")

    def tearDown(self):
        self.tmp.cleanup()

    def test_source_two_folders_down_keeps_flat_object_names(self):
        r = gen_deps(self.root, "--search", ".", "low_mod.F90", "top.F90")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(r.stdout, "OBJS = low_mod.o \\\n\ttop.o\n\nMODS = low_mod.mod\n\ntop.o: low_mod.o\n")

    def test_separate_module_procedures_declare_no_module(self):
        write(os.path.join(self.root, "a", "sub.F90"), "submodule (low_mod) sub\ncontains\n"
              "  module subroutine s()\n  end subroutine s\n  Module Pure Logical Function f()\n"
              "  end function f\nend submodule sub\n")
        r = gen_deps(self.root, "--search", ".", "low_mod.F90", "sub.F90")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("MODS = low_mod.mod\n", r.stdout)

    def test_same_name_in_two_folders_is_an_error(self):
        write(os.path.join(self.root, "c", "low_mod.F90"), "module low_mod\nend module low_mod\n")
        r = gen_deps(self.root, "--search", ".", "low_mod.F90", "top.F90")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("low_mod.F90", r.stderr)

    def test_missing_source_is_an_error(self):
        r = gen_deps(self.root, "--search", ".", "nowhere_mod.F90", "top.F90")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("nowhere_mod.F90", r.stderr)


if __name__ == "__main__":
    unittest.main()
