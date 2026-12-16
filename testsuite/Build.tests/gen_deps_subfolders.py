#!/usr/bin/env python3
"""gen_deps.py finds sources in sub-folders (ticket luisthremer/ALF#4).

A source named without a folder is looked up below the --search directory, so a file can move into a
sub-folder without changing the source list, the object names or the dependency rules.
"""
import os
import shutil
from pathlib import Path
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

    def test_same_name_in_two_folders_is_an_error(self):
        write(os.path.join(self.root, "c", "low_mod.F90"), "module low_mod\nend module low_mod\n")
        r = gen_deps(self.root, "--search", ".", "low_mod.F90", "top.F90")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("low_mod.F90", r.stderr)

    def test_model_object_builds_reader_and_parent_before_registered_source(self):
        name = "Hamiltonian_Hubbard_smod.F90"
        for folder in ("Hamiltonians", "../custom", "Hamiltonians/../../custom", str(Path(self.root) / "external")):
            with self.subTest(folder=folder), tempfile.TemporaryDirectory(dir=self.root) as work:
                prog = Path(work) / "Prog"
                prog.mkdir()
                for tool in ("Makefile", "gen_deps.py", "parse_ham.py", "parse_ham_mod.py"):
                    shutil.copy2(Path(GEN_DEPS).parent / tool, prog)
                # The bundled source with the same basename must not shadow the registered one.
                src = Path(folder) / name
                write(prog / "Hamiltonians" / name, "! bundled model\n")
                write(prog / src, "submodule (Hamiltonian_main) ham_Hubbard_smod\nend submodule\n")
                write(prog / "Hamiltonian_main_mod.F90", "module Hamiltonian_main\nend module\n")
                write(prog / "Hamiltonians.list", f"Hubbard {src}\n")
                obj = "../build/obj/prog/" + ("Hamiltonians/" if folder == "Hamiltonians" else "") + name[:-4] + ".o"
                r = subprocess.run(["make", "-n", "SRCS=Hamiltonian_main_mod.F90", "ALF_FC=gfortran", obj],
                                   cwd=prog, capture_output=True, text=True)
                self.assertEqual(r.returncode, 0, r.stderr)
                compile_model = f"-o {obj} {src}"
                for prerequisite in ("--create_read_write_par", "-o ../build/obj/prog/Hamiltonian_main_mod.o "):
                    self.assertIn(prerequisite, r.stdout)
                    self.assertIn(compile_model, r.stdout)
                    self.assertLess(r.stdout.index(prerequisite), r.stdout.index(compile_model))

    def test_flat_external_object_collision_is_an_error(self):
        for folder in ("first", "second"):
            write(os.path.join(self.root, folder, "model.F90"), "! model\n")
        r = gen_deps(os.path.join(self.root, "a"), "--objdir", "out", "../first/model.F90", "../second/model.F90")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("out/model.o", r.stderr)

    def test_missing_source_is_an_error(self):
        r = gen_deps(self.root, "--search", ".", "nowhere_mod.F90", "top.F90")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("nowhere_mod.F90", r.stderr)


if __name__ == "__main__":
    unittest.main()
