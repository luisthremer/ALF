#!/usr/bin/env python3
"""Builds ALF.out with the test models of models/ and the program bond-phonon-config, in a private copy of Prog/ (the
program list and the sources of the repository stay as they are).  Fixture of the tests exact-bond-phonon-*.
usage: build_models.py <ALF root> <work dir>     (in the shell of configure.sh: ALF_FC, ALF_FLAGS_PROG, ALF_LIB)
Result: <work dir>/Prog/ALF.out and <work dir>/Prog/bond-phonon-config
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from model_tree import copy_tree, make, program_objects, run

def main():
    root, work = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    prog = copy_tree(root, work)
    run([os.path.join(HERE, "add_models.sh"), work], work, "add_models.sh")
    make(prog, "ALF.out")
    # Compile and link as Prog/Makefile does for ALF.out: ALF_FLAGS_PROG are compile flags only.  On the link line the "-static" of the Intel
    # builds would ask for a static MKL, which an installation need not have (the CI image has none).
    fc = os.environ["ALF_FC"].split()
    run(fc + ["-c"] + os.environ["ALF_FLAGS_PROG"].split() + ["-I.", "-o", "bond-phonon-config.o",
        os.path.join(HERE, "bond-phonon-config.F90")], prog, "compile bond-phonon-config")
    run(fc + ["-o", "bond-phonon-config", "bond-phonon-config.o"] + program_objects(prog) + os.environ["ALF_LIB"].split(),
        prog, "link bond-phonon-config")
    print("PASS: ALF.out with the test models")

main()
