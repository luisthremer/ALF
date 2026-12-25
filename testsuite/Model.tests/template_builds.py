#!/usr/bin/env python3
"""The model template builds when a user follows its header (luisthremer/ALF#463).

The header of Prog/Hamiltonians/Hamiltonian_##NAME##_smod.F90 says: copy the file, replace every ##NAME## by the name of the model,
add the name to Prog/Hamiltonians.list.  This test does exactly that in a private copy of Prog/, for two models:
  Template_Check  the template as it is;
  Template_Empty  the same without any parameter in the parameter blocks (a model may have none).
make then runs the parameter generator and compiles both.  Nothing else is edited, so no marker of the template may be left either.
usage: template_builds.py <ALF root> <work dir>     (in the shell of configure.sh: ALF_FC, ALF_FLAGS_PROG)
"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model_tree import copy_tree, make

def main():
    root, work = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    prog = copy_tree(root, work)
    template = open(os.path.join(prog, "Hamiltonians", "Hamiltonian_##NAME##_smod.F90")).read()
    names = ["Template_Check", "Template_Empty"]
    for name in names:
        text = template.replace("##NAME##", name)
        if name == "Template_Empty":
            text = re.sub(r"(#PARAMETERS START#[^\n]*\n).*?([^\n]*#PARAMETERS END#)", r"\1\2", text, flags=re.S)
        left = [l for l in text.splitlines() if "##" in l and not l.lstrip().startswith("!")
                or "#PARAMETERS START#" in l and "##" in l]
        if left:
            sys.exit("FAIL: marker left after replacing ##NAME##: " + left[0].strip())
        open(os.path.join(prog, "Hamiltonians", "Hamiltonian_%s_smod.F90" % name), "w").write(text)
    with open(os.path.join(prog, "Hamiltonians.list"), "a") as f:
        f.write("".join(n + "\n" for n in names))
    for name in names:
        make(prog, "Hamiltonians/Hamiltonian_%s_smod.o" % name)
        print("PASS: %s generated and compiled" % name)

main()
