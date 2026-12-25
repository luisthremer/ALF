"""A private copy of Prog/ in which a test builds models that the program list does not contain (stdlib only).

The copy keeps the time stamps and the built objects, so make compiles only what the added models change.  The libraries are not
copied: the compiler flags and libraries of configure.sh (ALF_FC, ALF_FLAGS_PROG, ALF_LIB) name them by their full path."""
import os, re, shutil, subprocess, sys

def copy_tree(root, work):
    """Copy <root>/Prog to <work>/Prog; returns the path of the new Prog."""
    if not os.environ.get("ALF_FC"):
        sys.exit("ALF_FC is not set: source configure.sh first")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    prog = os.path.join(work, "Prog")
    shutil.copytree(os.path.join(root, "Prog"), prog, symlinks=True, ignore=shutil.ignore_patterns("*.tmp"))
    os.symlink(os.path.join(root, "Libraries"), os.path.join(work, "Libraries"))
    return prog

def run(cmd, cwd, what):
    r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-6000:])
        sys.exit("FAIL: %s (exit %d): %s" % (what, r.returncode, " ".join(cmd)))
    return r.stdout

def make(prog, target, jobs=4):
    # a make that started this test must not pass its job server on
    os.environ.pop("MAKEFLAGS", None); os.environ.pop("MFLAGS", None)
    return run(["make", "-j%d" % jobs, target], prog, "make " + target)

def program_objects(prog):
    """Object files of the program without main.o, from the list make generated (as Exact.tests/CMakeLists.txt)."""
    text = open(os.path.join(prog, ".deps.mk")).read().split("\n\n")[0]
    return [o for o in re.findall(r"[A-Za-z0-9_./+-]+\.o", text) if o != "main.o"]
