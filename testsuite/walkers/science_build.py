#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Produce a B14 build receipt from an unbuilt checkout, including the CTest helpers."""
import argparse
import contextlib
import json
import os
import platform
import re
import shutil
import subprocess
from pathlib import Path

import m4_machine as machine
import science_run as runner
from science_plan import require

BUILDS = ("cpu", "mpi", "h5", "mh", "dev", "dh")


def pristine(base, git):
    # No --exclude-standard. Ignored stale objects and symlinks count too.
    others = git("ls-files", "--others")
    require(not others and not (base / "build").exists() and not (base / "testsuite/check").exists(),
            f"{base}: need an unbuilt checkout, untracked (including ignored): {others}")


def inventory(base):
    check = base / "testsuite/check"
    paths = [base / "Prog/ALF.out", check / "CTestTestfile.cmake"]
    paths.extend(p for p in check.glob("*.tests/*") if p.is_file() and
                 (p.name == "CTestTestfile.cmake" or os.access(p, os.X_OK)))
    return {str(p): runner.sha(p) for p in sorted(paths)}


COMPILER = "testsuite/check/compiler-version.txt"  # written by the shell that built, on an xpu-smi machine


def build_compiler(base, m):
    """The compiler of the build. On Phase 2 configure.sh loads the tool chain inside the build shell, so that shell
    records its compiler and this shell must have the same one loaded."""
    compiler = machine.compiler()
    if machine.query(m) == "xpu-smi":
        record = base / COMPILER
        require(record.is_file() and record.read_text().strip() == compiler,
                "this shell has another compiler than the build shell, or the build left no record")
    return compiler


def module_hdf5(fc):
    """HDF5 of a machine whose set-up loads it as a module: the library that configure.sh links (HDF5_LIBDIR), its two
    tools, its version, and the compiler it was built with, which must be the one of this build."""
    lib = os.environ.get("HDF5_LIBDIR", "")
    require(lib and Path(lib).is_dir(),
            "dh build refused: the set-up loaded no HDF5 module (HDF5_LIBDIR) and this machine takes no --hdf5")
    tools = {name: shutil.which(name) for name in ("h5fc", "h5dump")}
    for name, path in tools.items():
        require(path, f"dh build refused: the loaded HDF5 module has no {name} in the PATH")
    text = ""
    try:
        done = subprocess.run([tools["h5fc"], "-showconfig"], capture_output=True, text=True, timeout=30)
        text = done.stdout if done.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError):
        pass
    settings = Path(lib) / "libhdf5.settings"  # what -showconfig prints, next to the library itself
    if "Fortran Compiler:" not in text and settings.is_file():
        text = settings.read_text()
    version = re.search(r"HDF5 Version:[ \t]*(\S+)", text)
    compiler = re.search(r"Fortran Compiler:[ \t]*(\S*)", text)
    require(version and compiler,
            "dh build refused: no readable HDF5 configuration (h5fc -showconfig, libhdf5.settings)")
    require(fc in Path(compiler.group(1)).name,
            f"dh build refused: the HDF5 module names another Fortran compiler than {fc}: {compiler.group(1) or 'none'}")
    return dict(lib=lib, **tools, version=version.group(1), compiler=compiler.group(1))


def build_tools(base, m):
    """Compiler of a device build and, for the HDF5 build of a module machine, the HDF5 it links."""
    record = dict(compiler=build_compiler(base, m))
    if base.name == "dh" and machine.hdf5(m):
        record["hdf5"] = module_hdf5(machine.BUILD[machine.query(m)][2])
    return record


def receipt(base, commit, rtx, allocation=None):
    require(not rtx or base.name in ("dev", "dh"), "unexpected device build")
    git = runner.real_git(base)
    runner.check_tree(git, commit)
    short = git("log", "-1", "--format=%h")
    require(commit.startswith(short) and f'#define GIT_COMMIT_HASH "{short}"' in
            (base / "Prog/git.h").read_text().splitlines(), "wrong build commit")
    host = platform.node()
    device = {}
    if rtx:
        m = machine.current()
        if allocation is None:
            allocation = machine.allocation(m)
        machine.check(m, allocation)
        if m["access"] == "batch":
            host = allocation["node"]
        require(allocation["node"] == host, "wrong build host")
        device = dict(**build_tools(base, m), machine=m, allocation=allocation)
    return dict(commit=commit, host=host, rtx=rtx, files=inventory(base), **device)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=BUILDS)
    parser.add_argument("commit")
    parser.add_argument("--rtx", action="store_true")
    args = parser.parse_args()
    with contextlib.ExitStack() as resources:
        if args.rtx:
            from science_suite import device_lock
            m = machine.current()
            device_lock(resources, m)
        build(args)


def build(args):
    base = Path.cwd() / args.name
    target = base.parent / (args.name + "-build.json")
    require(not target.exists(), "build receipt exists")
    git = runner.real_git(base)
    runner.check_tree(git, args.commit)
    runner.merged(git, args.commit, runner.REQUIRED)
    pristine(base, git)
    device = args.name in ("dev", "dh")
    require(device or not args.rtx, "unexpected device build")
    conf, gpu, fc = machine.BUILD[machine.query()][:3] if args.rtx else ("GNU", "GPU=host", "gfortran")
    options = [conf, "MPI" if args.name in ("mpi", "mh") else "noMPI"]
    if device:
        options += ["DEBUG", gpu]
    if args.name in ("h5", "mh", "dh"):
        options.append("HDF5")
        if args.rtx and machine.hdf5():
            module_hdf5(fc)  # refuse before the build, not after it
        else:
            tool = base / "testsuite/compiler-version"
            subprocess.run([fc, "-o", tool, "config/get_compiler_version.F90"], cwd=base, timeout=40, check=True)
            version = subprocess.check_output([tool], timeout=10, text=True).rstrip("\n")
            h5 = Path(os.environ["ALF_HDF5_DIR"]) / version.translate(str.maketrans(" ,()", "____"))
            require(all(os.access(h5 / "bin" / name, os.X_OK) for name in ("h5fc", "h5dump")), "need installed HDF5")
    flags = "-DALF_MALA_TESTS=ON -DALF_EXACT_TESTS=ON" if args.name == "cpu" else ""
    # A missing HDF5 installation must never trigger the configure download.
    compiler = 'export ALF_FC=nvfortran && ' if fc == "nvfortran" else ''
    steps = ('source configure.sh "$@" <<<n && ' + compiler + 'make -j2 all && '
             f'cmake -S testsuite -B testsuite/check {flags} && cmake --build testsuite/check -j2')
    if args.rtx and machine.query() == "xpu-smi":
        steps += f' && {fc} --version >{COMPILER}'
    subprocess.run(["bash", "-c", steps, "_", *options], cwd=base, check=True, timeout=1800)
    with target.open("x") as stream:
        json.dump(receipt(base, args.commit, args.rtx), stream, sort_keys=True, indent=2)


if __name__ == "__main__":
    main()
