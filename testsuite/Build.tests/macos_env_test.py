#!/usr/bin/env python3
"""configure.sh on macOS: the two environment rules of ticket #112.  The platform is faked with a `uname` on PATH, so the test is
the same on every machine.

TU98-1: with an MPI mode it exports FI_PROVIDER=tcp unless set.  Homebrew MPICH (4.x, 5.0.1) with the default libfabric provider
hangs in MPI_Finalize: a 6-line MPI_Init / MPI_Finalize program started with `mpiexec -np 2` never ends (MPICH 5.0.1 also without
-fopenmp); with FI_PROVIDER=tcp it ends.  Darwin + MPI / TEMPERING / PP -> tcp; a value already set is kept; Darwin + noMPI and
Linux + MPI -> not set.

MAC2: with -ffpe-trap in ALF_FLAGS_EXT and no ALF_MAC_BLAS it links the reference BLAS / LAPACK.  Every run of a -ffpe-trap build
stops with SIGILL inside Accelerate, and inside OpenBLAS 0.3.34 too (the vendor kernels raise FP exceptions themselves); the same
build with the reference BLAS runs (GNU 16, macOS arm64, 2026-12-08).  An explicit ALF_MAC_BLAS is kept."""
import os, subprocess, sys, tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FAILED = []


def configure(system, mode, var, **env_set):
    """value of the variable var after `source configure.sh GNU <mode>` on the faked platform system ("unset" if not set)"""
    with tempfile.TemporaryDirectory() as d:
        u = os.path.join(d, "uname")
        open(u, "w").write("#!/bin/sh\necho %s\n" % system)
        os.chmod(u, 0o755)
        # configure.sh links a test program against the chosen BLAS (check_libs): Accelerate exists only on a Mac, so the
        # compilers are faked too (they write a program that runs), and the test is the same on Linux (melmac, ticket #91)
        for fc in ("gfortran", "mpifort"):
            open(os.path.join(d, fc), "w").write('#!/bin/sh\nwhile [ $# -gt 0 ]; do [ "$1" = -o ] && o=$2; shift; done\n'
                                                 'printf "#!/bin/sh\\necho PASS\\n" > "$o"; chmod +x "$o"\n')
            os.chmod(os.path.join(d, fc), 0o755)
        env = {k: v for k, v in os.environ.items() if k not in ("FI_PROVIDER", "ALF_MAC_BLAS", "ALF_FLAGS_EXT")}
        env["PATH"] = d + os.pathsep + env["PATH"]
        env.update(env_set)
        p = subprocess.run(["bash", "-c", 'source ./configure.sh GNU %s NO-INTERACTIVE >/dev/null 2>&1; echo "${%s-unset}"' % (mode, var)],
                           cwd=ROOT, env=env, capture_output=True, text=True)
        return p.stdout.strip().splitlines()[-1] if p.stdout.strip() else "no output: " + p.stderr[-300:]


def check(name, got, ok):
    print("%-52s %s (%s)" % (name, "ok" if ok else "FAIL", got))
    if not ok:
        FAILED.append(name)


for mode in ("MPI", "TEMPERING", "PP"):
    v = configure("Darwin", mode, "FI_PROVIDER")
    check("TU98-1 Darwin %s: FI_PROVIDER=tcp" % mode, v, v == "tcp")
v = configure("Darwin", "MPI", "FI_PROVIDER", FI_PROVIDER="shm")
check("TU98-1 Darwin MPI, FI_PROVIDER=shm set: kept", v, v == "shm")
v = configure("Darwin", "noMPI", "FI_PROVIDER")
check("TU98-1 Darwin noMPI: not set", v, v == "unset")
v = configure("Linux", "MPI", "FI_PROVIDER")
check("TU98-1 Linux MPI: not set", v, v == "unset")

TRAP = "-O0 -g -ffpe-trap=invalid,zero,overflow"
v = configure("Darwin", "noMPI", "ALF_LIB", ALF_FLAGS_EXT=TRAP)
check("MAC2 Darwin -ffpe-trap: reference BLAS", v, "-lblas" in v and "Accelerate" not in v and "openblas" not in v)
v = configure("Darwin", "noMPI", "ALF_LIB", ALF_FLAGS_EXT="-O0 -g")
check("MAC2 Darwin without traps: Accelerate", v, "Accelerate" in v)
v = configure("Darwin", "noMPI", "ALF_LIB", ALF_FLAGS_EXT=TRAP, ALF_MAC_BLAS="accelerate")
check("MAC2 Darwin -ffpe-trap, ALF_MAC_BLAS=accelerate: kept", v, "Accelerate" in v)
v = configure("Linux", "noMPI", "ALF_LIB", ALF_FLAGS_EXT=TRAP)
check("MAC2 Linux -ffpe-trap: untouched (-llapack -lblas)", v, "-llapack -lblas" in v and "Accelerate" not in v)
sys.exit(1 if FAILED else 0)
