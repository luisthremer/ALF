#!/usr/bin/env python3
"""configure.sh on macOS with an MPI mode exports FI_PROVIDER=tcp unless it is set (KNOWN_ISSUES TU98-1, ticket #112).

Homebrew MPICH (4.x, 5.0.1) with the default libfabric provider hangs in MPI_Finalize: a 6-line MPI_Init / MPI_Finalize program
started with `mpiexec -np 2` never ends (MPICH 5.0.1 also without -fopenmp), with FI_PROVIDER=tcp it ends.  The platform is faked
with a `uname` on PATH, so the test is the same on every machine: Darwin + MPI / TEMPERING / PP -> tcp; a value already set is
kept; Darwin + noMPI and Linux + MPI -> not set."""
import os, subprocess, sys, tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FAILED = []


def fi_provider(system, mode, preset=None):
    with tempfile.TemporaryDirectory() as d:
        u = os.path.join(d, "uname")
        open(u, "w").write("#!/bin/sh\necho %s\n" % system)
        os.chmod(u, 0o755)
        env = {k: v for k, v in os.environ.items() if k != "FI_PROVIDER"}
        env["PATH"] = d + os.pathsep + env["PATH"]
        if preset:
            env["FI_PROVIDER"] = preset
        p = subprocess.run(["bash", "-c", 'source ./configure.sh GNU %s NO-INTERACTIVE >/dev/null 2>&1; echo "${FI_PROVIDER-unset}"' % mode],
                           cwd=ROOT, env=env, capture_output=True, text=True)
        return p.stdout.strip().splitlines()[-1] if p.stdout.strip() else "no output: " + p.stderr[-300:]


def check(name, got, want):
    print("%-44s %s (got %s, want %s)" % (name, "ok" if got == want else "FAIL", got, want))
    if got != want:
        FAILED.append(name)


for mode in ("MPI", "TEMPERING", "PP"):
    check("Darwin %s: FI_PROVIDER=tcp" % mode, fi_provider("Darwin", mode), "tcp")
check("Darwin MPI, FI_PROVIDER=shm set: kept", fi_provider("Darwin", "MPI", "shm"), "shm")
check("Darwin noMPI: not set", fi_provider("Darwin", "noMPI"), "unset")
check("Linux MPI: not set", fi_provider("Linux", "MPI"), "unset")
sys.exit(1 if FAILED else 0)
