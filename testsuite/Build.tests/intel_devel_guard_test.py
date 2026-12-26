#!/usr/bin/env python3
"""configure.sh refuses Devel (Development) together with GPU=intel (KNOWN_ISSUES MG16): the ifx run-time checks give wrong
results on the Intel Max 1550, without any message (SuperMUC-NG Phase 2, job 580863).

The compilers are faked and no Intel compiler is on PATH, so the test is the same on every machine.  Every faked compiler and
the `module` command write to a log: the refusal must come while the log is still empty.  The same Intel builds without Devel
must get past the refusal, to the missing compiler, and Devel must keep working for the other GPU targets."""
import os, re, subprocess, sys, tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
REFUSAL = re.compile(r"Error: GPU=intel does not allow Devel.*run-time checks.*wrong results.*580863")
NO_COMPILER = "Error: Compiler <ifx> not found"
INTEL = ("ifx", "ifort", "mpiifort", "mpiifx", "icx", "icpx")
FAILED = []


def configure(args):
    """(return code, stdout, stderr, log of the compiler and module calls, ALF_FLAGS_PROG) of `source configure.sh <args>`"""
    with tempfile.TemporaryDirectory() as d:
        log = os.path.join(d, "calls")
        flags = os.path.join(d, "flags")
        for fc in ("gfortran", "mpifort", "pgfortran", "amdflang", "gcc", "g++"):
            # writes a program that prints PASS, as the check programs of configure.sh do
            with open(os.path.join(d, fc), "w") as f:
                f.write('#!/bin/sh\necho "%s" >> "$CALLS"\nwhile [ $# -gt 0 ]; do [ "$1" = -o ] && o=$2; shift; done\n'
                        '[ -z "$o" ] || { printf "#!/bin/sh\\necho PASS\\n" > "$o"; chmod +x "$o"; }\n' % fc)
            os.chmod(os.path.join(d, fc), 0o755)
        path = [p for p in os.environ["PATH"].split(os.pathsep) if not any(os.path.exists(os.path.join(p, c)) for c in INTEL)]
        env = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_", "BASH_FUNC_"))}
        env.update(PATH=os.pathsep.join([d] + path), CALLS=log, FLAGS=flags)
        p = subprocess.run(["bash", "-c", 'module() { echo module >> "$CALLS"; }\n'
                            'source ./configure.sh "$@"; rc=$?; printf "%s" "$ALF_FLAGS_PROG" > "$FLAGS"; exit $rc', "bash"]
                           + args.split() + ["NO-INTERACTIVE"], cwd=ROOT, env=env, capture_output=True, text=True)
        calls = open(log).read().split() if os.path.exists(log) else []
        return p.returncode, p.stdout, p.stderr, calls, open(flags).read()


def check(name, ok, got):
    print("%-68s %s" % (name, "ok" if ok else "FAIL (%s)" % got))
    if not ok:
        FAILED.append(name)


# (a) refused in every spelling and word order, before any compiler or module, and the temporary directory is removed
for args in ("IntelLLVM noMPI GPU=intel Devel", "Devel GPU=intel IntelLLVM noMPI", "IntelLLVM noMPI GPU=intel DEVELOPMENT",
             "development IntelLLVM noMPI gpu=INTEL", "IntelX MPI DEBUG Devel HDF5 GPU=intel", "SuperMUCNG2 noMPI GPU=intel Devel",
             "PVC noMPI Development GPU=intel"):
    rc, out, err, calls, _ = configure(args)
    tmp = re.search(r"Temporary directory (\S+) created", out)
    lines = [l for l in err.splitlines() if l.strip()]
    ok = (rc == 1 and len(lines) == 1 and REFUSAL.search(lines[0]) is not None and not calls
          and tmp is not None and not os.path.exists(tmp.group(1)))
    check("refused: " + args, ok, "rc %d, calls %s, stderr %r" % (rc, calls, err[-200:]))

# (b) GPU=intel without Devel is not refused: it stops later, at the missing compiler
for args in ("IntelLLVM noMPI GPU=intel", "IntelLLVM noMPI DEBUG GPU=intel", "SuperMUCNG2 noMPI GPU=intel"):
    rc, out, err, calls, _ = configure(args)
    check("not refused, compiler missing: " + args, rc == 1 and NO_COMPILER in err and "Devel" not in err,
          "rc %d, stderr %r" % (rc, err[-200:]))

# (c) Devel with every other target: configures as before, with the development flags of the compiler
for args, flag in (("GNU noMPI Devel", "-fcheck=all"), ("GNU noMPI GPU=none Devel", "-fcheck=all"),
                   ("GNU noMPI GPU=host Devel", "-fcheck=all"), ("Development GPU=host GNU noMPI", "-fcheck=all"),
                   ("AMDFLANG noMPI GPU=amd Devel", "-DALF_GPU"), ("PGI noMPI GPU=nvidia Devel", "-C -g -traceback")):
    rc, out, err, calls, flags = configure(args)
    check("configures: " + args, rc == 0 and flag in flags and "Error" not in err,
          "rc %d, flags %r, stderr %r" % (rc, flags, err[-200:]))
rc, out, err, calls, flags = configure("GNU noMPI GPU=host")
check("without Devel no development flags: GNU noMPI GPU=host", rc == 0 and "-fcheck" not in flags, flags)
sys.exit(1 if FAILED else 0)
