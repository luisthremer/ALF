#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""configure.sh GPU=offload (M5.07): the offload flags of each compiler family and no trace of a vendor library.

The compilers are faked, so the test is the same on every machine; nothing is compiled. Checked: the flags of ifx, nvfortran,
amdflang and gfortran reach the compile and the link line; no vendor library, macro or C++ kernel library is on either; a
machine without a known offload compiler, Devel with ifx and amdflang with MPI are refused with a message.
With --dump FILE the exported variables of the other targets are written as JSON, to compare two versions of configure.sh.
"""
import json
import os
import re
import subprocess
import sys
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
VARS = ("ALF_FC", "ALF_GPU", "ALF_LIB", "ALF_LIB_ANA", "ALF_FLAGS_QRREF", "ALF_FLAGS_MODULES", "ALF_FLAGS_ANA",
        "ALF_FLAGS_PROG", "ALF_FLAGS_OPERATOR", "ALF_SYCL_FLAGS")
VENDOR = re.compile(r"ALF_LA_|cublas|cusolver|cudalib|-cuda\b|hipblas|hipsolver|rocblas|rocsolver|amdhip|mkl_sycl|-lsycl|-lalfsb|-qmkl")
FAILED = []


def configure(args, root=ROOT, extra=None):
    """(return code, stderr, exported variables) of `source configure.sh <args>` with faked compilers"""
    with tempfile.TemporaryDirectory() as d:
        for fc in ("gfortran", "mpifort", "pgfortran", "nvfortran", "ifx", "ifort", "mpiifort", "amdflang", "gcc", "g++", "hipcc"):
            # writes a program that prints PASS, as the check programs of configure.sh do
            with open(os.path.join(d, fc), "w") as f:
                f.write('#!/bin/sh\n[ "$1" = -v ] && echo OFFLOAD_TARGET_NAMES=amdgcn-amdhsa\n'
                        'while [ $# -gt 0 ]; do [ "$1" = -o ] && o=$2; shift; done\n'
                        '[ -z "$o" ] || { printf "#!/bin/sh\\necho PASS\\n" > "$o"; chmod +x "$o"; }\n')
            os.chmod(os.path.join(d, fc), 0o755)
        out = os.path.join(d, "vars")
        env = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_", "BASH_FUNC_"))}
        env.update(PATH=d + os.pathsep + os.environ["PATH"], OUT=out, MKLROOT="/mkl", **(extra or {}))
        p = subprocess.run(["bash", "-c", 'module() { :; }\nsource ./configure.sh "$@"; rc=$?\n'
                            'for v in %s; do printf "%%s=%%s\\n" "$v" "${!v-<unset>}"; done > "$OUT"; exit $rc'
                            % " ".join(VARS), "bash"] + args.split() + ["NO-INTERACTIVE"],
                           cwd=root, env=env, capture_output=True, text=True)
        with open(out) as f:
            values = dict(line.rstrip("\n").split("=", 1) for line in f)
        return p.returncode, p.stderr, {k: v.replace(root, "<ALF>") for k, v in values.items()}


def check(name, ok, got):
    print("%-62s %s" % (name, "ok" if ok else "FAIL (%s)" % (got,)))
    if not ok:
        FAILED.append(name)


def dump(path, root):
    out = {}
    for machine in ("GNU", "IntelLLVM", "PGI", "SuperMUCNG2", "Intel"):
        for mode in ("noMPI", "MPI", "Tempering"):
            for gpu in ("", "GPU=none", "GPU=host", "GPU=intel", "GPU=nvidia", "GPU=amd"):
                for more in ("", "DEBUG", "Devel", "STAB3"):
                    args = " ".join(x for x in (machine, mode, gpu, more) if x)
                    rc, _, values = configure(args, root)
                    out[args] = [rc, values]
    with open(path, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "--dump":
        dump(sys.argv[2], os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else ROOT)
        return
    for args, extra, compiler, flags in (
            ("IntelLLVM noMPI", {}, "ifx", "-fiopenmp -fopenmp-targets=spir64"),
            ("SuperMUCNG2 noMPI", {"ALF_INTEL_AOT": "pvc"}, "ifx", "-fiopenmp -fopenmp-targets=spir64_gen"),
            ("PGI noMPI", {"ALF_GPU_CC": "cc90"}, "pgfortran", "-mp=gpu -gpu=cc90"),
            ("AMDFLANG noMPI", {}, "amdflang", "--offload-arch=gfx90a"),
            ("GNU noMPI", {"ALF_AMD_ARCH": "gfx942"}, "gfortran", "-foffload=amdgcn-amdhsa -foffload-options=amdgcn-amdhsa=-march=gfx942")):
        rc, err, v = configure(args + " GPU=offload", extra=extra)
        lines = [v[k] for k in ("ALF_FLAGS_MODULES", "ALF_FLAGS_PROG", "ALF_FLAGS_ANA", "ALF_LIB", "ALF_LIB_ANA")]
        check(args + ": configures", rc == 0 and v["ALF_GPU"] == "offload" and v["ALF_FC"] == compiler, (rc, err[-200:], v["ALF_FC"]))
        check(args + ": offload flags on every line", all(flags in x for x in lines), lines)
        check(args + ": no vendor library or macro", not any(VENDOR.search(x) for x in lines), lines)
        check(args + ": no static link, no second -mp", not any(re.search(r"(^| )-(static|mp)( |$)", x) for x in lines), lines)
    for args, message in (("Intel noMPI GPU=offload", "GPU=offload requires MACHINE"),
                          ("IntelLLVM noMPI GPU=offload Devel", "does not allow Devel"),
                          ("AMDFLANG MPI GPU=offload", "AMDFLANG supports noMPI only")):
        rc, err, _ = configure(args)
        check("refused: " + args, rc != 0 and message in err, (rc, err[-200:]))
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
