#!/usr/bin/env python3
"""Planted defects of ticket #44 (seam S3): each defect is one edit of Prog/observables/gpu_measure_mod.F90; the 53-gpu-obs
cases named with it must fail, and the clean file must pass them all.

Usage (in a GPU=host DEBUG build: `source configure.sh GNU noMPI GPU=host DEBUG`, `make all`, test tree in testsuite/tests):
    python3 testsuite/GPU.tests/planted_44.py [--only N,N,...] [--jobs 8]
The machine gate runs it after the ctest of a GPU=host DEBUG build (release_gate.py machine --debug, test gate-planted-44).
First the clean file: every case named below must pass, else the script stops (exit 2). Then for every defect: applies it,
rebuilds (make all, make 53-gpu-obs), runs its cases (ctest -V), prints the result and the largest relative disagreement
(tolerance 1e-12), restores the file. The file is restored even on error. A case counts as caught only if exactly one test ran
and it failed with its own check (a disagreement above the tolerance or a wrong plan), not by a timeout, a crash or a missing
test. Exit 1 if a defect is not caught.
"""
import argparse, os, re, shutil, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(ROOT, "Prog", "observables", "gpu_measure_mod.F90")
TESTS = os.path.join(ROOT, "testsuite", "tests")
X = " = dimer_poly_sun*1.001d0\n"
# number: (what, old text, new text, cases that must fail)
# 4, 9, 10 (the N_FL 2 dimer, its background and the SpinSUN N_FL guard) were caught by sp2f only and were removed with
# T44-3: Spin_Peierls refuses N_FL 2, so no supported model reaches that code; sp4 left 1 and 8, sp2f left 11 and 12
DEFECTS = {
    1: ("dimer N_SUN 4 x 1.001", "    case (6)\n       dimer_poly_sun", "       dimer_poly_sun" + X + "    case (6)\n       dimer_poly_sun", ["kondo4"]),
    2: ("dimer N_SUN 6 x 1.001", "    case (8)\n       dimer_poly_sun", "       dimer_poly_sun" + X + "    case (8)\n       dimer_poly_sun", ["kondo6"]),
    3: ("dimer N_SUN 8 x 1.001", "    end select\n  end function dimer_poly_sun",
        "       dimer_poly_sun" + X + "    end select\n  end function dimer_poly_sun", ["kondo8"]),
    5: ("cotunneling N_SUN 4 x 1.001", "    case (6)\n       cotun_poly_sun",
        "       cotun_poly_sun = cotun_poly_sun*1.001d0\n    case (6)\n       cotun_poly_sun", ["kondo4"]),
    6: ("cotunneling N_SUN 6 x 1.001", "    case (8)\n       cotun_poly_sun",
        "       cotun_poly_sun = cotun_poly_sun*1.001d0\n    case (8)\n       cotun_poly_sun", ["kondo6"]),
    7: ("cotunneling N_SUN 8 x 1.001", "    end select\n  end function cotun_poly_sun",
        "       cotun_poly_sun = cotun_poly_sun*1.001d0\n    end select\n  end function cotun_poly_sun", ["kondo8"]),
    8: ("dimer background N_FL 1 x 1.001", "       dimer0_any = zn*(0.5d0", "       dimer0_any = 1.001d0*zn*(0.5d0", ["kondo4"]),
    11: ("equal-time matrix: delta on the diagonal only", "if (c >= a .and. p(a) == p(c))", "if (c > a .and. p(a) == p(c))", ["kondo4"]),
    12: ("tau matrix entry G1(1,3)", "G1(1,3,f) = - G0T(j,i,f);", "G1(1,3,f) = - G0T(i,j,f);", ["kondo4"]),
    13: ("probe: accumulators not zeroed", "      call ham%Init_obs(get_Ltau())\n", "", ["spgarb"]),
    14: ("probe: bit-pattern comparison, no NaN check",
         "reads_g = any(sa%n /= sb%n) .or. any(sa%s /= sb%s) .or. any(sa%z /= sb%z) &\n"
         "         &  .or. any(nonfinite(sa%s)) .or. any(nonfinite(sb%s)) &\n"
         "         &  .or. any(nonfinite(real(sa%z, kind(0.d0)))) .or. any(nonfinite(aimag(sa%z))) &\n"
         "         &  .or. any(nonfinite(real(sb%z, kind(0.d0)))) .or. any(nonfinite(aimag(sb%z)))",
         "reads_g = any(sa%n /= sb%n) .or. any(transfer(sa%s, 0_8, size(sa%s)) /= transfer(sb%s, 0_8, size(sb%s))) .or. &\n"
         "         &    any(transfer(sa%z, 0_8, 2*size(sa%z)) /= transfer(sb%z, 0_8, 2*size(sb%z)))", ["spnan"]),
}


JOBS = 8


def build(log):
    for cmd, cwd in ((["make", "-j%d" % JOBS, "all"], ROOT), (["make", "-j%d" % JOBS, "53-gpu-obs"], TESTS)):
        if subprocess.run(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT).returncode != 0:
            return False
    return True


def run(case):
    """'pass', 'caught' (failed by its own check) or 'invalid' (no test, more than one, timeout, crash), and a detail."""
    p = subprocess.run(["ctest", "-V", "-R", "^gpu-obs-%s$" % case], cwd=TESTS, capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    out = p.stdout + p.stderr
    m = re.findall(r"largest relative disagreement\s+([0-9.EeDd+-]+)", out)
    why = re.findall(r"(device variant of measure inactive[^\n]*|plan must go to the host[^\n]*|device variant of measure \(time displaced\)[^\n]*)", out)
    detail = m[-1] if m else (why[0].strip() if why else "-")
    if not re.search(r"tests? (passed|failed) out of 1\b", out) or re.search(r"\*\*\*(Timeout|Exception)|SEGFAULT|Child aborted", out):
        return "invalid", detail
    if "100% tests passed" in out:
        return "pass", detail
    if "***Failed" in out and (why or (m and float(m[-1].replace("D", "E").replace("d", "e")) > 1e-12)):
        return "caught", detail
    return "invalid", detail


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None)
    ap.add_argument("--jobs", type=int, default=8, help="make -j")
    a = ap.parse_args()
    global JOBS
    JOBS = a.jobs
    only = [int(x) for x in a.only.split(",")] if a.only else sorted(DEFECTS)
    clean = open(SRC).read()
    bad = 0
    log = open(os.path.join(TESTS, "planted_44.log"), "w")
    try:
        if not build(log):
            print("clean build failed (see %s)" % log.name); return 2
        for c in sorted({c for n in only for c in DEFECTS[n][3]}):
            r, val = run(c)
            print("   %-48s %-8s %s (clean file)" % ("clean", c, r))
            if r != "pass":
                print("the clean file must pass every case: stopped"); return 2
        for n in only:
            what, old, new, cases = DEFECTS[n]
            if clean.count(old) != 1:
                print("%2d %-48s patch does not apply" % (n, what)); bad += 1; continue
            open(SRC, "w").write(clean.replace(old, new))
            if not build(log):
                print("%2d %-48s build failed (see %s)" % (n, what, log.name)); bad += 1; continue
            for c in cases:
                r, val = run(c)
                print("%2d %-48s %-8s %s (largest relative disagreement / reason: %s)" % (n, what, c, r, val))
                if r != "caught":
                    bad += 1
    finally:
        open(SRC, "w").write(clean)
        build(log)
    print("all planted defects caught" if bad == 0 else "%d defect(s) not caught" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
