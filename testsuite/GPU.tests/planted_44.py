#!/usr/bin/env python3
"""Planted defects of ticket #44 (seam S3): each defect is one edit of Prog/observables/gpu_measure_mod.F90; the 53-gpu-obs
cases named with it must fail, and the clean file must pass them all.

Usage (in a GPU=host DEBUG build: `source configure.sh GNU noMPI GPU=host DEBUG`, `make all`, test tree in testsuite/tests):
    python3 testsuite/GPU.tests/planted_44.py [--only N,N,...]
For every defect: applies it, rebuilds (make all, make 53-gpu-obs), runs its cases (ctest -V), prints the result and the largest
relative disagreement (tolerance 1e-12), restores the file. The file is restored even on error. Exit 1 if a defect is not caught.
"""
import argparse, os, re, shutil, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(ROOT, "Prog", "observables", "gpu_measure_mod.F90")
TESTS = os.path.join(ROOT, "testsuite", "tests")
X = " = dimer_poly_sun*1.001d0\n"
# number: (what, old text, new text, cases that must fail)
DEFECTS = {
    1: ("dimer N_SUN 4 x 1.001", "    case (6)\n       dimer_poly_sun", "       dimer_poly_sun" + X + "    case (6)\n       dimer_poly_sun", ["kondo4", "sp4"]),
    2: ("dimer N_SUN 6 x 1.001", "    case (8)\n       dimer_poly_sun", "       dimer_poly_sun" + X + "    case (8)\n       dimer_poly_sun", ["kondo6"]),
    3: ("dimer N_SUN 8 x 1.001", "    end select\n  end function dimer_poly_sun",
        "       dimer_poly_sun" + X + "    end select\n  end function dimer_poly_sun", ["kondo8"]),
    4: ("dimer N_FL 2 x 1.001", "  end function dimer_poly_fl2", "    dimer_poly_fl2 = dimer_poly_fl2*1.001d0\n  end function dimer_poly_fl2", ["sp2f"]),
    5: ("cotunneling N_SUN 4 x 1.001", "    case (6)\n       cotun_poly_sun",
        "       cotun_poly_sun = cotun_poly_sun*1.001d0\n    case (6)\n       cotun_poly_sun", ["kondo4"]),
    6: ("cotunneling N_SUN 6 x 1.001", "    case (8)\n       cotun_poly_sun",
        "       cotun_poly_sun = cotun_poly_sun*1.001d0\n    case (8)\n       cotun_poly_sun", ["kondo6"]),
    7: ("cotunneling N_SUN 8 x 1.001", "    end select\n  end function cotun_poly_sun",
        "       cotun_poly_sun = cotun_poly_sun*1.001d0\n    end select\n  end function cotun_poly_sun", ["kondo8"]),
    8: ("dimer background N_FL 1 x 1.001", "       dimer0_any = zn*(0.5d0", "       dimer0_any = 1.001d0*zn*(0.5d0", ["kondo4", "sp4"]),
    9: ("dimer background N_FL 2 x 1.001", "       dimer0_any = (0.5d0 - Gm(i,i,1))", "       dimer0_any = 1.001d0*(0.5d0 - Gm(i,i,1))", ["sp2f"]),
    10: ("SpinSUN N_FL guard removed", "      if (s%sub == OBS_SPINSUN .and. nfl /= 1) return", "      !", ["sp2f"]),
    11: ("equal-time matrix: delta on the diagonal only", "if (c >= a .and. p(a) == p(c))", "if (c > a .and. p(a) == p(c))", ["kondo4", "sp2f"]),
    12: ("tau matrix entry G1(1,3)", "G1(1,3,f) = - G0T(j,i,f);", "G1(1,3,f) = - G0T(i,j,f);", ["kondo4", "sp2f"]),
    13: ("probe: accumulators not zeroed", "      call ham%Init_obs(get_Ltau())\n", "", ["spgarb"]),
    14: ("probe: bit-pattern comparison (NaN equal to itself)",
         "reads_g = any(sa%n /= sb%n) .or. any(sa%s /= sb%s) .or. any(sa%z /= sb%z)",
         "reads_g = any(sa%n /= sb%n) .or. any(transfer(sa%s, 0_8, size(sa%s)) /= transfer(sb%s, 0_8, size(sb%s))) .or. &\n"
         "         &    any(transfer(sa%z, 0_8, 2*size(sa%z)) /= transfer(sb%z, 0_8, 2*size(sb%z)))", ["spnan"]),
}


def build(log):
    for cmd, cwd in ((["make", "-j8", "all"], ROOT), (["make", "-j8", "53-gpu-obs"], TESTS)):
        if subprocess.run(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT).returncode != 0:
            return False
    return True


def run(case):
    p = subprocess.run(["ctest", "-V", "-R", "^gpu-obs-%s$" % case], cwd=TESTS, capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    ok = "tests passed" in p.stdout and "100% tests passed" in p.stdout
    m = re.findall(r"largest relative disagreement\s+([0-9.EeDd+-]+)", p.stdout)
    why = re.findall(r"(device variant of measure inactive[^\n]*|plan must go to the host[^\n]*|FAILED[^\n]*)", p.stdout)
    return ok, (m[-1] if m else (why[0].strip() if why else "-"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default=None)
    a = ap.parse_args()
    only = [int(x) for x in a.only.split(",")] if a.only else sorted(DEFECTS)
    clean = open(SRC).read()
    bad = 0
    log = open(os.path.join(TESTS, "planted_44.log"), "w")
    try:
        for n in only:
            what, old, new, cases = DEFECTS[n]
            if clean.count(old) != 1:
                print("%2d %-48s patch does not apply" % (n, what)); bad += 1; continue
            open(SRC, "w").write(clean.replace(old, new))
            if not build(log):
                print("%2d %-48s build failed (see %s)" % (n, what, log.name)); bad += 1; continue
            for c in cases:
                ok, val = run(c)
                print("%2d %-48s %-8s %s (largest relative disagreement / reason: %s)" % (n, what, c, "PASSED" if ok else "caught", val))
                if ok:
                    bad += 1
    finally:
        open(SRC, "w").write(clean)
        build(log)
    print("all planted defects caught" if bad == 0 else "%d defect(s) not caught" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
