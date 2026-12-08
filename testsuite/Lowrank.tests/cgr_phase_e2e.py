#!/usr/bin/env python3
"""CGR determinant phase from the tracked det(U) against the LU (cgr1_mod, slot cgr_phase), whole ALF runs on fixed seeds.

Each case runs with cgr_phase = "tracked" (det(U)), "lu" (experimental, allow_experimental) in the acceleration file and, in a debug build (--debug-build), mode 2 (both, compared
at every CGR: cgr_phase_check in the debug namelist), so the checks do not depend on the default of the build:
  mode 2: stdout has "CGR phase check (cgr_phase_check): CGR calls compared N, max ... X" on every rank with N > 0 and
          X < 1e-8 (the run stops above), and every output file is byte-identical to mode 0 (the tracked phase is used);
  mode 0 against 1: confout byte-identical (same Markov chain), every other output number equal to TOL (the two phases
          differ at rounding level).
Negative controls: cgr_fault = det (debug namelist; sign of the tracked phase flipped) in mode 2 must stop the run; cgr_phase = "7" must
be refused.  --no-tracked (STAB1/STAB2 builds, whose CGR keeps its own LU): mode 2 must report 0 comparisons, faults are
not checked.

Usage: cgr_phase_e2e.py --exe ALF.out --start Start/ --work DIR [--build serial|mpi|tempering|parallel_params]
                        [--mpiexec "mpirun ..."] [--no-tracked] [--debug-build]
"""
import argparse, filecmp, glob, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compare_schemes import make_text, prepare, with_scheme, numbers, h5_text, ACCEL_MARK  # noqa: E402

TOL = 1.0e-10
TOL_DEV = 1.0e-13   # mode 2 against mode 0 on a device backend: two runs of the same binary differ at rounding level
CHECK = re.compile(r"CGR phase check \(cgr_phase_check\): CGR calls compared (\d+), max \|phase\(tracked\) - phase\(LU\)\| +(\S+)")
SKIP = {"info", "info_git", "parameters", "seeds", "stdout", "debug", "accel"}
BASE = {"L1": 4, "L2": 4, "Beta": 2.0, "Nsweep": 4, "NBin": 1, "Ltau": 1,
        "N_Tempering_frequency": 2, "N_exchange_steps": 1, "Tempering_calc_det": False}
# tempering builds: one exchange step without det moves the states between ranks (UDV_State Sendrecv, Exchange_Step)
CASES = [  # complex phases (flux, N_FL = 1), real sign problem with delayed updates, non-diagonal operators
    ("su2-flux", dict(BASE, Mz=False, N_Phi=1)),
    ("mz-chem-delayed", dict(BASE, Ham_chem=0.3, scheme=("delayed", 4))),
    ("kondo", dict(BASE, Model="Kondo", Lattice_type="Bilayer_square", Ham_Uf=1.0)),
]


def with_cgr_phase(text, value):
    """Parameter text that names an acceleration file with cgr_phase = value (added to the settings of with_scheme, if any);
    prepare() writes it. The experimental source lu needs allow_experimental."""
    extra = 'cgr_phase = "%s"' % value + ("; allow_experimental = .true." if value == "lu" else "")
    m = ACCEL_MARK.search(text)
    if m:
        return text[:m.end(1)] + "; " + extra + text[m.end(1):]
    line = 'Accel_file = "accel"'
    new, n = re.subn(r"(?im)^\s*Accel_file\s*=.*$", line, text)
    if n == 0:
        new, n = re.subn(r"(?im)^(\s*&VAR_QMC\b.*)$", lambda m: "%s\n%s" % (m.group(1), line), text)
    assert n == 1, "no &VAR_QMC in the parameter template"
    return "! accel: %s\n%s" % (extra, new)


def run(exe, d, env, a, stops=False):
    """exit code of the run in d; its output in d/stdout.  stops: the run is expected to stop (MPI_Abort); under mpiexec every process
    then writes to its own file stdout.<pid> (appended to stdout afterwards): MPI_Abort can end the launcher's output forwarding before
    it passes on the stop message the rank flushed, so the message went missing from stdout under load (KNOWN_ISSUES T19-2, CT3, BT2:
    2 of 200 two-rank runs of invalid-mode lost every message under 10 parallel runs, MPICH 5.0.1 macOS; 0 of 400 with own files)."""
    ranks = 2 if a.build != "serial" else 1
    own = stops and bool(a.mpiexec)
    prog = ["sh", "-c", 'exec "$0" > "stdout.$$" 2>&1', exe] if own else [exe]
    cmd = (a.mpiexec.split() + ["-np", str(ranks)] if a.mpiexec else []) + prog
    e = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_CGR_", "ALF_GPU_"))}
    e.update(env, OMP_NUM_THREADS="1")
    with open(os.path.join(d, "stdout"), "w") as out:
        rc = subprocess.call(cmd, cwd=d, env=e, stdout=out, stderr=subprocess.STDOUT)
    if own:
        with open(os.path.join(d, "stdout"), "a") as out:
            for f in sorted(glob.glob(os.path.join(d, "stdout.*"))):
                out.write("---- %s\n" % os.path.basename(f) + open(f, errors="replace").read())
                os.remove(f)
    return rc


def tail(d, n=20):
    """the last n lines of the run's stdout (printed with a failure: the output of a flaky failure is kept in the ctest log)"""
    lines = open(os.path.join(d, "stdout"), errors="replace").read().splitlines()[-n:]
    return "\n".join("    | " + s for s in lines)


def outputs(d):
    res = []
    for root, _, names in os.walk(d):
        res += [os.path.relpath(os.path.join(root, n), d) for n in names if n not in SKIP]
    return sorted(res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--start", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--build", default="serial")
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--no-tracked", action="store_true")
    ap.add_argument("--debug-build", action="store_true", help="debug build (configure.sh DEBUG): mode 2 and the fault control")
    ap.add_argument("--test-models", action="store_true")  # passed by CMake with the lowrank options; unused
    a = ap.parse_args()
    template = open(os.path.join(a.start, "parameters")).read()
    seeds = os.path.join(a.start, "seeds")
    nrep = 2 if a.build in ("tempering", "parallel_params") else 1
    bad = []

    def fresh(label, pars, mode_env, stops=False):
        d = os.path.join(a.work, label)
        pars = dict(pars)
        scheme = pars.pop("scheme", None)
        text, missing = make_text(template, pars)
        if missing:
            sys.exit("cannot set %s" % missing)
        if scheme:
            text = with_scheme(text, *scheme)
        env = dict(mode_env)
        mode = env.pop("cgr_phase", "0")                 # 0 tracked, 1 lu, 2 tracked + debug comparison, other: invalid value
        text = with_cgr_phase(text, {"0": "tracked", "1": "lu", "2": "tracked"}.get(mode, mode))
        prepare(d, [text] * nrep, seeds, 1, a.build)
        debug = []
        if mode == "2" or "cgr_fault" in env:      # the debug namelist (ticket #17)
            if mode == "2":
                debug.append("cgr_phase_check = .true.")
            if "cgr_fault" in env:
                debug.append('cgr_fault = "%s"' % env.pop("cgr_fault"))
            for root, _, names in os.walk(d):
                if "parameters" in names:
                    p = os.path.join(root, "parameters")
                    t, n = re.subn(r'(?mi)^(\s*Debug_file\s*=\s*)""', r'\g<1>"debug"', open(p).read())
                    if n != 1:
                        sys.exit("no Debug_file in %s" % p)
                    open(p, "w").write(t)
                    open(os.path.join(root, "debug"), "w").write("&DEBUG\n" + "\n".join(debug) + "\n/\n")
        return d, run(a.exe, d, env, a, stops)

    for name, pars in CASES:
        dirs = {}
        modes = ("0", "1", "2") if a.debug_build else ("0", "1")
        for m in modes:
            dirs[m], rc = fresh("%s/mode%s" % (name, m), pars, {"cgr_phase": m})
            if rc:
                bad.append("%s mode %s: exit %d\n%s" % (name, m, rc, tail(dirs[m])))
        if any(b.startswith(name + " ") for b in bad):
            continue
        found = CHECK.findall(open(os.path.join(dirs["2"], "stdout"), errors="replace").read()) if a.debug_build else []
        ranks = 2 if a.build != "serial" else 1
        if a.debug_build and len(found) != ranks:
            bad.append("%s: %d check lines, expected %d" % (name, len(found), ranks))
        for n, x in found:
            ok = int(n) == 0 if a.no_tracked else (int(n) > 0 and float(x) < 1e-8)
            if not ok:
                bad.append("%s: check line compared %s, max %s" % (name, n, x))
        print("%-16s mode 2: %s" % (name, ", ".join("%s CGRs max %s" % f for f in found)))
        info0 = os.path.join(dirs["0"], "info")                 # missing in tempering builds (Temp_<n>/info): no GPU path there
        m_dev = re.search(r"GPU build: backend (\w+)", open(info0, errors="replace").read()) if os.path.exists(info0) else None
        dev = bool(m_dev) and m_dev.group(1) != "HOST"
        f0 = outputs(dirs["0"])
        if any(f0 != outputs(dirs[m]) for m in modes):
            bad.append("%s: output file lists differ" % name)
            continue
        worst = 0.0
        for f in f0:
            p0, p1 = (os.path.join(dirs[m], f) for m in ("0", "1"))
            p2 = os.path.join(dirs["2"], f) if a.debug_build else p0
            # HDF5 files carry metadata (times): compare their contents (h5dump, as compare_schemes.py does)
            same = (lambda x, y: h5_text(x) == h5_text(y)) if f.endswith(".h5") else \
                   (lambda x, y: filecmp.cmp(x, y, shallow=False))
            if not same(p0, p2):
                # byte for byte on the CPU and GPU=host; on a device backend (CUDA, ONEMKL, HIP) re-runs are not bitwise
                # (device reductions), so there confout byte-identical and the other numbers to TOL_DEV
                n0, n2 = numbers(p0), numbers(p2)
                dev_ok = dev and not os.path.basename(f).startswith("confout") and not f.endswith(".h5") and len(n0) == len(n2) \
                    and max([abs(x - y)/max(1.0, abs(y)) for x, y in zip(n2, n0)] + [0.0]) <= TOL_DEV
                if not dev_ok:
                    bad.append("%s: %s mode 2 differs from mode 0" % (name, f))
            if same(p0, p1):
                continue
            if os.path.basename(f).startswith("confout"):
                bad.append("%s: %s differs between tracked and LU" % (name, f))
                continue
            v0, v1 = numbers(p0), numbers(p1)
            if len(v0) != len(v1):
                bad.append("%s: %s layout differs" % (name, f))
                continue
            d = max([abs(x - y) / max(1.0, abs(x), abs(y)) for x, y in zip(v0, v1)] + [0.0])
            worst = max(worst, d)
            if not d <= TOL:
                bad.append("%s: %s tracked vs LU differs by %.3g" % (name, f, d))
        print("%-16s tracked vs LU: max scaled difference %.3g" % (name, worst))

    if not a.no_tracked:
        for label, env, msg in (("fault-det", {"cgr_phase": "2", "cgr_fault": "det"}, "tracked det phase differs"),
                                ("invalid-mode", {"cgr_phase": "7"}, 'cgr_phase = "7" is not a variant')):
            if label == "fault-det" and not a.debug_build:
                continue
            d, rc = fresh(label, CASES[0][1], env, stops=True)
            out = open(os.path.join(d, "stdout"), errors="replace").read()
            ok = rc != 0 and msg in out
            # Terminate_on_error must not return: a process that goes on after its MPI_Abort reaches a second stop (MPICH 5.0.1
            # returned from MPI_Abort, #112); "---- stdout.<pid>" separates the processes (own files under mpiexec)
            twice = [p for p in out.split("\n---- ") if p.count("Terminating program") > 1]
            print("%-16s exit %d: %s" % (label, rc, ("stopped as expected" if ok else "NOT stopped") +
                                         (", but a process went on after its stop" if twice else "")))
            if not ok or twice:
                bad.append("%s%s\n%s" % (label, " (a process went on after its stop)" if twice else "", tail(d, 40)))
    for b in bad:
        print("FAIL:", b)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
