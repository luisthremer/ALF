#!/usr/bin/env python3
"""Gate of task T12 (several walkers per process): N walkers in one process run the same chains as N
separate runs with the same seeds, chain by chain.

For each scenario of testsuite/test_branch_parameters.json named below (2 bins), with C = 4 chains:
  W   one noMPI process, N_walkers = 4, full seeds file                -> confout_0..3
  S_c one noMPI process per chain c, seeds file = line C - c only      -> confout_0 == W confout_c
  M   (with --mpi-exe) 4 MPI ranks, N_walkers = 1                      -> confout_c == W confout_c
  M2  (with --mpi-exe) 2 MPI ranks, N_walkers = 2                      -> confout_c == W confout_c
  R   restart: 1 bin, confout -> confin, 1 more bin, with N_walkers = 4 and per chain -> same confout_c
  G_g walker groups (ticket #31): N_walkers = 4, walker_group_size = g (2, 4) in the acceleration file
                                                                       -> confout_c == W confout_c
confout_c holds the field configuration and the random number generator state, so "byte-identical" means
the chain is the same. Acceptance in info (W against M) is gated at 1e-13 relative: MPI averages the
per-rank ratios, the walkers form one ratio of sums. Observable bins (W against M) agree only within
roundoff (different summation order); the largest relative difference is reported, not gated.
Control: W confout_1 must differ from S_0 (the comparison sees which chain is which).
G_g against W (the same chains advanced as independent walkers, group size 1): every step takes the group and
interleaves the walkers slice by slice, so the decisions, fields and generator states must be the same (confout
byte-identical), the acceptance in info equal at 1e-13; the observable bins differ only in the order in which the
walkers' measurements are summed: gated at 1e-10 relative, the largest difference is reported.
One slot call per group (luisthremer/ALF#327): the info file of G_g says whether the wrap step (hopping and local
updates of a slice) hands the group to the slots in one call or loops over the walkers, and counts the slices done in
one call. Gated: the scenarios of ONE_CALL (Hubbard vertices, diagonal with a discrete field, plain vertex loop) say
"one slot call per group" and count > 0, with the count of G_2 (two groups) twice that of G_4 (one group); every other
scenario says "loop over the walkers" and counts 0. So the confout comparison of G_g against W is, for ONE_CALL, the
comparison of the grouped calls against the single-walker code, and a scenario cannot change sides unnoticed.

With --refused-build (GPU=intel and GPU=amd builds, whose backend declares the limit `walkers`) only W runs and must
stop with REFUSED in its output: the device state per walker is not checked on these backends (T12 B1, ticket #30).

usage: walker_gate.py <repo> <noMPI ALF.out> <workdir> [--mpi-exe ALF.out --mpiexec "mpirun --oversubscribe"] [--gpu-build]
                      [--refused-build]
"""
import argparse, filecmp, os, re, shutil, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../Lowrank.tests"))
from compare_schemes import make_text, prepare, execute, restart_files, set_parameter, with_scheme, ACCEL_MARK  # noqa: E402
import json  # noqa: E402

SCENARIOS = ["Hubbard_N_Leg_Ladder", "Hubbard_PAM_1", "Kondo", "LRC", "tV", "Z2_Matter", "Spin_Peierls",
             "Hubbard_Global_moves", "Hubbard_Bilayer"]
C = 4
# wrap step of a walker group in one slot call per group; the others keep the loop: Kondo, tV (vertices not diagonal),
# LRC, Spin_Peierls (continuous fields), Z2_Matter, Hubbard_Global_moves (global tau moves), Hubbard_Bilayer (run here
# with the low-rank scheme submatrix, a variant for one walker)
ONE_CALL = ["Hubbard_N_Leg_Ladder", "Hubbard_PAM_1"]
GROUP_LINE = "Walker groups, wrap and local update: "
GROUP_COUNT = "Walker groups, slices done in one slot call per group: "
REFUSED = "N_walkers > 1 is not supported (yet) in GPU=amd/intel builds"


def with_walkers(text, n):
    # the Start template lists N_walkers = 1 itself (P2.12): drop it, or the later line wins and the gate runs one walker
    text = re.sub(r"(?im)^[ \t]*N_walkers[ \t]*=.*\n", "", text)
    return text.replace("&VAR_QMC", "&VAR_QMC\nN_walkers = %d" % n, 1)


def with_group(text, g, gpu):
    """walker_group_size = g in the acceleration file (added to the accel comment line of with_scheme, or a new one).
    A GPU build runs the group with the device path off (the device path runs groups of one walker)."""
    setting = "walker_group_size = %d" % g + ("; gpu_disable = .true." if gpu else "")
    m = ACCEL_MARK.search(text)
    if m:
        return text[:m.end()] + "; " + setting + text[m.end():]
    line = 'Accel_file = "accel"'
    new, n = re.subn(r"(?im)^\s*Accel_file\s*=.*$", line, text)
    if n == 0:
        new, n = re.subn(r"(?im)^(\s*&VAR_QMC\b.*)$", lambda mm: "%s\n%s" % (mm.group(1), line), text)
    assert n == 1, "no &VAR_QMC in the parameter template"
    return "! accel: %s\n%s" % (setting, new)


def acceptance(path):
    vals = []
    for l in open(path, errors="replace"):
        if re.search(r"(?i)accept", l):
            vals += [float(t) for t in re.findall(r"[-+]?\d+\.\d*(?:[EeDd][-+]?\d+)?", l.replace("D", "E"))]
    return vals


def group_report(path):
    """(what the info file says about the wrap step of a walker group, slices done in one slot call per group)"""
    how, count = None, None
    for line in open(path, errors="replace"):
        line = line.strip()
        if line.startswith(GROUP_LINE):
            how = line[len(GROUP_LINE):]
        elif line.startswith(GROUP_COUNT):
            count = int(line[len(GROUP_COUNT):])
    return how, count


def close(a, b, tol=1e-13):
    return len(a) == len(b) and all(abs(x - y) <= tol * max(abs(x), abs(y), 1e-300) for x, y in zip(a, b))


def numbers(path):
    out = []
    for l in open(path, errors="replace"):
        for t in l.split():
            try:
                out.append(float(t.replace("D", "E")))
            except ValueError:
                pass
    return out


def max_rel(a_dir, b_dir):
    worst = 0.0
    for f in os.listdir(a_dir):
        if not re.search(r"_(scal|eq|tau)$", f):
            continue
        a, b = numbers(os.path.join(a_dir, f)), numbers(os.path.join(b_dir, f))
        if len(a) != len(b):
            return float("inf")
        for x, y in zip(a, b):
            worst = max(worst, abs(x - y) / max(abs(x), abs(y), 1e-300) if x != y else 0.0)
    return worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("repo"); ap.add_argument("exe"); ap.add_argument("work")
    ap.add_argument("--mpi-exe"); ap.add_argument("--mpiexec", default="mpirun --oversubscribe")
    ap.add_argument("--scenarios", default=",".join(SCENARIOS))
    ap.add_argument("--gpu-build", action="store_true", help="the binary has the GPU code path (configure.sh GPU=...)")
    ap.add_argument("--refused-build", action="store_true", help="the backend refuses N_walkers > 1 (GPU=intel, amd)")
    a = ap.parse_args()
    start = os.path.join(a.repo, "Scripts_and_Parameters_files/Start")
    template = open(os.path.join(start, "parameters")).read()
    seed_lines = open(os.path.join(start, "seeds")).read().split()[:C]
    seeds = os.path.join(a.work, "seeds_%d" % C)
    os.makedirs(a.work, exist_ok=True)
    open(seeds, "w").write("\n".join(seed_lines) + "\n")
    d = json.load(open(os.path.join(a.repo, "testsuite/test_branch_parameters.json")))
    bad = 0
    for name in a.scenarios.split(","):
        model, pars = d[name]
        text, missing = make_text(template, pars, 2, None)
        if name == "Hubbard_Bilayer":  # also the low-rank scheme (fixed N_delay: the timed choice is not reproducible)
            text = with_scheme(text, "submatrix", 3)
        if missing:
            print("SKIP %-22s missing %s" % (name, missing)); continue
        base = os.path.join(a.work, name)
        fails = []

        def run(lab, txt, sd, exe, ranks=1, launcher=None, restart_from=None):
            dd = os.path.join(base, lab)
            prepare(dd, [txt], sd, 1, "serial")
            if restart_from:
                for f in os.listdir(restart_from):
                    if f.startswith("confout"):
                        shutil.copy(os.path.join(restart_from, f), dd)
                restart_files(dd)
            rc = execute(exe, dd, launcher, ranks)
            if rc:
                fails.append("%s rc=%d" % (lab, rc))
            return dd

        def same(x, y, what):
            if not (os.path.exists(x) and os.path.exists(y) and filecmp.cmp(x, y, shallow=False)):
                fails.append(what)

        W = run("W", with_walkers(text, C), seeds, a.exe)
        if a.refused_build:
            out = open(os.path.join(W, "stdout"), errors="replace").read()
            ok = fails and REFUSED in out
            print("%-4s %-22s %s" % ("OK" if ok else "FAIL", name, "refused: " + REFUSED if ok else
                                     "N_walkers = %d not refused with the message (%s)" % (C, " ".join(fails) or "rc=0")))
            bad += not ok
            continue
        for c in range(C):
            sd = os.path.join(base, "seed_c%d" % c)
            open(sd, "w").write(seed_lines[C - 1 - c] + "\n")  # chain c reads line C - c
            S = run("S%d" % c, text, sd, a.exe)
            same(os.path.join(W, "confout_%d" % c), os.path.join(S, "confout_0"), "S%d" % c)
        if filecmp.cmp(os.path.join(W, "confout_1"), os.path.join(base, "S0", "confout_0"), shallow=False):
            fails.append("control: W1 == S0")
        # restart (1 bin, confout -> confin, 1 bin) against the restart of the separate run of each chain
        one = set_parameter(text, "NBin", 1)[0]
        R1 = run("R1", with_walkers(one, C), seeds, a.exe)
        R2 = run("R2", with_walkers(one, C), seeds, a.exe, restart_from=R1)
        for c in range(C):
            sd = os.path.join(base, "seed_c%d" % c)
            T1 = run("T1_%d" % c, one, sd, a.exe)
            T2 = run("T2_%d" % c, one, sd, a.exe, restart_from=T1)
            same(os.path.join(R2, "confout_%d" % c), os.path.join(T2, "confout_0"), "restart c%d" % c)
        # walker groups: the same four chains advanced in groups of 2 and 4
        rel = 0.0
        counts = {}
        for g in (2, C):
            G = run("G%d" % g, with_group(with_walkers(text, C), g, a.gpu_build), seeds, a.exe)
            how, counts[g] = group_report(os.path.join(G, "info"))
            if name in ONE_CALL:
                if how != "one slot call per group" or not counts[g]:
                    fails.append("G%d: not one slot call per group (%s, %s slices)" % (g, how, counts[g]))
            elif how is None or not how.startswith("loop over the walkers (") or counts[g] != 0:
                fails.append("G%d: not the loop over the walkers (%s, %s slices)" % (g, how, counts[g]))
            for c in range(C):
                same(os.path.join(W, "confout_%d" % c), os.path.join(G, "confout_%d" % c), "G%d c%d" % (g, c))
            if not close(acceptance(os.path.join(W, "info")), acceptance(os.path.join(G, "info"))):
                fails.append("acceptance W/G%d" % g)
            rel = max(rel, max_rel(W, G))
        if rel > 1e-10:
            fails.append("obs W/G %.1e" % rel)
        if name in ONE_CALL and counts[2] != 2 * counts[C]:
            fails.append("slices in one call: G2 %s is not twice G%d %s" % (counts[2], C, counts[C]))
        if group_report(os.path.join(W, "info")) != (None, None):
            fails.append("W (groups of one) has walker-group lines in info")
        extra = "obs max rel W/G %.1e, wrap step of a group: %s" % (
            rel, "one slot call (%d, %d slices)" % (counts[2], counts[C]) if name in ONE_CALL else "loop")
        if a.mpi_exe:
            M = run("M", text, seeds, a.mpi_exe, C, a.mpiexec)
            M2 = run("M2", with_walkers(text, 2), seeds, a.mpi_exe, 2, a.mpiexec)
            for c in range(C):
                same(os.path.join(W, "confout_%d" % c), os.path.join(M, "confout_%d" % c), "M c%d" % c)
                same(os.path.join(W, "confout_%d" % c), os.path.join(M2, "confout_%d" % c), "M2 c%d" % c)
            # MPI averages the ratios of the ranks, the walkers give one ratio of sums: equal up to roundoff
            if not close(acceptance(os.path.join(W, "info")), acceptance(os.path.join(M, "info"))):
                fails.append("acceptance W/M")
            extra += " obs max rel W/M %.1e" % max_rel(W, M)
        print("%-4s %-22s %s %s" % ("OK" if not fails else "FAIL", name, " ".join(fails), extra))
        bad += bool(fails)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
