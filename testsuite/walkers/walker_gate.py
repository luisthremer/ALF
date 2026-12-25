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
walkers' measurements are summed. Keep the 1e-10 relative check on plain numbers. Also compare both components
of complex output (CX17), scaled by max(1, |x|, |y|) as in compare_schemes, at 1e-10.
The short Ltau=0 case restarts groups of two as one group of four and checks both measurement counts.
One slot call per group (luisthremer/ALF#327): the info file of G_g says whether the wrap step (hopping and local
updates of a slice) hands the group to the slots in one call or loops over the walkers, and counts the slices done in
one call. Gated: the scenarios of ONE_CALL (Hubbard vertices, diagonal with a discrete field, plain vertex loop) say
"one slot call per group" and count > 0, with the count of G_2 (two groups) twice that of G_4 (one group); every other
scenario says "loop over the walkers" and counts 0. So the confout comparison of G_g against W is, for ONE_CALL, the
comparison of the grouped calls against the single-walker code, and a scenario cannot change sides unnoticed.

With --refused-build (GPU=amd builds, and GPU=intel builds with STAB1/2/3 or LOG: the backend's walker limits) only W runs and must
stop with REFUSED in its output: the device state per walker is not checked on these backends (T12 B1, ticket #30).

With --resident, check completed device work, transfers and refusals for fixed serial text runs.
Add --resident-check natural or replay for independent runs, restarts or per-ID forced decisions.
Use --resident-check exact for free fermions or statistics for the two interacting rings.
Use --resident-check benchmark --resident-lattice L for matched fixed-work process times.
With --a1, run the frozen production matrix in walker_reference.py (serial text, host variants).
Supply --baseline-exe from the clean pinned checkout, built with matching compiler and flags,
to additionally check single-walker production bytes. Otherwise comparisons use the current build only.

usage: walker_gate.py <repo> <noMPI ALF.out> <workdir> [--mpi-exe ALF.out --mpiexec "mpirun --oversubscribe"] [--gpu-build]
                      [--refused-build] [--a1 [--baseline-exe ALF.out]]
"""
import argparse, filecmp, math, os, re, shutil, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../Lowrank.tests"))
from compare_schemes import make_text, prepare, execute, restart_files, set_parameter, with_scheme, ACCEL_MARK  # noqa: E402
import json  # noqa: E402

SCENARIOS = ["Hubbard_N_Leg_Ladder", "Hubbard_PAM_1", "Kondo", "LRC", "tV", "Z2_Matter", "Spin_Peierls",
             "Hubbard_Global_moves", "Hubbard_Bilayer"]
C = 4
# wrap step of a walker group in one slot call per group; the others keep the loop: Kondo, tV (vertices not diagonal),
# LRC, Spin_Peierls (continuous fields), Z2_Matter, Hubbard_Global_moves (global tau moves). Hubbard_Bilayer runs here
# with the low-rank scheme submatrix, whose slot operations take a group too (#503)
ONE_CALL = ["Hubbard_N_Leg_Ladder", "Hubbard_PAM_1", "Hubbard_Bilayer"]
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
    setting = "walker_group_size = %d" % g
    if gpu:
        # Disabling the device alone leaves the single-walker device wrappers selected.
        setting += '; gpu_disable = .true.; propagate_slice = "host"; measure = "host"; walker_sync = "host"'
        m = ACCEL_MARK.search(text)
        if m and 'Sequential_scheme' in m.group(1):
            text = re.sub(r'(Sequential_scheme = "[a-z]+)"', r'\1_host"', text, count=1)
        else:
            setting += '; Sequential_scheme = "standard_host"'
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
    return len(a) == len(b) > 0 and all(
        math.isfinite(x) and math.isfinite(y) and abs(x - y) <= tol * max(abs(x), abs(y), 1e-300)
        for x, y in zip(a, b))


def numbers(path):
    """Plain values and the real and imaginary parts of ALF's (real,imag) output."""
    with open(path) as src:
        text = src.read().replace("D", "E").replace("d", "e")
    pairs = re.findall(r"\(([^()]+)\)", text)
    components = []
    for pair in pairs:
        real, imag = pair.split(",")
        components.extend((float(real), float(imag)))
    plain = [float(t) for t in re.sub(r"\([^()]+\)", " ", text).split()]
    return plain, components


def max_rel(a_dir, b_dir):
    def outputs(directory):
        return {f for f in os.listdir(directory) if re.search(r"_(scal|eq|tau)$", f)}

    files = outputs(a_dir)
    if not files or files != outputs(b_dir):
        return float("inf")
    worst = 0.0
    for f in files:
        a, b = numbers(os.path.join(a_dir, f)), numbers(os.path.join(b_dir, f))
        if not any(a):
            return float("inf")
        for left, right, floor in zip(a, b, (1e-300, 1.0)):
            if len(left) != len(right):
                return float("inf")
            for x, y in zip(left, right):
                if not math.isfinite(x) or not math.isfinite(y):
                    return float("inf")
                worst = max(worst, abs(x - y) / max(abs(x), abs(y), floor))
    return worst


def check_comparison():
    # CX17: a change to either component of a complex bin must be visible to this gate.
    with tempfile.TemporaryDirectory() as left, tempfile.TemporaryDirectory() as right:
        for directory in (left, right):
            with open(os.path.join(directory, "Ener_scal"), "w") as out:
                out.write("2 ( 1.0D+00, 2.0D+00) 1.0\n")
        if max_rel(left, right) != 0:
            raise RuntimeError("identical complex bins differ")
        for value in ("( 9.0D+00, 2.0D+00)", "( 1.0D+00, 9.0D+00)", "( 1.0D+00, NaN)"):
            with open(os.path.join(right, "Ener_scal"), "w") as out:
                out.write("2 " + value + " 1.0\n")
            if max_rel(left, right) <= 1e-10:
                raise RuntimeError("missed a changed complex bin: " + value)


def check_group_restart(template, run, seeds, gpu, exe, same, fails):
    # Square Hubbard, 20 slices, two sweeps. Measure 1..20 on the way up and 19..1 on the way down.
    for key, value in (("L1", 4), ("L2", 4), ("Beta", 2.0), ("NSweep", 2), ("NBin", 1), ("Ltau", 0)):
        template, n = set_parameter(template, key, value)
        if not n:
            raise ValueError("missing " + key)
    text = with_walkers(template, C)
    ref = grouped = None
    for g in (2, C):
        ref = run("restart_ref%d" % g, with_group(text, 1, gpu), seeds, exe, restart_from=ref)
        grouped = run("restart_group%d" % g, with_group(text, g, gpu), seeds, exe, restart_from=grouped)
        for c in range(C):
            name = "confout_%d" % c
            same(os.path.join(ref, name), os.path.join(grouped, name), "restart G%d c%d" % (g, c))
        info = os.path.join(grouped, "info")
        if group_report(info) != ("one slot call per group", 80 * (C // g)):
            fails.append("restart G%d wrap count" % g)
        with open(info) as src:
            count = re.search(r"equal-time measurements in one slot call per group: *(\d+)", src.read())
        if not count or int(count[1]) != 78 * (C // g):
            fails.append("restart G%d measurement count" % g)
        if max_rel(ref, grouped) > 1e-10:
            fails.append("restart G%d observables" % g)


def reference_matrix(a):
    """Fixed A1 workloads (#342). All comparisons required, with separate restart references."""
    import hashlib
    from pathlib import Path
    import walker_reference as ref

    layout = ref.seed_layout(a.seed_probe)
    start = Path(a.repo) / "Scripts_and_Parameters_files/Start"
    template = (start / "parameters").read_bytes()
    ref.require(hashlib.sha256(template).hexdigest() == ref.TEMPLATE_SHA256, "A1 template changed from " + ref.BASE)
    template = template.decode()
    first_seeds = tuple(map(int, (start / "seeds").read_text().split()[:5]))
    ref.require(first_seeds == (*reversed(ref.SEEDS_BY_ID), ref.PERTURBED[1]), "A1 seed mapping changed")
    exe = str(Path(a.exe).resolve())
    baseline = str(Path(a.baseline_exe).resolve()) if a.baseline_exe else None
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"A1 base {ref.BASE}, ID 0..3 seeds {ref.SEEDS_BY_ID}, widths 1/2/4, two bins")

    def launch(directory, case, seeds, width, bins=2, previous=None, binary=exe):
        edits = dict(ref.COMMON, **case.edits)
        edits.update(NBin=bins, N_walkers=len(seeds))
        text, missing = make_text(template, edits)
        ref.require(not missing, f"{directory}: missing parameters {missing}")
        text = with_group(with_scheme(text, case.scheme, 3), width, a.gpu_build)
        seed_file = work / "seeds"
        seed_file.write_text("".join(f"{seed}\n" for seed in reversed(seeds)))
        prepare(directory, [text], seed_file, 1, "serial")
        if previous is not None:
            for c in range(len(seeds)):
                shutil.copyfile(previous / f"confout_{c}", directory / f"confin_{c}")
        return execute(binary, directory, None, 1)

    def run(label, seeds, width=1, bins=2, previous=None, binary=exe):
        directory = base / label
        rc = launch(directory, case, seeds, width, bins, previous, binary)
        try:
            info = (directory / "info").read_text() if (directory / "info").exists() else ""
            rates = ref.check_info(info, rc, case, len(seeds), width, bins, a.gpu_build)
            if a.gpu_build:  # Production calls Device_setup; the test-only driver does not.
                marker = "GPU path (gpu_state): INACTIVE, reason: disabled by gpu_disable"
                ref.require(info.count("GPU path (gpu_state):") == 1 and marker in info, "wrong execution mode")
            initial = tuple(map(int, re.findall(r"No initial configuration, Seed_in\s+(\d+)", info)))
            ref.require(initial == (() if previous else seeds), f"seed or restart mismatch: {initial}")
            return (ref.read_states(directory, len(seeds), case, layout), rates,
                    ref.read_outputs(directory, case.outputs, bins))
        except ValueError as exc:
            raise ValueError(f"{directory}: {exc}") from exc

    def compare(result, singles):
        states, rates, outputs = result
        ref.match_states(states, [s[0][0] for s in singles])
        ref.require(close(rates, ref.pooled([s[1] for s in singles])), "acceptance vs separate runs")
        return ref.compare_bins(outputs, ref.pool_bins([s[2] for s in singles]))

    ref.require(len(ref.CASES) > 0, "empty reference matrix")
    seeds = ref.SEEDS_BY_ID
    for name, case in ref.CASES.items():
        base = work / name
        singles = [run(f"S{c}", (seed,)) for c, seed in enumerate(seeds)]
        if baseline:
            for c, seed in enumerate(seeds):
                saved = run(f"base{c}", (seed,), binary=baseline)
                ref.check_baseline(base / f"base{c}", base / f"S{c}", case.outputs)
                ref.require(saved[1] == singles[c][1], f"{name} ID {c}: production acceptance changed")
            print(f"PASS SELF {name}: four single-walker runs byte-identical to {ref.BASE}")
        results = []
        groups = [run(f"G{width}", seeds, width) for width in (1, 2, 4)]
        for group in groups:
            results.append(compare(group, singles))
        # Keep the direct W/G agreement check of walkers-gate.
        for group in groups[1:]:
            ref.require(close(groups[0][1], group[1]), f"{name}: acceptance differs across widths")
            ref.compare_bins(group[2], groups[0][2])

        # Changing ID 1 must leave the other three walkers untouched.
        perturb = run("P1", (ref.PERTURBED[1],))
        ref.require(perturb[0] != singles[1][0], f"{name}: perturbation had no effect")
        results.append(compare(run("P4", ref.PERTURBED, 4), [singles[0], perturb, singles[2], singles[3]]))

        # A restart reconstructs G. Compare bins with matching single-walker
        # restarts, then compare the final field and RNG with uninterrupted G1.
        for stage, width in enumerate((2, 4)):
            split = [run(f"R{stage}S{c}", (seed,), 1, 1, base / f"R0S{c}" if stage else None)
                     for c, seed in enumerate(seeds)]
            restarted = run(f"R{stage}", seeds, width, 1, base / "R0" if stage else None)
            results.append(compare(restarted, split))
        ref.match_states(restarted[0], groups[0][0])
        print(f"PASS SELF {name}: {len(case.outputs)} files/run, {len(results)} comparisons vs singles, "
              f"{sum(x[0] for x in results)} numbers, worst {max(x[1] for x in results):.2e}")

    for name, edits, width, reason in [
        ("width3", {}, 3, "walker_group_size = 3 (acceleration file) must divide N_walkers = 4"),
        ("hmc", dict(HMC=True, Continuous=True, Sequential=False), 2,
         "N_walkers > 1 is not supported (yet) with Langevin, HMC or MALA updates."),
    ]:
        directory = work / name
        rc = launch(directory, ref.Case(dict(edits, Ltau=0)), seeds, width)
        ref.require(rc > 0 and reason in (directory / "stdout").read_text(errors="replace"),
                    f"{name}: expected explicit refusal, got rc={rc}")
        print(f"PASS RULE {name}: {reason}")


def mixed_restore(a):
    """Check the actual width-one save/restore across mixed local and global updates."""
    from pathlib import Path
    import walker_reference as ref

    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    layout = ref.seed_layout(a.seed_probe)
    template = (Path(a.repo) / "Scripts_and_Parameters_files/Start/parameters").read_text()
    case = ref.CASES["mixed"]
    exe = str(Path(a.exe).resolve())

    def run(label, seeds, omit=False):
        directory = work / label
        edits = dict(ref.COMMON, **case.edits)
        edits.update(NBin=2, N_walkers=len(seeds), Debug_file="debug" if omit else "")
        text, missing = make_text(template, edits)
        ref.require(not missing, f"{label}: missing parameters {missing}")
        # Keep the device variant active. Only the group width is one.
        text = with_group(with_scheme(text, case.scheme, 3), 1, False)
        seed_file = work / "seeds"
        seed_file.write_text("".join(f"{seed}\n" for seed in reversed(seeds)))
        prepare(directory, [text], seed_file, 1, "serial")
        if omit:
            (directory / "debug").write_text('&DEBUG\ngpu_fault = "walker"\n/\n')
        rc = execute(exe, directory, None, 1)
        info = (directory / "info").read_text()
        ref.require(info.count("GPU path (gpu_state): ACTIVE") == 1, f"{label}: missing active device path")
        ref.require(bool(re.search(r"gpu_fault\s*=\s*[\"']?walker", info)) == omit, f"{label}: wrong fault")
        initial = tuple(map(int, re.findall(r"No initial configuration, Seed_in\s+(\d+)", info)))
        ref.require(initial == seeds, f"{label}: wrong initial seeds {initial}")
        ref.check_info(info, rc, case, len(seeds), 1, 2, False)
        return ref.read_states(directory, len(seeds), case, layout)

    seeds = ref.SEEDS_BY_ID
    expected = [run(f"single{i}", (seed,))[0] for i, seed in enumerate(seeds)]
    ref.match_states(run("mixed", seeds), expected)
    corrupted = run("omit-restore", seeds, omit=True)
    changed = [i for i, (got, want) in enumerate(zip(corrupted, expected)) if got != want]
    ref.require(changed, "omitting the restore escaped the mixed walker comparison")
    print("PASS mixed restore, omitted loads changed walker IDs", changed)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("repo"); ap.add_argument("exe"); ap.add_argument("work")
    ap.add_argument("--rng", choices=("fortran", "philox"), help="B14 A1 or resident science checks")
    ap.add_argument("--keep", action="store_true", help="retain every B14 process in work")
    ap.add_argument("--rehearse", action="store_true", help="use B14 test seeds and reduced ring statistics")
    ap.add_argument("--mpi-exe"); ap.add_argument("--mpiexec", default="mpirun --oversubscribe")
    ap.add_argument("--scenarios")
    ap.add_argument("--seed-probe", help="native seed_layout executable for --a1 or --mixed-restore")
    ap.add_argument("--baseline-exe", help="clean pinned production build for --a1")
    ap.add_argument("--mixed-restore", action="store_true", help="exercise the skipped walker load in a DEBUG device build")
    ap.add_argument("--resident-check", choices=("natural", "replay", "exact", "statistics", "benchmark"), help="compare resident runs against separate references")
    ap.add_argument("--resident-lattice", type=int, choices=(4, 8, 12, 16), help="square size for the fixed-work benchmark")
    ap.add_argument("--resident-reverse", help="test executable visiting resident groups in reverse order")
    ap.add_argument("--resident-debug", action="store_true", help="check the resident debug refusals")
    ap.add_argument("--resident", choices=("initial", "device"), help="check the resident schedule on the named target")
    ap.add_argument("--a1", action="store_true", help="run the fixed reference matrix for #342")
    ap.add_argument("--gpu-build", action="store_true", help="the binary has the GPU code path (configure.sh GPU=...)")
    ap.add_argument("--refused-build", action="store_true", help="the backend refuses N_walkers > 1 in this build (GPU=amd; GPU=intel with STAB or LOG)")
    a = ap.parse_args()
    check_comparison()
    if a.keep or a.rng or a.rehearse:
        import science_suite
        return science_suite.walker_check(a)
    if (a.resident_debug or a.resident_check or a.resident_reverse) and not a.resident:
        ap.error("resident options require --resident")
    if bool(a.resident_lattice) != (a.resident_check == "benchmark"):
        ap.error("use --resident-lattice with --resident-check benchmark")
    if bool(a.resident_reverse) != (a.resident_check == "natural"):
        ap.error("use --resident-reverse with the natural check")
    if a.resident:
        if a.a1 or a.mixed_restore or a.mpi_exe or a.baseline_exe or a.refused_build or a.scenarios:
            ap.error("--resident requires a supported serial text build and its fixed workload")
        if a.resident_check:
            import resident_science
            return resident_science.run(a)
        import resident_gate
        return resident_gate.run(a)
    if a.mixed_restore:
        return mixed_restore(a)
    if a.baseline_exe and not a.a1:
        ap.error("--baseline-exe requires --a1")
    if a.a1:
        if a.scenarios is not None or a.mpi_exe or a.refused_build:
            ap.error("--a1 requires the full serial text matrix and supported host variants")
        return reference_matrix(a)
    if a.scenarios is None:
        a.scenarios = ",".join(SCENARIOS)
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
            raise ValueError("%s missing %s" % (name, missing))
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
        if name == "Hubbard_N_Leg_Ladder":
            check_group_restart(template, run, seeds, a.gpu_build, a.exe, same, fails)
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
