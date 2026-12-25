#!/usr/bin/env python3
"""Strict-flag S1: byte comparison of short runs, reference commit against HEAD (docs/adr/0009, amendment 2026-12-05).

Both commits are built (GNU noMPI) with -fno-fast-math -ffp-contract=off appended to ALF_FLAGS_PROG and
ALF_FLAGS_MODULES, so the comparison does not depend on how -ffast-math contracts and reassociates moved code.
Each commit is built twice: as above (production-like) and with -DALF_TRACE_UPDATES added. Every case runs on both.
The production-like build proves that the output files of the program that is shipped are identical. The trace build
proves in addition that every traced decision (move, slice, vertex, ratio, weight, random number, decision and phase,
17 digits) is identical to the last bit, also where a changed weight flips no decision; its other outputs are compared
too. Traced: local, sequential MALA, global-tau, global-tau MALA, global, HMC and global MALA decisions
(Prog/debug/Trace_updates_mod.F90). The trace rows must have the columns of that file (pull request #492 or later): with a
parent commit older than that the tool stops with exit 2 and says so.

One short run per case of CASES: the variants of the local update (standard, delayed, submatrix, auto) on Start
(Hubbard) and Kondo (complex phase), and one case per further route of the sweep: time-displaced walks (finite
temperature, projector, Nwrap > Thtrot+1, the fallback of the projector walk, Langevin and HMC), projector, every other model of the CPU build, proposals
with S0, global moves in space-time and on one time slice, sequential / global / global-tau MALA, HMC, Langevin, and
four walkers (as one group of width 4; Kondo at width 4, case walkers4-loop, was a loop over the walkers before #502).

Every case has guards that are evaluated on what its own runs produced, in both commits and both builds: acceptance
values, force averages, device-path counters, group counters, observable and time-displaced files, trace rows, or an
output that differs from that of a neighbouring case. A failed guard stops the tool with exit 2. A passed guard says
that the route named by the case was entered at least once; it does not say that every statement of it ran, nor which
function ran it. The model guards of tV and Hubbard_Plain_Vanilla rest on the model name the run reports (beside the
vertex numbers of the trace).

Every output file must be byte-identical. One case is compared in another way, and only when the reference still takes the
loop over the walkers that #502 removed: walkers4-loop, see CHANGED_ROUTE. In the
info files lines with times, git data and the timed N_delay are ignored, and so are the two report boxes DEVICE COVERAGE (accel_coverage_mod,
ADR 0011) and SLOT KINDS (slot registry): each box is the lines from its own first line (dashes, its name, dashes) to its
own closing line (dashes only); a first line without a closing line is no box, nothing after it is dropped. A box is an
account of the build, not a result; a reference commit without it and a head with it must not differ because of it.
When crossing the introduction of the RNG setting, require its five exact default-report lines in the new info.
Every old line still compares as before. Two builds with the setting use the ordinary comparison.

Usage: strict_s1.py --ref <commit> [--head <commit>] [--work <dir>] [--jobs N] [--allow-change]
Exit 0: identical (or differences allowed); 1: a run differs; 2: build or run failed.
Differences are allowed (reported, not failing) when --allow-change is given or when the SUBJECT line of the head commit
contains "[results change]" (not its body, not the other commits of ref..head). The commits of ref..head that use the
marker, in subject or body, are printed every time.

Unseen although the route runs:
- the proposal probability T0 of Propose_S0: a proposal it drops writes no trace row, so a change shows only if it
  changes which proposals are made (a last-bit change is not seen);
- Langevin steps are no Metropolis decisions and write no trace row (cases langevin, langevin-ltau,
  langevin-ltau-projector): they are compared through their results only, as is everything in a run that is not a ratio,
  weight or phase of a decision (a changed number that changes no output is not seen).

Stabilisation builds are NOT run by default (nor by CI). Whoever changes stabilisation (plan step S7) runs, one each,
    ALF_FLAGS_EXT=-DSTAB1 strict_s1.py --ref <commit>      (also -DSTAB2, -DSTAB3, -DSTABLOG)
ALF_FLAGS_EXT reaches all builds; the flags of every build are printed.

NOT covered (a change on these routes is not seen): MPI builds (tempering, parallel parameters, several ranks), HDF5
output, GPU and offload builds, walker_parallel (experimental, OpenMP threads), restarts
and CPU_MAX, more than one OpenMP thread, Symm=.F. and Checkerboard=.F., the Langevin/HMC/MALA updates with more than one
walker (ALF refuses them).
"""
import argparse
import filecmp
import os
import re
import shutil
import subprocess
import sys
import tempfile

STRICT = "-fno-fast-math -ffp-contract=off"
SKIP = {"stdout.txt", "stderr.txt", "parameters", "accel", "seeds", "RUNNING", "info_git"}
VARY = re.compile(r"Auto N_delay: candidates|TIME|CPU Time|[Gg]it|[Bb]ranch|[Ss]tatus|commit|ALF.out|[Dd]ir")
# The one case whose route changed with #502: a reference that says LOOP_TEXT hands the walkers to the slots one after the
# other, the head all in one call. Only then, and only in this case, the two info lines of the route may differ (the guards
# demand their content) and the trace is compared walker by walker (rows_by_walker).
CHANGED_ROUTE = "walkers4-loop"
ROUTE = "Walker groups, wrap and local update: "
ROUTE_COUNT = "Walker groups, slices done in one slot call per group"
LOOP_TEXT = ROUTE + "loop over the walkers"
KONDO = ('&VAR_Kondo\nham_T = 1.d0\nHam_chem = 0.d0\nHam_Uc = 0.d0\nham_Uf = 2.d0\nHam_JK = 2.d0\n/\n')
OLD = dict(NSweep=4, NBin=2)  # the Start parameters otherwise (6x6, Beta 5, Ltau 1)
NEW = dict(OLD, L1=4, L2=4, Beta="1.d0", Nwrap=5, Ltau=0)
CONT = dict(Continuous=".T.", Mz=".F.", Amplitude="2.d0")
PROJ = dict(Projector=".T.", Theta="1.d0")
W4 = dict(N_walkers=4)
G4 = ("walker_group_size = 4",)
BETA_SLICES = 10  # Beta / Dtau of NEW: a trace row beyond this slice is in the projection region


class Run:
    """What the two runs of one case of one commit produced: the production-like run `d`, the trace run `t`."""

    def __init__(self, d, t, runs):
        self.d, self.t, self.runs = d, t, runs
        self.info = open(os.path.join(d, "info"), errors="replace").read()
        self.rows = []  # (walker, move, time slice, vertex) of every trace row, in the order written
        for f in sorted(os.listdir(t)):
            if f.startswith("trace_updates"):
                with open(os.path.join(t, f)) as src:
                    for x in map(str.split, src):
                        if len(x) != 13:
                            raise CaseError(f"trace of {t} has {len(x)} columns, not the 13 of Trace_updates_mod")
                        self.rows.append((int(x[0]), x[3], int(x[4]), int(x[5])))

    def number(self, label):
        """The first number after `label :` at the start of a line of info; 0 if there is no such line."""
        m = re.search(r"(?m)^\s*" + r"\s+".join(map(re.escape, label.split())) + r"\s*:\s*(\S+)", self.info)
        return float(m.group(1).rstrip(",")) if m else 0.0

    def file(self, name):
        p = os.path.join(self.d, name)
        return open(p, "rb").read() if os.path.isfile(p) else b""


# A guard is (what it requires, function of a Run). It must not be satisfied by a setting that is only echoed.
def above(label):
    return f"{label} > 0", lambda r: r.number(label) > 0


def written(*names):
    return f"{' '.join(names)} written", lambda r: all(r.file(n) for n in names)


def differs(name, other):
    """The output `name` (or the trace) differs from that of the case `other`, which runs earlier."""
    def test(r):
        o = r.runs[other]
        a, b = (r.t, o.t) if name.startswith("trace") else (r.d, o.d)
        return bool(r.file(name) or name.startswith("trace")) and not filecmp.cmp(
            os.path.join(a, name), os.path.join(b, name), shallow=False)
    return f"{name} differs from {other}", test


def says(text):
    return f"info says '{text}'", lambda r: text in r.info


def decided(move):
    return f"trace rows of move {move}", lambda r: any(m == move for _, m, _, _ in r.rows)


def side_by_side(r):
    """All four walkers decide slice 1 before any of them reaches slice 2: they form one group."""
    first = next((i for i, row in enumerate(r.rows) if row[2] == 2), 0)
    return len({row[0] for row in r.rows[:first]}) == 4


def lowrank(yes=True):
    if yes:
        return "low-rank counters > 0", lambda r: re.search(
            r"Low-rank update counts \(host path\): proposals [1-9]\d*, accepted [1-9]\d*, flushes [1-9]", r.info) is not None
    return "no low-rank counters", lambda r: "Low-rank update counts" not in r.info


LOCAL = decided("local")
ACCEPT = above("Acceptance")
TAU = (above("Precision tau Mean, Max"), written("Green_tau", "SpinZ_tau"))
PROJECTION = (f"a trace row beyond slice {BETA_SLICES}", lambda r: any(row[2] > BETA_SLICES for row in r.rows))
S0_DROPS = ("Effective Acceptance < Acceptance (proposals dropped by T0)",
            lambda r: 0 < r.number("Effective Acceptance") < r.number("Acceptance"))
# A projector walk that only the end of the sweep reaches: no stabilisation slice up to Thtrot+1.
LATE_STAB = ("Ltrot/Nstm > Thtrot+1 (Ltrot from the trace)", lambda r: bool(r.rows) and r.number("Nstm") > 0 and (
    lambda ltrot: ltrot / r.number("Nstm") > (ltrot - BETA_SLICES) / 2 + 1)(max(row[2] for row in r.rows)))
# The fallback of the projector walk (tau_p_mod, NCHECK = 0): the walk starts on the stabilisation slice Thtrot+1 and the
# next one lies beyond the measurement interval, so a tau precision comparison in info can only come from the fallback.
FALLBACK = ("Nwrap = Thtrot+1 and 2 Nwrap > Ltrot-Thtrot (Ltrot from the trace): no other tau precision comparison",
            lambda r: bool(r.rows) and (lambda w, ltrot: w == (ltrot - BETA_SLICES) / 2 + 1 and 2 * w > (ltrot + BETA_SLICES) / 2)(
                r.number("Stabilization,Wrap"), max(row[2] for row in r.rows)))
FOUR = ("four checkpoints", lambda r: all(r.file(f"confout_{i}") for i in range(4)))
WIDE = ("four walkers side by side in the trace", side_by_side)
GROUP = ("trace rows = 4 walkers x grouped slices x vertices", lambda r: bool(r.rows) and len(r.rows) == 4 * r.number(
    ROUTE_COUNT) * max(row[3] for row in r.rows))
LOOP_OR_GROUP = ("the loop over the walkers with no grouped slice, or one slot call per group",
                 lambda r: r.number(ROUTE_COUNT) == 0 if LOOP_TEXT in r.info else ONE_CALL[1](r) and GROUP[1](r))


# What the head must show beyond the guards of the case, which hold for both commits.
ONE_CALL = (f"'{ROUTE}one slot call per group' and a count above 0",
            lambda r: f"{ROUTE}one slot call per group\n" in r.info and r.number(ROUTE_COUNT) > 0)
HEAD_GUARDS = {CHANGED_ROUTE: (ONE_CALL, GROUP)}


def vertices(n):
    return f"largest vertex in the trace = {n}", lambda r: bool(r.rows) and max(row[3] for row in r.rows) == n


def case(*pars, scheme=None, n_delay=None, accel=(), guards=(), base=NEW):
    """(parameters, lines of the &ACCEL file, guards)."""
    p = dict(base)
    for d in pars:
        p.update(d)
    if scheme:
        accel = (f'Sequential_scheme = "{scheme}"', f"N_delay = {n_delay}", *accel)
    return p, tuple(accel), tuple(guards)


KONDO_PAR = dict(ham_name='"Kondo"', Lattice_type='"Bilayer_square"', L1=4, L2=4, Beta="2.d0")
LANGEVIN = dict(Sequential=".F.", Langevin=".T.", Delta_t_Langevin_HMC="0.02d0", Max_Force="5.d0")
HMC = dict(Sequential=".F.", HMC=".T.", Leapfrog_steps=3, N_HMC_sweeps=5, Delta_t_Langevin_HMC="0.2d0")
# The force average is computed without any move; equal bins of the kinetic energy mean that no field moved.
MOVED = ("the two bins of Kin_scal differ (the Langevin steps moved the fields)",
         lambda r: len(set(r.file("Kin_scal").splitlines()[-2:])) == 2)
KONDO_OBS = written("Constraint_scal")


def model(name, **kv):
    return dict(ham_name=f'"{name}"', Model=f'"{name}"', **kv)


CASES = {
    "start-standard": case(base=OLD, guards=(LOCAL, ACCEPT, lowrank(False), *TAU)),
    "start-delayed": case(base=OLD, scheme="delayed", n_delay=4,
                          guards=(lowrank(), differs("trace_updates.txt", "start-standard"))),
    "start-submatrix": case(base=OLD, scheme="submatrix", n_delay=4,
                            guards=(lowrank(), differs("trace_updates.txt", "start-delayed"))),
    "start-auto": case(base=OLD, scheme="auto", n_delay=0,
                       guards=(lowrank(), differs("trace_updates.txt", "start-standard"))),
    "kondo-standard": case(KONDO_PAR, base=OLD, guards=(LOCAL, ACCEPT, KONDO_OBS, lowrank(False))),
    "kondo-delayed": case(KONDO_PAR, base=OLD, scheme="delayed", n_delay=3, guards=(LOCAL, KONDO_OBS, lowrank())),
    "ltau-finite-t": case(dict(Ltau=1, Beta="2.d0"), guards=(LOCAL, ACCEPT, *TAU)),
    "projector": case(PROJ, guards=(PROJECTION, ACCEPT)),
    "projector-ltau": case(PROJ, dict(Ltau=1), guards=(PROJECTION, *TAU)),
    "projector-nwrap": case(PROJ, dict(Ltau=1, Nwrap=15), guards=(PROJECTION, LATE_STAB, *TAU)),
    "projector-fallback": case(PROJ, dict(Ltau=1, Nwrap=11), guards=(PROJECTION, FALLBACK, *TAU)),
    "plain-vanilla": case(model("Hubbard_Plain_Vanilla"),
                          guards=(LOCAL, ACCEPT, says("Model is      : Hubbard_Plain_Vanilla"))),
    "tv": case(model("tV", N_SUN=1, ham_V="-1.d0"), guards=(ACCEPT, says("Model is      : tV"), vertices(56))),
    "spin-peierls": case(model("Spin_Peierls", N_SUN=2), guards=(LOCAL, ACCEPT, written("Phi_eq", "Dimer_eq"))),
    "lrc": case(model("LRC", Amplitude="4.d0"), guards=(LOCAL, ACCEPT, written("Coulomb_Rep"))),
    "lrc-global-tau": case(model("LRC", Global_tau_moves=".T.", Percent_change="0.25d0"),
                           guards=(decided("global_tau"), ACCEPT, written("Coulomb_Rep"))),
    "z2-matter": case(model("Z2_Matter"), guards=(LOCAL, ACCEPT, written("Flux_scal", "Q_scal"))),
    "z2-propose-s0": case(model("Z2_Matter", Propose_S0=".T."), guards=(LOCAL, S0_DROPS, written("Flux_scal"))),
    "z2-global-tau": case(model("Z2_Matter", Global_tau_moves=".T.", N_Global_tau=4, Nt_sequential_start=1,
                                Nt_sequential_end=8), guards=(decided("global_tau"), ACCEPT, written("Flux_scal"))),
    "global": case(CONT, dict(Global_moves=".T.", N_Global=4), guards=(decided("global"), above("Glob Acceptance"))),
    "mala-sequential": case(CONT, dict(Sequential_MALA=".T.", Delta_t_MALA_sequential="0.5d0",
                                       Max_Force_MALA_sequential="10.d0"),
                            guards=(decided("mala_seq"), above("Sequential MALA Force Mean, Max"), ACCEPT)),
    "mala-global-tau": case(CONT, dict(Global_tau_MALA_moves=".T.", N_Global_tau_MALA=3, Nt_sequential_start=1,
                                       Nt_sequential_end=4, Delta_t_MALA_global_tau="0.5d0",
                                       Max_Force_MALA_global_tau="10.d0"),
                            guards=(decided("mala_gtau"), above("Global tau MALA Force Mean, Max"), ACCEPT)),
    "mala-global": case(CONT, dict(Sequential=".F.", Global_MALA_moves=".T.", N_Global_MALA_sweeps=10,
                                   Delta_t_MALA_global="0.2d0", Max_Force_MALA_global="10.d0"),
                        guards=(decided("mala_global"), above("Global Acceptance_MALA"))),
    "hmc": case(CONT, HMC, guards=(decided("hmc"), above("HMC Acceptance"))),
    "hmc-ltau": case(CONT, HMC, dict(Ltau=1), guards=(decided("hmc"), above("HMC Acceptance"), *TAU)),
    "langevin": case(CONT, LANGEVIN, guards=(MOVED,)),
    "langevin-ltau": case(CONT, LANGEVIN, dict(Ltau=1), guards=(MOVED, *TAU)),
    "langevin-ltau-projector": case(CONT, LANGEVIN, PROJ, dict(Ltau=1),
                                    guards=(MOVED, *TAU, differs("Green_eq", "langevin-ltau"))),
    "walkers4-group": case(W4, accel=G4, guards=(FOUR, WIDE, GROUP)),
    "walkers4-group-ltau": case(W4, dict(Ltau=1), accel=G4, guards=(FOUR, WIDE, GROUP, *TAU)),
    "walkers4-group-projector": case(W4, PROJ, accel=G4, guards=(FOUR, WIDE, GROUP, PROJECTION)),
    "walkers4-delayed": case(W4, scheme="delayed", n_delay=4, accel=G4, guards=(FOUR, WIDE, GROUP, lowrank())),
    "walkers4-submatrix": case(W4, scheme="submatrix", n_delay=4, accel=G4,
                               guards=(FOUR, WIDE, GROUP, lowrank(), differs("trace_updates.txt", "walkers4-delayed"))),
    "walkers4-loop": case(W4, model("Kondo", Lattice_type='"Bilayer_square"'), accel=G4,
                          guards=(FOUR, WIDE, LOOP_OR_GROUP, KONDO_OBS, LOCAL)),
}

MARKER = "[results change]"


def marker_commits(repo, ref, head):
    """Print the commits of ref..head that use MARKER; return True if the subject of head has it."""
    git = ["git", "-C", repo]
    head_subject = subprocess.check_output(git + ["log", "-1", "--format=%s", head], text=True).strip()
    used = subprocess.check_output(git + ["log", "--format=%h%x09%s%x09%B%x1e", f"{ref}..{head}"], text=True)
    print(f"strict_s1: commits in {ref}..{head} that use {MARKER}:")
    n = 0
    for rec in filter(str.strip, used.split("\x1e")):
        h, subj, body = rec.strip().split("\t", 2)
        if MARKER in body:
            n += 1
            print(f"  {h} {subj} [{'subject' if MARKER in subj else 'body only'}]")
    if n == 0:
        print("  (none)")
    allowed = MARKER in head_subject
    print(f"strict_s1: subject of {head}: {head_subject!r}: {'marker found, changes allowed' if allowed else 'no marker'}")
    return allowed


def sh(cmd, cwd, log):
    with open(log, "a") as f:
        return subprocess.call(["bash", "-c", cmd], cwd=cwd, stdout=f, stderr=subprocess.STDOUT)


def build(repo, commit, tree, log, jobs, extra=""):
    os.makedirs(tree)
    if sh(f"git -C '{repo}' archive {commit} | tar xf - -C '{tree}'", repo, log) != 0:
        return False
    flags = f"{STRICT} {extra}".strip()
    cmd = (". ./configure.sh GNU noMPI NO-INTERACTIVE > /dev/null && "
           f"export ALF_FLAGS_PROG=\"$ALF_FLAGS_PROG {flags}\" ALF_FLAGS_MODULES=\"$ALF_FLAGS_MODULES {flags}\" && "
           "printf 'ALF_FLAGS_MODULES=%s\\nALF_FLAGS_PROG=%s\\n' \"$ALF_FLAGS_MODULES\" \"$ALF_FLAGS_PROG\" > alf_flags.txt && "
           f"make -j{jobs} lib program")
    return sh(cmd, tree, log) == 0 and os.path.exists(os.path.join(tree, "Prog", "ALF.out"))


def set_par(path, **kv):
    s = open(path).read()
    for k, v in kv.items():
        s, n = re.subn(rf"(?im)^\s*{k}\s*=.*$", f"{k} = {v}", s)
        if n == 0:
            raise SystemExit(f"strict_s1: parameter {k} not found in {path}")
    open(path, "w").write(s)


def setup(src, d, pars, accel):
    shutil.copytree(src, d)
    p = os.path.join(d, "parameters")
    set_par(p, **pars)
    if pars.get("ham_name") == '"Kondo"':
        open(p, "a").write(KONDO)
    if accel:
        set_par(p, Accel_file='"accel"')
        open(os.path.join(d, "accel"), "w").write("&ACCEL\n" + "".join(f"{line}\n" for line in accel) + "/\n")


BOX_START = re.compile(r"^\s*-+ (DEVICE COVERAGE|SLOT KINDS) -+\s*$")
BOX_END = re.compile(r"^\s*-+\s*$")


def info_lines(p):
    """The lines of an info file that must be identical: no VARY lines, no report box (start line to closing line).
    A box start without a closing line is not a box: the lines from it to the end of the file are kept, so the compare shows DIFF."""
    out, box, in_box = [], [], False
    for l in open(p, errors="replace"):
        if in_box:
            box.append(l)
            in_box = not BOX_END.match(l)
            if not in_box:
                box = []
        elif BOX_START.match(l):
            in_box, box = True, [l]
        elif not VARY.search(l):
            out.append(l)
    return out + [l for l in box if not VARY.search(l)]


def default_rng_info(lines):
    """Expand the earlier implicit default for these fresh GNU noMPI text runs (#368)."""
    start = lines.index(" ------------------------------ GPU INFO ------------------------------\n")
    end = lines.index(" ----------------------------------------------------------------------\n", start + 1)
    return (lines[:end] + [' rng                  = "auto"               (untuned default)\n', lines[end],
                            " RNG requested=auto effective=fortran stream=1 state=1\n",
                            " RNG mode=fresh input=none reason=initial policy\n",
                            " RNG owner=parameter group and logical walker\n",
                            " RNG output=legacy-text, legacy files cannot verify runtime or remapped IDs\n"]
            + lines[end + 1:])


def rows_by_walker(path):
    """The rows of a trace, those of each walker in the order written (CHANGED_ROUTE only). The walkers draw from separate
    streams and share nothing, so how the program interleaves them (walker after walker in a slice, or vertex after vertex)
    is no result; every row, its text and its place in the sequence of its walker are."""
    with open(path) as src:
        return sorted(src, key=lambda line: line.split()[:1])


def without_route(lines):
    return [l for l in lines if not l.strip().startswith((ROUTE, ROUTE_COUNT))]


def differ(a, b, *, expect_rng=False, changed_route=False):
    """The files of run a that run b does not reproduce. changed_route: see CHANGED_ROUTE."""
    out = []
    for root, _, files in os.walk(a):
        for f in files:
            if f in SKIP:
                continue
            fa = os.path.join(root, f)
            fb = os.path.join(b, os.path.relpath(fa, a))
            if not os.path.exists(fb):
                out.append(f + " (missing)")
            elif f == "info":
                expected, found = info_lines(fa), info_lines(fb)
                if expect_rng:
                    expected = default_rng_info(expected)
                if changed_route:
                    expected, found = without_route(expected), without_route(found)
                if expected != found:
                    out.append(f)
            elif changed_route and f.startswith("trace_updates"):
                if rows_by_walker(fa) != rows_by_walker(fb):
                    out.append(f)
            elif not filecmp.cmp(fa, fb, shallow=False):
                out.append(f)
    return sorted(out)


class CaseError(Exception):
    """A run failed or a guard is not met: exit 2."""


def run_case(name, trees, work, src, history, expect_rng=False):
    """Run case `name` for both commits and both builds; returns the differing files. `history`: earlier Runs per tag."""
    pars, accel, guards = CASES[name]
    dirs = {}
    for tag, tree in trees.items():
        d = dirs[tag] = os.path.join(work, "runs", tag, name)
        setup(src, d, pars, accel)
        rc = subprocess.call([os.path.join(tree, "Prog", "ALF.out")], cwd=d,
                             stdout=open(os.path.join(d, "stdout.txt"), "w"), stderr=subprocess.STDOUT)
        if rc != 0:
            raise CaseError(f"{name} ({tag}) exited with {rc}, see {d}/stdout.txt")
    for tag in ("ref", "head"):
        run = history[tag][name] = Run(dirs[tag], dirs[tag + "-trace"], history[tag])
        for text, test in guards + (HEAD_GUARDS.get(name, ()) if tag == "head" else ()):
            if not test(run):
                raise CaseError(f"{name} ({tag}) does not take its route: not '{text}' in {dirs[tag]}")
    how = dict(expect_rng=expect_rng, changed_route=name == CHANGED_ROUTE and LOOP_TEXT in history["ref"][name].info)
    diff = differ(dirs["ref"], dirs["head"], **how)
    return diff + [f"{f} [trace build]" for f in differ(dirs["ref-trace"], dirs["head-trace"], **how)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--head", default="HEAD")
    ap.add_argument("--work", default=None)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--allow-change", action="store_true")
    a = ap.parse_args()
    repo = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
    a.allow_change = marker_commits(repo, a.ref, a.head) or a.allow_change
    work = a.work or tempfile.mkdtemp(prefix="strict_s1_")
    log = os.path.join(work, "build.log")
    env_threads = os.environ.setdefault("OMP_NUM_THREADS", "1")
    print(f"strict_s1: ref {a.ref}, head {a.head}, flags {STRICT}, OMP_NUM_THREADS={env_threads}, work {work}")
    trees = {}
    for tag, commit in (("ref", a.ref), ("head", a.head)):
        for kind, extra in (("", ""), ("-trace", "-DALF_TRACE_UPDATES")):
            tree = trees[tag + kind] = os.path.join(work, tag + kind)
            if not build(repo, commit, tree, log, a.jobs, extra):
                print(f"strict_s1: build of {tag + kind} ({commit}) FAILED, see {log}")
                return 2
            print(f"strict_s1: flags of build {tag + kind}:")
            print(open(os.path.join(tree, "alf_flags.txt")).read(), end="")
    src = os.path.join(trees["head"], "Scripts_and_Parameters_files", "Start")
    policy = "Prog/init/rng_selection_mod.F90"
    expect_rng = not os.path.isfile(os.path.join(trees["ref"], policy)) and os.path.isfile(os.path.join(trees["head"], policy))
    if expect_rng:
        print("strict_s1: requiring the exact fresh Fortran default report added in #368")
    bad = 0
    history = {"ref": {}, "head": {}}
    for name in CASES:
        try:
            diff = run_case(name, trees, work, src, history, expect_rng)
        except CaseError as error:
            print(f"strict_s1: {error}")
            return 2
        print(f"  {name:24s} {'IDENTICAL' if not diff else 'DIFF ' + ' '.join(diff)}")
        bad += bool(diff)
    if bad and a.allow_change:
        print(f"strict_s1: {bad} case(s) differ, allowed (--allow-change)")
        return 0
    n = len(CASES)
    print(f"strict_s1: {bad} of {n} case(s) differ" if bad else f"strict_s1: all cases byte-identical (PASS {n} of {n})")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
