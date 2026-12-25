#!/usr/bin/env python3
"""Strict-flag S1: byte comparison of short runs, reference commit against HEAD (docs/adr/0009, amendment 2026-12-05).

Both commits are built (GNU noMPI) with -fno-fast-math -ffp-contract=off appended to ALF_FLAGS_PROG and
ALF_FLAGS_MODULES, so the comparison does not depend on how -ffast-math contracts and reassociates moved code.
One short run per case of CASES: the variants of the local update (standard, delayed, submatrix, auto) on Start
(Hubbard) and Kondo (complex phase), and one case per further route of the sweep: time-displaced walks (finite
temperature and projector), projector, every other model of the CPU build, proposals with S0, global moves in space-time
and on one time slice, sequential / global / global-tau MALA, HMC, Langevin, and four walkers (as one group of width 4
and as a loop over the walkers). A case names lines its info file must contain, so that it cannot silently stop taking its
route. Every output file must be byte-identical; in the info files lines with
times, git data and the timed N_delay are ignored, and so is the DEVICE COVERAGE box (accel_coverage_mod, ADR 0011): the
lines from its own first line (dashes, "DEVICE COVERAGE", dashes) to its own closing line (dashes only); a first line
without a closing line is no box, nothing after it is dropped. The box is an
account of the build, not a result; a reference commit without it and a head with it must not differ because of it.
When crossing the introduction of the RNG setting, require its five exact default-report lines in the new info.
Every old line still compares as before. Two builds with the setting use the ordinary comparison.

Usage: strict_s1.py --ref <commit> [--head <commit>] [--work <dir>] [--jobs N] [--allow-change]
Exit 0: identical (or differences allowed); 1: a run differs; 2: build or run failed.
Differences are allowed (reported, not failing) when --allow-change is given or when the SUBJECT line of the head commit
contains "[results change]" (not its body, not the other commits of ref..head). The commits of ref..head that use the
marker, in subject or body, are printed every time.

NOT covered (a change on these routes is not seen): MPI builds (tempering, parallel parameters, several ranks), HDF5
output, GPU and offload builds, STAB1/STAB2/STAB3/LOG builds, walker_parallel (experimental, OpenMP threads), restarts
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
KONDO = ('&VAR_Kondo\nham_T = 1.d0\nHam_chem = 0.d0\nHam_Uc = 0.d0\nham_Uf = 2.d0\nHam_JK = 2.d0\n/\n')
OLD = dict(NSweep=4, NBin=2)  # the Start parameters otherwise (6x6, Beta 5, Ltau 1)
NEW = dict(OLD, L1=4, L2=4, Beta="1.d0", Nwrap=5, Ltau=0)
CONT = dict(Continuous=".T.", Mz=".F.", Amplitude="2.d0")
PROJ = dict(Projector=".T.", Theta="1.d0")
GTAU = "N_Global_tau       :"
GROUP = "Walker groups, wrap and local update: one slot call per group"
LOOP = "Walker groups, wrap and local update: loop over the walkers"
W4 = dict(N_walkers=4)
G4 = ("walker_group_size = 4",)


def case(*pars, scheme=None, n_delay=None, accel=(), want=(), base=NEW):
    """(parameters, lines of the &ACCEL file, strings the info file must contain)."""
    p = dict(base)
    for d in pars:
        p.update(d)
    if scheme:
        accel = (f'Sequential_scheme = "{scheme}"', f"N_delay = {n_delay}", *accel)
    return p, tuple(accel), tuple(want)


KONDO_PAR = dict(ham_name='"Kondo"', Lattice_type='"Bilayer_square"', L1=4, L2=4, Beta="2.d0")


def model(name, **kv):
    return dict(ham_name=f'"{name}"', Model=f'"{name}"', **kv)


CASES = {
    "start-standard": case(base=OLD),
    "start-delayed": case(base=OLD, scheme="delayed", n_delay=4),
    "start-submatrix": case(base=OLD, scheme="submatrix", n_delay=4),
    "start-auto": case(base=OLD, scheme="auto", n_delay=0),
    "kondo-standard": case(KONDO_PAR, base=OLD),
    "kondo-delayed": case(KONDO_PAR, base=OLD, scheme="delayed", n_delay=3),
    "ltau-finite-t": case(dict(Ltau=1, Beta="2.d0")),
    "projector": case(PROJ, want=("Theta         :",)),
    "projector-ltau": case(PROJ, dict(Ltau=1)),
    "plain-vanilla": case(model("Hubbard_Plain_Vanilla")),
    "tv": case(model("tV", N_SUN=1, ham_V="-1.d0")),
    "spin-peierls": case(model("Spin_Peierls", N_SUN=2)),
    "lrc": case(model("LRC", Amplitude="4.d0")),
    "lrc-global-tau": case(model("LRC", Global_tau_moves=".T.", Percent_change="0.25d0"), want=(GTAU,)),
    "z2-matter": case(model("Z2_Matter")),
    "z2-propose-s0": case(model("Z2_Matter", Propose_S0=".T."), want=("Propose Ising moves",)),
    "z2-global-tau": case(model("Z2_Matter", Global_tau_moves=".T.", N_Global_tau=4, Nt_sequential_start=1,
                                Nt_sequential_end=8), want=(GTAU,)),
    "global": case(CONT, dict(Global_moves=".T.", N_Global=4), want=("Glob Acceptance",)),
    "mala-sequential": case(CONT, dict(Sequential_MALA=".T.", Delta_t_MALA_sequential="0.5d0",
                                       Max_Force_MALA_sequential="10.d0"), want=("Sequential MALA Force",)),
    "mala-global-tau": case(CONT, dict(Global_tau_MALA_moves=".T.", N_Global_tau_MALA=3, Nt_sequential_start=1,
                                       Nt_sequential_end=4, Delta_t_MALA_global_tau="0.5d0",
                                       Max_Force_MALA_global_tau="10.d0"), want=("Global tau MALA Force",)),
    "mala-global": case(CONT, dict(Sequential=".F.", Global_MALA_moves=".T.", N_Global_MALA_sweeps=10,
                                   Delta_t_MALA_global="0.2d0", Max_Force_MALA_global="10.d0"),
                        want=("Global Acceptance_MALA",)),
    "hmc": case(CONT, dict(Sequential=".F.", HMC=".T.", Leapfrog_steps=3, N_HMC_sweeps=5,
                           Delta_t_Langevin_HMC="0.2d0"), want=("HMC Acceptance",)),
    "langevin": case(CONT, dict(Sequential=".F.", Langevin=".T.", Delta_t_Langevin_HMC="0.02d0",
                                Max_Force="5.d0"), want=("Langevin         Mean, Max",)),
    "walkers4-group": case(W4, accel=G4, want=(GROUP,)),
    "walkers4-group-ltau": case(W4, dict(Ltau=1), accel=G4, want=(GROUP,)),
    "walkers4-group-projector": case(W4, PROJ, accel=G4, want=(GROUP,)),
    "walkers4-delayed": case(W4, scheme="delayed", n_delay=4, accel=G4, want=(LOOP,)),
    "walkers4-submatrix": case(W4, scheme="submatrix", n_delay=4, accel=G4, want=(LOOP,)),
    "walkers4-loop": case(W4, model("Kondo", Lattice_type='"Bilayer_square"'), accel=G4, want=(LOOP,)),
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


def build(repo, commit, tree, log, jobs):
    os.makedirs(tree)
    if sh(f"git -C '{repo}' archive {commit} | tar xf - -C '{tree}'", repo, log) != 0:
        return False
    cmd = (". ./configure.sh GNU noMPI NO-INTERACTIVE > /dev/null && "
           f"export ALF_FLAGS_PROG=\"$ALF_FLAGS_PROG {STRICT}\" ALF_FLAGS_MODULES=\"$ALF_FLAGS_MODULES {STRICT}\" && "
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


BOX_START = re.compile(r"^\s*-+ DEVICE COVERAGE -+\s*$")
BOX_END = re.compile(r"^\s*-+\s*$")


def info_lines(p):
    """The lines of an info file that must be identical: no VARY lines, no DEVICE COVERAGE box (start line to closing line).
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


def differ(a, b, *, expect_rng=False):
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
                expected = info_lines(fa)
                if expect_rng:
                    expected = default_rng_info(expected)
                if expected != info_lines(fb):
                    out.append(f)
            elif not filecmp.cmp(fa, fb, shallow=False):
                out.append(f)
    return sorted(out)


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
        trees[tag] = os.path.join(work, tag)
        if not build(repo, commit, trees[tag], log, a.jobs):
            print(f"strict_s1: build of {tag} ({commit}) FAILED, see {log}")
            return 2
    src = os.path.join(trees["head"], "Scripts_and_Parameters_files", "Start")
    policy = "Prog/init/rng_selection_mod.F90"
    expect_rng = not os.path.isfile(os.path.join(trees["ref"], policy)) and os.path.isfile(os.path.join(trees["head"], policy))
    if expect_rng:
        print("strict_s1: requiring the exact fresh Fortran default report added in #368")
    bad = 0
    for name, (pars, accel, want) in CASES.items():
        runs = {}
        for tag in ("ref", "head"):
            d = os.path.join(work, "runs", tag, name)
            setup(src, d, pars, accel)
            rc = subprocess.call([os.path.join(trees[tag], "Prog", "ALF.out")], cwd=d,
                                 stdout=open(os.path.join(d, "stdout.txt"), "w"), stderr=subprocess.STDOUT)
            if rc != 0:
                print(f"strict_s1: {name} ({tag}) exited with {rc}, see {d}/stdout.txt")
                return 2
            info = open(os.path.join(d, "info"), errors="replace").read()
            for text in want:
                if text not in info:
                    print(f"strict_s1: {name} ({tag}) does not take its route: no '{text}' in {d}/info")
                    return 2
            runs[tag] = d
        diff = differ(runs["ref"], runs["head"], expect_rng=expect_rng)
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
