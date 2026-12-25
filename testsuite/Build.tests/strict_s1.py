#!/usr/bin/env python3
"""Strict-flag S1: byte comparison of short runs, reference commit against HEAD (docs/adr/0009, amendment 2026-12-05).

Both commits are built (GNU noMPI) with -fno-fast-math -ffp-contract=off appended to ALF_FLAGS_PROG and
ALF_FLAGS_MODULES, so the comparison does not depend on how -ffast-math contracts and reassociates moved code.
One short run per variant of the local update (standard, delayed, submatrix, auto) on Start (Hubbard), plus Kondo
(complex phase) with standard and delayed. Every output file must be byte-identical; in the info files lines with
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
# name: (model, Sequential_scheme or None, N_delay)
CASES = {
    "start-standard": ("hubbard", None, None),
    "start-delayed": ("hubbard", "delayed", 4),
    "start-submatrix": ("hubbard", "submatrix", 4),
    "start-auto": ("hubbard", "auto", 0),
    "kondo-standard": ("kondo", None, None),
    "kondo-delayed": ("kondo", "delayed", 3),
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


def setup(src, d, model, scheme, n_delay):
    shutil.copytree(src, d)
    p = os.path.join(d, "parameters")
    set_par(p, NSweep=4, NBin=2)
    if model == "kondo":
        set_par(p, ham_name='"Kondo"', Lattice_type='"Bilayer_square"', L1=4, L2=4, Beta="2.d0")
        open(p, "a").write(KONDO)
    if scheme:
        set_par(p, Accel_file='"accel"')
        open(os.path.join(d, "accel"), "w").write(f'&ACCEL\nSequential_scheme = "{scheme}"\nN_delay = {n_delay}\n/\n')


BOX_START = re.compile(r"^\s*-+ (?:DEVICE COVERAGE|SLOT KINDS) -+\s*$")
BOX_END = re.compile(r"^\s*-+\s*$")


def info_lines(p):
    """The lines of an info file that must be identical: no VARY lines, no DEVICE COVERAGE or SLOT KINDS box (start line to closing line).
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
    ap = argparse.ArgumentParser()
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
    for name, (model, scheme, nd) in CASES.items():
        runs = {}
        for tag in ("ref", "head"):
            d = os.path.join(work, "runs", tag, name)
            setup(src, d, model, scheme, nd)
            rc = subprocess.call([os.path.join(trees[tag], "Prog", "ALF.out")], cwd=d,
                                 stdout=open(os.path.join(d, "stdout.txt"), "w"), stderr=subprocess.STDOUT)
            if rc != 0:
                print(f"strict_s1: {name} ({tag}) exited with {rc}, see {d}/stdout.txt")
                return 2
            runs[tag] = d
        diff = differ(runs["ref"], runs["head"], expect_rng=expect_rng)
        print(f"  {name:16s} {'IDENTICAL' if not diff else 'DIFF ' + ' '.join(diff)}")
        bad += bool(diff)
    if bad and a.allow_change:
        print(f"strict_s1: {bad} case(s) differ, allowed (--allow-change)")
        return 0
    print(f"strict_s1: {bad} case(s) differ" if bad else "strict_s1: all cases byte-identical")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
