#!/usr/bin/env python3
"""Self-test of warp_release.py (KNOWN_ISSUES RG8): planted leftovers that `check` must name, a planted tree that `clean`
must turn into a clean one, and the guard cases that `clean` must refuse. The expected findings are written by hand.

    test_warp_release.py           planted cases (stand-in trees in a temporary folder; ctest `warp-release-selftest`)
    test_warp_release.py --tree    also the real tree (KNOWN_ISSUES RG6): the tracked files of this worktree (with
                                   their uncommitted edits) are copied to a temporary export, `clean` must end with
                                   "release check: clean" and the release gate's `clean` check must pass on the result

Only the command line of warp_release.py is used (the seam a maintainer uses). Exit status 1 on a failure."""
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "warp_release.py")
ROOT = os.path.dirname(HERE)
FAILED = []


def check(name, ok, what=""):
    print("%-62s %s %s" % (name, "ok" if ok else "FAIL", what))
    if not ok:
        FAILED.append(name)


def run(cmd, d):
    p = subprocess.run([sys.executable, SCRIPT, cmd, d], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def write(root, rel, text):
    p = os.path.join(root, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, "w").write(text)


def git(d, *args):
    return subprocess.run(["git", "-C", d] + list(args), capture_output=True, text=True)


def clean_tree(root):
    """the smallest tree that is already in release form"""
    write(root, "Prog/main.F90", "program main\nend program main\n")
    write(root, "ai/README.md", "# ALF Warp\n")
    write(root, "KNOWN_ISSUES.md", "# Known issues\n")
    write(root, "AGENTS.md", "# Instructions for AI assistants\n\nRead the directory `ai/` first, all of it (three short "
          "files): `ai/README.md` (what ALF Warp is, map, build and test),\n`ai/DESIGN.md` (the design choices) and "
          "`ai/AGENT_INSTRUCTIONS.md` (rules for changing code). Words are defined in\n`GLOSSARY.md`, decisions in "
          "`docs/adr/`, known bugs and limits in `KNOWN_ISSUES.md`.\n")
    write(root, "CLAUDE.md", "# CLAUDE.md\n\nRead `AGENTS.md`: it points to the AI guide in `ai/`.\n")


def planted_cases(tmp):
    # 1. a tree in release form: check is clean
    t = os.path.join(tmp, "clean")
    clean_tree(t)
    rc, out = run("check", t)
    check("check: a tree in release form is clean", rc == 0 and "release check: clean" in out, out.strip()[-80:])

    # 2. each leftover in a kept file is named, with file and line (cases written by hand)
    leftovers = [
        ("docs/notes.md", "see docs/ai/phase2/ROADMAP.md for the plan\n", "docs/notes.md:1: reference to removed docs/ai"),
        ("doc/a.md", "measured in the R&D night\n", "doc/a.md:1: process word 'R&D night'"),
        ("Prog/x.F90", "! option A of rd-night qr_bench.md\n", "Prog/x.F90:1: process word 'rd-night'"),
        ("doc/b.md", "run on the MacBook\n", "doc/b.md:1: private name or path 'MacBook'"),
        ("doc/c.md", "copy to ~/work/run1\n", "doc/c.md:1: private name or path '~/work/'"),
        ("doc/d.md", "as the steering said\n", "doc/d.md:1: process word 'steering'"),
        ("docs/ai/x.md", "note\n", "process file: docs/ai"),
        ("manager_tools/m.py", "x = 1\n", "process file: manager_tools"),
        ("doc/GPU_LEDGER_2.md", "x\n", "process file: doc/GPU_LEDGER_2.md"),
        ("doc/rd-night-notes.txt", "x\n", "process file: doc/rd-night-notes.txt"),
    ]
    for rel, text, want in leftovers:
        t = os.path.join(tmp, "left-" + rel.replace("/", "_"))
        clean_tree(t)
        write(t, rel, text)
        rc, out = run("check", t)
        check("check names: %s" % want[:46], rc == 1 and want in out, out.strip().splitlines()[0] if out else "")
    t = os.path.join(tmp, "ki-word")
    clean_tree(t)
    write(t, "KNOWN_ISSUES.md", "# Known issues\n\n| A | the owner wants it | fixed |\n")
    rc, out = run("check", t)
    check("check names a process word in KNOWN_ISSUES.md", rc == 1 and "KNOWN_ISSUES.md:3: process word 'owner'" in out)
    t = os.path.join(tmp, "dev-agents")
    clean_tree(t)
    write(t, "AGENTS.md", "# Development rules\n")
    rc, out = run("check", t)
    check("check names the development AGENTS.md", rc == 1 and "process file: AGENTS.md (development version)" in out)

    # 2b. REF_DATA (PR #116 nit): only the lines marked "# removed-path data" may name removed paths; an unmarked line
    # in the same file is a leftover, and clean rewrites it while it keeps the marked line
    t = os.path.join(tmp, "ref-data")
    clean_tree(t)
    write(t, "testsuite/Release.tests/release_gate.py", 'P = ("docs/ai/readability/*",)  # removed-path data\n'
          '# see docs/ai/phase2/ROADMAP.md\n')
    rc, out = run("check", t)
    check("check: an unmarked line of a REF_DATA file is a leftover", rc == 1 and
          "release_gate.py:2: reference to removed docs/ai" in out and "release_gate.py:1:" not in out, out.strip()[-160:])
    t = os.path.join(tmp, "ref-data-clean")
    clean_tree(t)
    cm = 'if(EXISTS "x/release_tools/t.py")  # removed-path data\n# notes in docs/ai/phase2/ROADMAP.md\n'
    write(t, "testsuite/Release.tests/CMakeLists.txt", cm)
    run("clean", t)
    cm2 = open(os.path.join(t, "testsuite/Release.tests/CMakeLists.txt")).read()
    check("clean: a REF_DATA file keeps the marked line, rewrites the rest", cm2.splitlines()[0] == cm.splitlines()[0]
          and "docs/ai" not in cm2.splitlines()[1], cm2.strip())

    # 3. clean turns a development tree (an export, outside git) into release form
    t = os.path.join(tmp, "dev")
    clean_tree(t)
    write(t, "AGENTS.md", "# Development rules\n")
    write(t, "docs/ai/phase2/ROADMAP.md", "plan\n")
    write(t, "manager_tools/tool.py", "x = 1\n")
    write(t, ".readability-notes/n.md", "n\n")
    write(t, "testsuite/x/HANDOFF.md", "h\n")
    write(t, "doc/README.md", "The plan: [roadmap](docs/ai/phase2/ROADMAP.md). Tolerances: docs/ai/phase2/GPU_TOLERANCE_RULE.md.\n")
    write(t, "KNOWN_ISSUES.md", "# Known issues\n\n"
          "| A | exception (owner, issue luisthremer/ALF#82, 2026-12-08) | open |\n"
          "| B | ticket #84: owner wants it fixed before the tag | fixed |\n"
          "| C | measured in the R&D night on the MacBook, spec #82 | open |\n")
    rc, out = run("clean", t)
    check("clean: a development tree ends clean", rc == 0 and "release check: clean" in out, out.strip()[-300:])
    check("clean: process files removed", not any(os.path.exists(os.path.join(t, p)) for p in
          ("docs/ai", "manager_tools", ".readability-notes", "testsuite/x/HANDOFF.md")))
    check("clean: the short AGENTS.md written", open(os.path.join(t, "AGENTS.md")).read().startswith(
        "# Instructions for AI assistants"))
    readme = open(os.path.join(t, "doc/README.md")).read()
    check("clean: references rewritten", readme == "The plan: roadmap (development notes (not in this release)). "
          "Tolerances: docs/gpu-tolerance-rule.md.\n", readme)
    ki = open(os.path.join(t, "KNOWN_ISSUES.md")).read()
    ok = ("(maintainers, issue luisthremer/ALF#82, 2026-12-08)" in ki and "issue luisthremer/ALF#84: the maintainers want "
          "it fixed" in ki and "2026-12-06 R&D run on a laptop, issue luisthremer/ALF#82" in ki)
    check("clean: KNOWN_ISSUES words rewritten", ok, "" if ok else ki)
    rc, out = run("clean", t)
    check("clean: a second clean changes nothing", rc == 0 and open(os.path.join(t, "KNOWN_ISSUES.md")).read() == ki)

    # 4. guard: clean refuses everything but an export or a clean release/* worktree, and deletes nothing then
    t = os.path.join(tmp, "notalf")
    os.makedirs(t)
    write(t, "docs/ai/x.md", "x\n")
    rc, out = run("clean", t)
    check("guard: not an ALF root is refused", rc != 0 and "not the root of an ALF tree" in out
          and os.path.exists(os.path.join(t, "docs/ai/x.md")))
    t = os.path.join(tmp, "repo")
    clean_tree(t)
    write(t, "docs/ai/x.md", "x\n")
    git(t, "init", "-q", "-b", "Code-modularity-GPU-luis")
    git(t, "add", "-A")
    git(t, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "x")
    rc, out = run("clean", t)
    check("guard: the development branch is refused", rc != 0 and "clean runs only on a release/* branch" in out
          and os.path.exists(os.path.join(t, "docs/ai/x.md")), out.strip()[-80:])
    sub = os.path.join(t, "sub")
    clean_tree(sub)
    rc, out = run("clean", sub)
    check("guard: a folder inside a git tree is refused", rc != 0 and "lies inside the git tree" in out)
    shutil.rmtree(sub)
    git(t, "checkout", "-q", "-b", "release/warp-1.0")
    write(t, "extra.md", "x\n")
    rc, out = run("clean", t)
    check("guard: uncommitted files on release/* are refused", rc != 0 and "uncommitted changes" in out
          and os.path.exists(os.path.join(t, "docs/ai/x.md")))
    os.remove(os.path.join(t, "extra.md"))
    rc, out = run("clean", t)
    check("guard: a clean release/* worktree is cleaned", rc == 0 and not os.path.exists(os.path.join(t, "docs/ai")),
          out.strip()[-80:])


def real_tree(tmp):
    """KNOWN_ISSUES RG6: an export of this tree must be clean after `clean`, by this script and by the release gate"""
    files = git(ROOT, "ls-files", "-z")
    if files.returncode != 0:
        check("tree: git ls-files", False, files.stderr.strip())
        return
    exp = os.path.join(tmp, "export")
    for rel in files.stdout.split("\0"):
        src = os.path.join(ROOT, rel)
        if rel and os.path.isfile(src) and not os.path.islink(src):
            os.makedirs(os.path.dirname(os.path.join(exp, rel)), exist_ok=True)
            shutil.copy2(src, os.path.join(exp, rel))
    rc, out = run("clean", exp)
    check("tree: clean of an export ends clean (RG6)", rc == 0 and "release check: clean" in out,
          "\n" + out.strip() if rc else "")
    gate = os.path.join(exp, "testsuite", "Release.tests", "release_gate.py")
    if not os.path.isfile(gate):
        return
    res = os.path.join(tmp, "gate-results")
    p = subprocess.run([sys.executable, gate, "clean", "--tree", exp, "--results", res, "--label", "export"],
                       capture_output=True, text=True)
    r = [json.load(open(os.path.join(res, f))) for f in os.listdir(res)] if os.path.isdir(res) else []
    check("tree: the release gate's clean check passes on the export", len(r) == 1 and r[0].get("passed") is True,
          (p.stdout + p.stderr).strip()[-300:])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        planted_cases(tmp)
        if "--tree" in sys.argv[1:]:
            real_tree(tmp)
    print("FAILED: %d" % len(FAILED))
    sys.exit(1 if FAILED else 0)
