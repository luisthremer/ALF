#!/usr/bin/env python3
"""Turn a copy of the development branch into the release form of ALF Warp, and check that a tree is in that form.

    warp_release.py clean DIR    remove the development-process files, write the short root AGENTS.md / CLAUDE.md,
                                 rewrite process words in KNOWN_ISSUES.md and references to removed files
    warp_release.py check DIR    list every development-process file or reference left; exit code 1 if there is one

DIR is the root of an ALF tree: a `git archive` export outside any git repository, or the root of a worktree on a
`release/*` branch with no uncommitted change (made from the development branch; commit the result with `git add -A`).
`clean` refuses everything else, and refuses when a git call fails (fail closed), so it cannot delete files on a
development branch. On an export `clean` is idempotent; `check` after `clean` must print "release check: clean".

`check` reports: process files (REMOVE, PROCESS_NAME), references to removed files (also in the form `<branch>:<path>`),
process words in KNOWN_ISSUES.md and `ai/` (PROCESS_WORD), and in every kept text file private machine names and
internal paths (PRIVATE) and process words (PROCESS_WORD_ALL), except the upstream files in TREE_EXEMPT.

What is removed (development-process files): the agent notes and phase documents (`docs/ai/`), the agent definitions
(`docs/agents/`, the development AGENTS.md / CLAUDE.md), the manager tools (`manager_tools/`), the GPU ledger and the
job wrappers for the developers' machines (`testsuite/GPU.tests/replay_*.sbatch`), correspondence, and this directory.
Any file whose name looks like a ledger, hand-over, brief, state or status file, manager note, R&D-night note or ticket
note is removed too (PROCESS_NAME), so a
new note added on the development branch does not slip through. Kept: code, tests, ADRs, GLOSSARY.md, KNOWN_ISSUES.md,
machine files and job scripts, the user documentation, and the AI guide `ai/`.

Planted cases (each leftover and each refused guard case): `test_warp_release.py` (ctest `warp-release-selftest`);
`test_warp_release.py --tree` also cleans an export of this tree and runs the release gate's `clean` check on it.

For the next release (Warp 1.1): run `clean` on a fresh copy, then `check`. If `check` names a new file, add it to
REMOVE (or a pattern to PROCESS_NAME); if it names a process word in KNOWN_ISSUES.md, add a line to KI_REWRITES; if it
names a reference to a removed file in a source file (Fortran, C) or a private name or process word in a kept file, fix
that comment on the development branch (point it at a kept file, or say it neutrally: "decision <date>").
"""
import os, re, shutil, subprocess, sys

DEV_BRANCH = "Code-modularity-GPU-luis"   # a reference written as `<branch>:<path>` is a leftover too

# Paths (files or directories) relative to the root that are removed.
REMOVE = [
    "AGENTS.md", "CLAUDE.md",                      # replaced by the short versions below
    "docs/ai", "docs/agents", "manager_tools", "release_tools",
    "docs/benchmarks/sng2/ANSWER_FAKHER.txt",
    "docs/benchmarks/warp_baseline",               # timing campaign with harness scripts for our machines (#42)
    "testsuite/GPU.tests/replay_helma.sbatch", "testsuite/GPU.tests/replay_smuc2.sbatch",
    ".claude", ".readability-notes", ".handoff", "bughunt",
]
# File or directory names (anywhere) that mark a development-process file.
PROCESS_NAME = re.compile(r"(?i)(ledger|handoff|hand-over|grill|brief|state_log|^state\.md$|ticket|^ideas\.md$|"
                          r"^questions\.md$|\.sbatch$|^report\.md$|_report\.md$|^\.claude$|^agents?$|manager|"
                          r"status|rd[-_ ]?night|steering|session)")
# Directories that are never scanned (not part of the tree, or build output).
SKIP_PATHS = {".git", "testsuite/tests", "HDF5"}

ROOT_FILES = {
    "AGENTS.md": """# Instructions for AI assistants

Read the directory `ai/` first, all of it (three short files): `ai/README.md` (what ALF Warp is, map, build and test),
`ai/DESIGN.md` (the design choices) and `ai/AGENT_INSTRUCTIONS.md` (rules for changing code). Words are defined in
`GLOSSARY.md`, decisions in `docs/adr/`, known bugs and limits in `KNOWN_ISSUES.md`.
""",
    "CLAUDE.md": """# CLAUDE.md

Read `AGENTS.md`: it points to the AI guide in `ai/`.
""",
}

# References to removed files: a path that contains one of these parts.
REMOVED_REF = re.compile(r"(?P<q>%s:)?(?P<p>(?:\.\./)*(?:[\w.-]+/)*(?:docs/ai|docs/agents|manager_tools|\.readability-notes|"
                         r"release_tools|docs/benchmarks/warp_baseline)(?:/[\w.#-]+)*/?|(?:[\w.-]+/)*(?:replay_helma\.sbatch|replay_smuc2\.sbatch|"
                         r"ANSWER_FAKHER\.txt|GPU_LEDGER\.md))" % re.escape(DEV_BRANCH))
# Removed documents whose content the AI guide carries; any other reference is qualified with the development branch.
REF_MAP = {
    "docs/ai/phase2/GPU_TOLERANCE_RULE.md": "docs/gpu-tolerance-rule.md",
    "docs/ai/phase2/GPU_SCHEME_RULE.md": "ai/DESIGN.md",
    "docs/ai/phase2/p25_runs/p25_run.py": "testsuite/GPU.tests/gpu_cases.py",
    "docs/ai/phase2/p26_runs/tempering/cases_tempering.py": "testsuite/GPU.tests/tempering_cases.py",
    "docs/ai/phase2/p26_runs/tempering": "testsuite/GPU.tests/tempering_cases.py",
    "docs/ai/readability/notes/slots.md": "ai/DESIGN.md",
    "docs/ai/EXPERIMENT_PROTOCOL.md": "ai/DESIGN.md",
    "docs/ai/DESIGN_PRINCIPLES.md": "ai/DESIGN.md",
    "docs/ai/CODEMAP.md": "ai/README.md",
}
# Files whose references are rewritten by `clean`; in source files they must be fixed on the development branch
# (a rewrite could break a line-length limit).
SOURCE_EXT = (".f90", ".f", ".inc", ".c", ".cpp", ".h", ".hpp", ".cu")
TEXT_EXT = (".md", ".txt", ".py", ".sh", ".yml", ".yaml", ".cmake", ".tex", ".json", ".in") + SOURCE_EXT
TEXT_NAMES = ("CMakeLists.txt", "Makefile", "README", "parameters", "seeds")

# Process words in KNOWN_ISSUES.md, rewritten for outside readers. Applied in order; specific phrases first.
KI_REWRITES = [
    (r"New findings of the bug hunt \(docs/ai/phase2/ROADMAP\.md, P2\.8\) are added here first\.",
     "New findings are added here first. Labels such as \"phase P2.4\" name the development phases of the GPU line;\n"
     "issue numbers refer to the fork luisthremer/ALF unless an entry names ALF-QMC/ALF."),
    (r"\bThe\s+claude-bughunter plugin was not available in the session that ran this", "No automated bug-hunt tool was used"),
    (r"\bthe owner decides\b", "the maintainers decide"),
    (r"\bthe R&D night's\b", "the 2026-12-06 R&D run's"),
    (r"\(owner rule 2026-11-26, AGENTS\.md \"Working mode\"\)", "(project rule since 2026-11-26)"),
    (r"hunter agents A \(input handling, Claude-BugHunter method\)", "bug-hunt passes A (input handling)"),
    (r"re-checked by the main session", "re-checked by hand"),
    (r"hunter scratch files", "scratch files of the passes"),
    (r"\bhunter ([A-D])\b", r"pass \1"),
    (r"the claude-bughunter plugin was not available in the session that ran this", "no automated bug-hunt tool was used"),
    (r"the claude-bughunter plugin \(P2\.8\.8, needs the\s+owner to switch it on\)", "an automated bug-hunt tool (not available)"),
    (r"side-session notes of the G2 session", "development notes of the G2 investigation"),
    (r"the manager tells the vendor sessions", "the maintainers tell the developers of each backend"),
    (r"\bmanager's estimate\b", "maintainers' estimate"),
    (r"\bmanager check\b", "maintainers' check"),
    (r"\(manager, ", "(maintainers, "),
    (r"\bmanager\b", "maintainers"),
    (r"\bby steering\b", "by the maintainers"),
    (r"\bsteering (\d{4}-\d\d-\d\d)", r"maintainers \1"),
    (r"\(owner, ", "(maintainers, "),
    (r"\bowner wants\b", "the maintainers want"),
    (r"\bthe owner's\b", "the maintainers'"),
    (r"\bowner's\b", "maintainers'"),
    (r"\bthe owner\b", "the maintainers"),
    (r"\bOwner decision\b", "Maintainers' decision"),
    (r"\bowner decision\b", "maintainers' decision"),
    (r"\bowner goal\b", "goal"),
    (r"\bowner(?= \d{4}-\d\d-\d\d|, \d{4}-\d\d-\d\d)", "maintainers"),
    (r"\bR&D night\b", "2026-12-06 R&D run"),
    (r"\brd-night\b", "2026-12-06 R&D run"),
    (r"\bthe MacBook\b", "a laptop"),
    (r"\bMacBook\b", "laptop"),
    (r"\b[Tt]icket (?:luisthremer/)?ALF#(\d+)", r"issue luisthremer/ALF#\1"),
    (r"\b[Tt]ickets? #(\d+)", r"issue luisthremer/ALF#\1"),
    (r"\b[Ss]pec #(\d+)", r"issue luisthremer/ALF#\1"),
    (r" Data on melmac: `~/work/lforces_check`, `S_seq_\*` against `A_fix_\*`", ""),
    (r"\bmelmac\b", "the Linux workstation"),
    (r"(?<!phase )(?<![\w.])(P2\.\d+(?:\.\d+)?)", r"phase \1"),
]
# Words that must not be left in the files read by outside readers (KNOWN_ISSUES.md and ai/).
PROCESS_WORD = re.compile(r"(?i)\b(owner|owner's|steering|manager|managers|sessions?|subagents?|agents?|claude|hunters?|"
                          r"tickets?|melmac|nividia|ledger|handoff|worktree|whiteboard|progress page|grill\w*|mandate|"
                          r"spec #\d+|R&D night)\b|(?<!phase )(?<![\w.])P2\.\d")
WORD_ALLOW = re.compile(r"owner array")   # a technical term (the program unit that owns a device array)

# Every kept text file: private machine and host names, internal paths, and process words. Files of upstream ALF that
# carry the paths of their authors' machines, and the list of forbidden names in the vendor-name check, are exempt.
PRIVATE = re.compile(r"(?i)\b(nividia|melmac|alf-gpu)\b|~/work/|/Users/luis\b|/Users/[^/\s]+/(Documents|Library)/|"
                     r"macbook|side-session|\.readability-notes")
PROCESS_WORD_ALL = re.compile(r"(?i)\b(steering|subagents?|grill\w*|mandate|whiteboard|R&D night|rd-night|"
                              r"owner,? \d{4}-\d\d-\d\d|owner decision|owner's (name|decision)|"
                              r"accepted by the owner|claude\b(?!\.md))")
TREE_EXEMPT = re.compile(r"^(CHANGELOG\.md|LICENSE|LICENSES/.*|license\..*|.*\.bib|Documentation/Figures/.*|"
                         r"Scripts_and_Parameters_files/Start_chain\.c)$")
TREE_LINE_EXEMPT = {("testsuite/Build.tests/check_vendor_names.py", "melmac"),   # the lists of names they forbid
                    ("testsuite/Release.tests/release_gate.py", "PROCESS_PATHS = ("),
                    ("testsuite/Release.tests/release_gate.py", "PROCESS_MARKERS = (")}
# lines that name removed paths as data (the release gate's list of process paths and its planted ledger file; the ctest
# entry of this script's self-test, guarded by EXISTS): file -> the comment that marks each such line; only the marked
# lines are neither rewritten nor leftovers
REF_DATA = {"testsuite/Release.tests/release_gate.py": "# removed-path data",
            "testsuite/Release.tests/CMakeLists.txt": "# removed-path data"}


def files(root):
    for d, dirs, fs in os.walk(root):
        rel = os.path.relpath(d, root)
        dirs[:] = sorted(x for x in dirs if x != ".git" and os.path.normpath(os.path.join(rel, x)) not in SKIP_PATHS)
        for f in sorted(fs):
            yield os.path.normpath(os.path.join(rel, f))
        for x in dirs:
            yield os.path.normpath(os.path.join(rel, x)) + "/"


def is_text(path):
    b = os.path.basename(path)
    return path.lower().endswith(TEXT_EXT) or b in TEXT_NAMES or b.startswith(("Accel_", "Jobfile", "Debug_"))


def process_files(root):
    """Development-process files and directories present under root."""
    found = [p for p in REMOVE if os.path.lexists(os.path.join(root, p)) and p not in ROOT_FILES]
    for p in ROOT_FILES:
        q = os.path.join(root, p)
        if os.path.exists(q) and open(q).read() != ROOT_FILES[p]:
            found.append(p + " (development version)")
    for p in files(root):
        if any(p.rstrip("/") == r or p.startswith(r + "/") for r in REMOVE):
            continue
        if PROCESS_NAME.search(os.path.basename(p.rstrip("/"))):
            found.append(p)
    return found


NOT_SHIPPED = "development notes (not in this release)"


def target(path):
    p = re.sub(r"^(\.\./)+", "", path).rstrip("/")
    return REF_MAP.get(p, NOT_SHIPPED)


def rewrite_refs(text):
    """Markdown links to removed files become plain text; a reference to a removed file becomes its in-tree
    replacement (REF_MAP) or the words NOT_SHIPPED."""
    def link(m):
        label, p = m.group(1), m.group(2)
        t = target(p)
        return "`%s`" % t if label.strip("`") == re.sub(r"^(\.\./)+", "", p) else "%s (`%s`)" % (label, t)
    text = re.sub(r"\[([^\]]*)\]\(((?:\.\./)*(?:docs/ai|docs/agents|manager_tools)/[^)\s]*)\)", link, text)
    def ref(m):
        if m.group("q"):
            return m.group(0)
        p = m.group("p")
        core = p.rstrip(".")                  # a sentence's full stop is not part of the path
        return target(core) + p[len(core):]
    return REMOVED_REF.sub(ref, text).replace("`%s`" % NOT_SHIPPED, NOT_SHIPPED)


def read(path):
    try:
        return open(path, encoding="utf-8").read()
    except (UnicodeDecodeError, OSError):
        return None


def refs_left(root):
    out = []
    for p in files(root):
        if p.endswith("/") or not is_text(p):
            continue
        t = read(os.path.join(root, p))
        if t is None:
            continue
        for n, line in enumerate(t.splitlines(), 1):
            if p in REF_DATA and REF_DATA[p] in line:
                continue
            for m in REMOVED_REF.finditer(line):
                out.append("%s:%d: reference to removed %s" % (p, n, m.group(0)))
    return out


def words_left(root):
    out = []
    paths = ["KNOWN_ISSUES.md"] + ["ai/" + f for f in sorted(os.listdir(os.path.join(root, "ai")))] \
        if os.path.isdir(os.path.join(root, "ai")) else ["KNOWN_ISSUES.md"]
    for p in paths:
        t = read(os.path.join(root, p))
        if t is None:
            out.append("%s: missing" % p)
            continue
        for n, line in enumerate(t.splitlines(), 1):
            line = WORD_ALLOW.sub("", line)
            for m in PROCESS_WORD.finditer(line):
                out.append("%s:%d: process word '%s'" % (p, n, m.group(0)))
    return out


def tree_left(root):
    """private names, internal paths and process words in every kept text file"""
    out = []
    for p in files(root):
        if p.endswith("/") or not is_text(p) or TREE_EXEMPT.match(p) or p in ROOT_FILES:
            continue
        t = read(os.path.join(root, p))
        if t is None:
            continue
        for n, line in enumerate(t.splitlines(), 1):
            if any(p == f and w in line for f, w in TREE_LINE_EXEMPT):
                continue
            for m in PRIVATE.finditer(line):
                out.append("%s:%d: private name or path '%s'" % (p, n, m.group(0)))
            for m in PROCESS_WORD_ALL.finditer(line):
                out.append("%s:%d: process word '%s'" % (p, n, m.group(0)))
    return out


def check(root):
    bad = ["process file: " + p for p in process_files(root)] + refs_left(root) + words_left(root) + tree_left(root)
    if not os.path.isfile(os.path.join(root, "ai", "README.md")):
        bad.append("ai/README.md missing (the AI guide)")
    for line in bad:
        print(line)
    print("release check: %s" % ("clean" if not bad else "%d finding(s)" % len(bad)))
    return 1 if bad else 0


def git(root, *args):
    try:
        return subprocess.run(["git", "-C", root] + list(args), capture_output=True, text=True)
    except OSError as e:                  # no git: treated like a failing git call
        return subprocess.CompletedProcess(args, 127, "", str(e))


def guard(root):
    """clean runs only on an export outside any git repository, or on the root of a clean release/* worktree.
    Anything else, including a failing git call (for example "dubious ownership"), refuses the run."""
    if not os.path.isfile(os.path.join(root, "Prog", "main.F90")):
        sys.exit("error: %s is not the root of an ALF tree" % root)
    r = git(root, "rev-parse", "--show-toplevel")
    if r.returncode != 0:
        if not os.path.lexists(os.path.join(root, ".git")) and "not a git repository" in r.stderr.lower():
            return                        # an export: nothing of git to protect
        sys.exit("error: git failed in %s (%s); refusing to clean" % (root, r.stderr.strip() or r.returncode))
    if os.path.realpath(r.stdout.strip()) != os.path.realpath(root):
        sys.exit("error: %s lies inside the git tree %s; export it outside any repository" % (root, r.stdout.strip()))
    b = git(root, "rev-parse", "--abbrev-ref", "HEAD")
    if b.returncode != 0:
        sys.exit("error: git failed in %s (%s); refusing to clean" % (root, b.stderr.strip()))
    branch = b.stdout.strip()
    if not branch.startswith("release/"):
        sys.exit("error: %s is a git worktree on branch %s; clean runs only on a release/* branch or on an export"
                 % (root, branch))
    st = git(root, "status", "--porcelain")
    if st.returncode != 0:
        sys.exit("error: git status failed in %s (%s); refusing to clean" % (root, st.stderr.strip()))
    if st.stdout.strip():
        sys.exit("error: %s has uncommitted changes or untracked files; commit or remove them first:\n%s"
                 % (root, st.stdout.rstrip()))


def clean(root):
    guard(root)
    for p in REMOVE:
        q = os.path.join(root, p)
        if os.path.isdir(q) and not os.path.islink(q):
            shutil.rmtree(q)
        elif os.path.lexists(q):
            os.remove(q)
    for p in process_files(root):        # files named like process files elsewhere in the tree
        q = os.path.join(root, p.rstrip("/"))
        if os.path.isdir(q):
            shutil.rmtree(q)
        elif os.path.lexists(q) and p not in ROOT_FILES:
            os.remove(q)
    for p, text in ROOT_FILES.items():
        open(os.path.join(root, p), "w").write(text)
    ki = os.path.join(root, "KNOWN_ISSUES.md")
    t = read(ki)
    for pat, rep in KI_REWRITES:
        t = re.sub(pat, rep, t)
    open(ki, "w").write(t)
    for p in files(root):
        if p.endswith("/") or not is_text(p) or p.lower().endswith(SOURCE_EXT):
            continue
        q = os.path.join(root, p)
        t = read(q)
        if t is not None:
            n = rewrite_refs(t) if p not in REF_DATA else "".join(
                x if REF_DATA[p] in x else rewrite_refs(x) for x in t.splitlines(keepends=True))
            if n != t:
                open(q, "w").write(n)
    return check(root)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("clean", "check"):
        sys.exit(__doc__)
    sys.exit((clean if sys.argv[1] == "clean" else check)(os.path.abspath(sys.argv[2])))
