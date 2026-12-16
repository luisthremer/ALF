#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Keep the documentation for developers and AI agents to a fixed set of files (luisthremer/ALF#318, #314).

Why: rule and guide files multiplied and went stale. This check makes a new file a visible decision.
Rules:
  1. Every Markdown file of the repository (.md, .markdown, .mdx) is one of:
       - a file on the list DOCS below;
       - a folder README (README.md) outside the repository root and outside docs/, or a prompt in .agents/prompts/;
       - a file under one of the RECORD_TREES (history, decision records, the LaTeX documentation, licences) or a
         skill file (.agents/skills/<name>/SKILL.md, .agents/skills/<name>/references/...).
     Anything else fails: put the text into a file that exists, or change DOCS in the same commit (the maintainer
     decides). The folder ai/ must not come back.
  2. Every file of DOCS exists, and every link in .claude/skills/ points to a skill folder that exists.
  3. Every relative link of a DOCS file points to something that exists (not checked in LINKS_NOT_CHECKED: records
     whose old links are history; fenced code blocks are skipped).
  4. In the files of PATH_CHECKED, a back-ticked path that starts with a tracked top-level folder exists (paths with a
     placeholder such as <Name> or * are skipped; names listed in ABSENT_ON_PURPOSE too).
  5. AGENTS.md is at most MAX_AGENTS_BYTES bytes up to its last section "## Code Review Rules" (the rules every
     session loads) and MAX_AGENTS_TOTAL bytes in all, and has exactly one line "**Integration branch:**".
Usage: check_ai_docs.py [repo-root]. Prints the violations and exits 1 if there is one. Works without git (a tree
from `git archive`): then it walks the folder.
"""
import os
import re
import subprocess
import sys

# The fixed list. Adding a file here is a decision of the maintainer, not a routine edit.
DOCS = (
    "README.md", "CHANGELOG.md", "AGENTS.md",
    ".github/CONTRIBUTING.md", ".github/CODE_OF_CONDUCT.md",
    ".claude/CLAUDE.md",
    "docs/GLOSSARY.md", "docs/KNOWN_ISSUES.md", "docs/CODING_CONVENTIONS.md",
    "docs/WARP_ALPHA.md", "docs/gpu-tolerance-rule.md",
    "docs/ai/WORKFLOW.md", "docs/ai/WHERE.md", "docs/ai/DESIGN.md", "docs/ai/CODEMAP.md",
    "docs/ai/EXPERIMENT_PROTOCOL.md", "docs/ai/OPTIMIZATION.md", "docs/ai/LESSONS.md", "docs/ai/LEVERAGES.md",
    "docs/ai/codemap/engine.md", "docs/ai/codemap/accelerate.md", "docs/ai/codemap/model.md", "docs/ai/codemap/build.md",
    "docs/agents/issue-tracker.md", "docs/agents/triage-labels.md", "docs/agents/domain.md",
    "docs/security/threat-model.md",
    "testsuite/AUDIT.md",
)
# Trees where Markdown is free: history and records, the user documentation, licence texts. Do not add a tree for
# new rules or guides.
RECORD_TREES = ("docs/archive/", "docs/adr/", "docs/ai/phase2/", "docs/ai/readability/", "docs/benchmarks/",
                "Documentation/", "LICENSES/")
SKILLS_DIR = ".agents/skills"
SKILL_LINKS = ".claude/skills"
PROMPTS_DIR = ".agents/prompts"      # one Markdown file per prompt (.agents/README.md)
MARKDOWN = (".md", ".markdown", ".mdx")
SKIP_DIRS = {".git", "build", ".scratch", "node_modules", "__pycache__"}
SKIP_TREES = ("testsuite/tests/", "Libraries/HDF5/")      # build output, not tracked
# Records on the list whose old links are history.
LINKS_NOT_CHECKED = ("CHANGELOG.md", "docs/KNOWN_ISSUES.md", "docs/ai/LESSONS.md", "docs/ai/LEVERAGES.md",
                     "docs/WARP_ALPHA.md", "testsuite/AUDIT.md")
PATH_CHECKED = ("AGENTS.md", "docs/ai/WORKFLOW.md", "docs/ai/WHERE.md", ".agents/README.md")
TOP = ("Prog/", "Libraries/", "Analysis/", "testsuite/", "tools/", "docs/", "Scripts_and_Parameters_files/",
       "Documentation/", ".agents/", ".claude/", ".codex/", ".github/")
# Named in the text because they do not exist (or are not tracked).
ABSENT_ON_PURPOSE = ("Prog/gpu", "testsuite/tests", ".scratch/", ".scratch/HANDOFF.md", ".agents/local.toml",
                     ".claude/settings.local.json")
MAX_AGENTS_BYTES = 8192          # the rules every session loads: AGENTS.md up to REVIEW_HEADING
MAX_AGENTS_TOTAL = 16384         # the whole file, with the review rules
REVIEW_HEADING = "## Code Review Rules"   # the heading the Codex pull-request review reads; keep it last

# [text](target), [text](<target>), [text](target "title"); the anchor is dropped
LINK = re.compile(r"\]\(\s*<?([^)\s>#]+)>?(?:#[^)\s>]*)?>?(?:\s+(?:\"[^\"]*\"|'[^']*'))?\s*\)")
TICK = re.compile(r"`([^`\s]+)`")


def all_files(root):
    """Tracked and untracked-but-not-ignored files; without git, every file of the folder."""
    try:
        # -z: the names as they are (without it git quotes a name with a non-ASCII letter, and the file is not seen)
        out = subprocess.run(["git", "-C", root, "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
                             capture_output=True, check=True).stdout.decode("utf-8", errors="surrogateescape")
        files = [f for f in out.split("\0") if f and os.path.lexists(os.path.join(root, f))]
        if files:
            return files
    except (OSError, subprocess.CalledProcessError):
        pass
    files = []
    for d, dirs, names in os.walk(root):
        dirs[:] = [x for x in dirs if x not in SKIP_DIRS]
        for f in names:
            files.append(os.path.relpath(os.path.join(d, f), root).replace(os.sep, "/"))
    return files


def text_lines(path):
    """(line number, line) outside fenced code blocks."""
    fenced = False
    for n, line in enumerate(open(path, encoding="utf-8", errors="replace").read().split("\n"), 1):
        if line.lstrip().startswith("```"):
            fenced = not fenced
            continue
        if not fenced:
            yield n, line


def not_allowed(f):
    """Why the file f (path relative to the repository root, with /) may not exist; '' if it may (rule 1)."""
    if f == "ai" or f.startswith("ai/"):
        return "the folder ai/ was merged into AGENTS.md and docs/ai/; do not bring it back"
    if not f.lower().endswith(MARKDOWN):
        return ""
    if f in DOCS or f.startswith(RECORD_TREES) or f.startswith(PROMPTS_DIR + "/"):
        return ""
    if f.startswith(SKILLS_DIR + "/"):
        parts = f.split("/")
        if len(parts) >= 4 and (parts[3] == "SKILL.md" or parts[3] == "references"):
            return ""
        return f"under {SKILLS_DIR}/ only <skill>/SKILL.md and <skill>/references/ are allowed"
    if os.path.basename(f) == "README.md" and "/" in f and not f.startswith("docs/"):
        return ""
    return "not on the list DOCS of check_ai_docs.py (put the text into an existing file)"


def violations(root):
    """every broken rule of the tree at root, one line each"""
    bad = []
    files = [f for f in all_files(root) if not f.startswith(SKIP_TREES)]

    for f in sorted(files):
        why = not_allowed(f)
        if why:
            bad.append(f"{f}: {why}")
    for f in DOCS:
        if not os.path.isfile(os.path.join(root, f)):
            bad.append(f"{f}: on the list DOCS but missing")
    links = os.path.join(root, SKILL_LINKS)
    if os.path.isdir(links):
        for name in sorted(os.listdir(links)):
            if not os.path.isfile(os.path.join(links, name, "SKILL.md")):
                bad.append(f"{SKILL_LINKS}/{name}: no SKILL.md behind it (link to {SKILLS_DIR}/{name})")

    for f in DOCS:
        path = os.path.join(root, f)
        if not os.path.isfile(path):
            continue
        for n, line in text_lines(path):
            if f not in LINKS_NOT_CHECKED:
                for m in LINK.finditer(line):
                    t = m.group(1)
                    if re.match(r"[a-zA-Z][a-zA-Z0-9+.-]*:", t) or t.startswith("/"):
                        continue
                    if not os.path.exists(os.path.normpath(os.path.join(os.path.dirname(path), t))):
                        bad.append(f"{f}:{n}: link to {t} does not resolve")
            if f in PATH_CHECKED:
                for m in TICK.finditer(line):
                    t = m.group(1).rstrip(".,;:)")
                    if not t.startswith(TOP) or re.search(r"[<>*#$]|\.\.\.", t) or t in ABSENT_ON_PURPOSE:
                        continue
                    t = t.split(":")[0]
                    if not os.path.exists(os.path.join(root, t)):
                        bad.append(f"{f}:{n}: path `{t}` does not exist")

    agents = os.path.join(root, "AGENTS.md")
    if os.path.isfile(agents):
        raw = open(agents, "rb").read()
        cut = raw.find(REVIEW_HEADING.encode())
        head = len(raw) if cut < 0 else cut
        if head > MAX_AGENTS_BYTES:
            bad.append(f"AGENTS.md: {head} bytes before '{REVIEW_HEADING}', limit {MAX_AGENTS_BYTES} "
                       "(move detail into a linked file)")
        if len(raw) > MAX_AGENTS_TOTAL:
            bad.append(f"AGENTS.md: {len(raw)} bytes, limit {MAX_AGENTS_TOTAL} with the review rules")
        if cut >= 0 and b"\n## " in raw[cut + 4:]:
            bad.append(f"AGENTS.md: '{REVIEW_HEADING}' must be the last section")
        lines = [x for x in open(agents, encoding="utf-8").read().split("\n") if x.startswith("**Integration branch:**")]
        if len(lines) != 1:
            bad.append(f"AGENTS.md: {len(lines)} lines start with '**Integration branch:**', exactly one is needed")
    return bad


def main():
    bad = violations(sys.argv[1] if len(sys.argv) > 1 else ".")
    for b in bad:
        print(b)
    print(f"check_ai_docs: {len(DOCS)} listed files, {len(bad)} violation(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
