#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Keep the documentation for developers and AI agents to a fixed set of files (luisthremer/ALF#318, #314).

Why: rule and guide files multiplied and went stale. This check makes a new file a visible decision.
Rules:
  1. In the watched places (repository root, .github/, .agents/, .claude/, .codex/, docs/ top level, docs/ai/ top
     level, docs/ai/codemap/, docs/agents/) every Markdown file is on the list DOCS below. A file that is not on the
     list fails: put the text into a file that exists, or change DOCS in the same commit (the maintainer decides).
  2. Every file of DOCS exists.
  3. Every relative link of a DOCS file points to something that exists.
  4. In AGENTS.md and the files of PATH_CHECKED, a back-ticked path that starts with a tracked top-level folder exists
     (paths with a placeholder such as <Name> or * are skipped; names listed in ABSENT_ON_PURPOSE too).
  5. AGENTS.md is at most MAX_AGENTS_BYTES bytes and has exactly one line "**Integration branch:**".
Records (docs/KNOWN_ISSUES.md, docs/archive/, docs/adr/, the phase folders under docs/ai/) are not link-checked here.
Usage: check_ai_docs.py [repo-root]. Prints the violations and exits 1 if there is one.
"""
import os
import re
import sys

# The fixed list. Adding a file here is a decision of the maintainer, not a routine edit.
DOCS = (
    "README.md", "CHANGELOG.md", "AGENTS.md",
    ".github/CONTRIBUTING.md", ".github/CODE_OF_CONDUCT.md",
    ".agents/README.md", ".agents/prompts/README.md", ".claude/CLAUDE.md",
    "docs/GLOSSARY.md", "docs/KNOWN_ISSUES.md", "docs/CODING_CONVENTIONS.md",
    "docs/WARP_ALPHA.md", "docs/gpu-tolerance-rule.md",
    "docs/ai/WORKFLOW.md", "docs/ai/WHERE.md", "docs/ai/DESIGN.md", "docs/ai/CODEMAP.md",
    "docs/ai/EXPERIMENT_PROTOCOL.md", "docs/ai/OPTIMIZATION.md", "docs/ai/LESSONS.md", "docs/ai/LEVERAGES.md",
    "docs/ai/codemap/engine.md", "docs/ai/codemap/accelerate.md", "docs/ai/codemap/model.md", "docs/ai/codemap/build.md",
    "docs/agents/issue-tracker.md", "docs/agents/triage-labels.md", "docs/agents/domain.md",
)
# Watched places: (folder, recursive). Skill files (.agents/skills/<name>/SKILL.md and their references) are checked
# by their own rule below, not by the list.
WATCHED = ((".", False), (".github", True), (".agents", True), (".claude", True), (".codex", True),
           ("docs", False), ("docs/ai", False), ("docs/ai/codemap", True), ("docs/agents", True))
SKILLS_DIR = ".agents/skills"
# Records: listed, but their old links are not checked (rule 3).
RECORDS = ("CHANGELOG.md", "docs/KNOWN_ISSUES.md", "docs/ai/LESSONS.md", "docs/ai/LEVERAGES.md", "docs/ai/OPTIMIZATION.md",
           "docs/ai/codemap/engine.md", "docs/ai/codemap/accelerate.md", "docs/ai/codemap/model.md",
           "docs/ai/codemap/build.md", "docs/WARP_ALPHA.md")
PATH_CHECKED = ("AGENTS.md", "docs/ai/WORKFLOW.md", "docs/ai/WHERE.md", ".agents/README.md")
TOP = ("Prog/", "Libraries/", "Analysis/", "testsuite/", "tools/", "docs/", "Scripts_and_Parameters_files/",
       "Documentation/", ".agents/", ".claude/", ".codex/", ".github/")
# Named in the text because they do not exist (or are not tracked).
ABSENT_ON_PURPOSE = ("Prog/gpu", "testsuite/tests", ".scratch/", ".scratch/HANDOFF.md", ".agents/local.toml",
                     ".claude/settings.local.json")
MAX_AGENTS_BYTES = 8192

LINK = re.compile(r"\]\(([^)\s#]+)(?:#[^)\s]*)?\)")
TICK = re.compile(r"`([^`\s]+)`")


def markdown_files(root, folder, recursive):
    base = os.path.join(root, folder)
    if not os.path.isdir(base):
        return
    for d, dirs, files in os.walk(base):
        dirs[:] = [x for x in dirs if x != ".git"]
        for f in files:
            if f.lower().endswith(".md"):
                yield os.path.normpath(os.path.relpath(os.path.join(d, f), root))
        if not recursive:
            break


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    bad = []

    seen = set()
    for folder, recursive in WATCHED:
        seen.update(markdown_files(root, folder, recursive))
    for f in sorted(seen):
        if f.startswith(SKILLS_DIR + os.sep):
            parts = f.split(os.sep)
            if not (len(parts) >= 4 and (parts[3] == "SKILL.md" or parts[3] == "references")):
                bad.append(f"{f}: under {SKILLS_DIR}/ only <skill>/SKILL.md and <skill>/references/ are allowed")
        elif f not in DOCS:
            bad.append(f"{f}: not on the list DOCS of check_ai_docs.py (put the text into an existing file)")
    for f in DOCS:
        if not os.path.isfile(os.path.join(root, f)):
            bad.append(f"{f}: on the list DOCS but missing")

    for f in DOCS:
        path = os.path.join(root, f)
        if not os.path.isfile(path):
            continue
        text = open(path, encoding="utf-8", errors="replace").read()
        if f not in RECORDS:
            for n, line in enumerate(text.split("\n"), 1):
                for m in LINK.finditer(line):
                    t = m.group(1)
                    if re.match(r"[a-zA-Z][a-zA-Z0-9+.-]*:", t) or t.startswith("/"):
                        continue
                    if not os.path.exists(os.path.normpath(os.path.join(os.path.dirname(path), t))):
                        bad.append(f"{f}:{n}: link to {t} does not resolve")
        if f in PATH_CHECKED:
            for n, line in enumerate(text.split("\n"), 1):
                for m in TICK.finditer(line):
                    t = m.group(1).rstrip(".,;:)")
                    if not t.startswith(TOP) or re.search(r"[<>*#$]|\.\.\.", t) or t in ABSENT_ON_PURPOSE:
                        continue
                    t = t.split(":")[0]
                    if not os.path.exists(os.path.join(root, t)):
                        bad.append(f"{f}:{n}: path `{t}` does not exist")

    agents = os.path.join(root, "AGENTS.md")
    if os.path.isfile(agents):
        size = os.path.getsize(agents)
        if size > MAX_AGENTS_BYTES:
            bad.append(f"AGENTS.md: {size} bytes, limit {MAX_AGENTS_BYTES} (move detail into a linked file)")
        lines = [x for x in open(agents, encoding="utf-8").read().split("\n") if x.startswith("**Integration branch:**")]
        if len(lines) != 1:
            bad.append(f"AGENTS.md: {len(lines)} lines start with '**Integration branch:**', exactly one is needed")

    for b in bad:
        print(b)
    print(f"check_ai_docs: {len(DOCS)} listed files, {len(bad)} violation(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
