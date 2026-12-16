#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Guard for AI agent sessions, called as a hook before a tool runs (luisthremer/ALF#314, #318).

Reads the hook input (JSON) on stdin and refuses two things, with the reason for the agent:
  1. writing a NEW Markdown file that testsuite/Build.tests/check_ai_docs.py would reject (the list of documentation
     files is fixed; the text belongs in an existing file);
  2. a `git push` to ALF-QMC/ALF (upstream): by URL, by the name of a remote whose push URL is upstream, or with no
     remote named while the default remote of the branch is upstream.
Everything else passes. Configured in .claude/settings.json (PreToolUse on Write and Bash) and .codex/hooks.json
(PreToolUse on apply_patch and Bash); both tools use the same input and the same answer. A hook that fails for its
own reasons lets the tool run: the CI check and the maintainers' branch protection are the real gate.
Test: tools/hooks/agent_guard.py --selftest
"""
import json
import os
import re
import subprocess
import sys

UPSTREAM = re.compile(r"ALF-QMC/ALF(\.git)?\b", re.I)


def git(root, *args):
    try:
        return subprocess.run(["git", "-C", root, *args], capture_output=True, text=True, timeout=10).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def repo_root(start):
    return git(start, "rev-parse", "--show-toplevel") or start


def deny_new_doc(path, root):
    if not path or os.path.lexists(path):
        return ""                                    # editing an existing file is not this guard's business
    rel = os.path.relpath(os.path.abspath(path), root).replace(os.sep, "/")
    if rel.startswith(".."):
        return ""                                    # outside the repository
    sys.path.insert(0, os.path.join(root, "testsuite", "Build.tests"))
    try:
        import check_ai_docs
    except ImportError:
        return ""
    why = check_ai_docs.not_allowed(rel)
    return f"{rel}: {why}. See AGENTS.md, section 'Never'." if why else ""


def deny_push(command, root):
    for part in re.split(r"&&|\|\||;|\n", command):
        words = part.split()
        if "push" not in words or "git" not in words[: words.index("push")]:
            continue
        if UPSTREAM.search(part):
            return "this pushes to ALF-QMC/ALF (upstream). Never push there (AGENTS.md)."
        upstream = [r for r in git(root, "remote").split() if UPSTREAM.search(git(root, "remote", "get-url", "--push", r))]
        if not upstream:
            continue
        args = [w for w in words[words.index("push") + 1:] if not w.startswith("-")]
        if args and args[0] in upstream:
            return f"the remote '{args[0]}' pushes to ALF-QMC/ALF (upstream). Never push there (AGENTS.md)."
        if not args:
            branch = git(root, "branch", "--show-current")
            default = git(root, "config", f"branch.{branch}.pushRemote") or git(root, "config", "remote.pushDefault") \
                or git(root, "config", f"branch.{branch}.remote") or "origin"
            if default in upstream:
                return f"no remote named, and the default '{default}' pushes to ALF-QMC/ALF (upstream). Name the fork."
    return ""


def decide(data, cwd):
    root = repo_root(data.get("cwd") or cwd)
    tool, inp = data.get("tool_name", ""), data.get("tool_input") or {}
    if tool == "Write":                              # Claude Code
        return deny_new_doc(inp.get("file_path", ""), root)
    if tool in ("apply_patch", "Edit"):              # Codex: the patch text is in tool_input.command
        for m in re.finditer(r"^\*\*\* (?:Add File|Move to): (.+)$", str(inp.get("command", "")), re.M):
            why = deny_new_doc(os.path.join(root, m.group(1).strip()), root)
            if why:
                return why
        return ""
    if tool == "Bash":
        return deny_push(str(inp.get("command", "")), root)
    return ""


def selftest():
    root = repo_root(os.path.dirname(os.path.abspath(__file__)))
    cases = [
        ({"tool_name": "Write", "tool_input": {"file_path": os.path.join(root, "NOTES_NEW.md")}}, True),
        ({"tool_name": "Write", "tool_input": {"file_path": os.path.join(root, "docs/ai/NEW_RULES.md")}}, True),
        ({"tool_name": "Write", "tool_input": {"file_path": os.path.join(root, "ai/README.md")}}, True),
        ({"tool_name": "Write", "tool_input": {"file_path": os.path.join(root, "AGENTS.md")}}, False),
        ({"tool_name": "Write", "tool_input": {"file_path": os.path.join(root, "docs/archive/new_record.md")}}, False),
        ({"tool_name": "Write", "tool_input": {"file_path": os.path.join(root, "Prog/new_mod.F90")}}, False),
        ({"tool_name": "apply_patch", "tool_input": {"command": "*** Begin Patch\n*** Add File: docs/PLAN.md\n+x\n*** End Patch"}}, True),
        ({"tool_name": "apply_patch", "tool_input": {"command": "*** Begin Patch\n*** Update File: AGENTS.md\n@@\n-a\n+b\n*** End Patch"}}, False),
        ({"tool_name": "apply_patch", "tool_input": {"command": "*** Begin Patch\n*** Add File: Prog/x_mod.F90\n+x\n*** End Patch"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "git push git@github.com:ALF-QMC/ALF.git HEAD"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "cd x && git push https://github.com/alf-qmc/alf master"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "git log --oneline && echo push"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "git status"}}, False),
    ]
    failed = 0
    for data, want in cases:
        got = bool(decide(data, root))
        if got != want:
            failed += 1
            print("FAIL", data, "denied" if got else "allowed")
    print(f"agent_guard selftest: {len(cases)} cases, {failed} failed")
    return 1 if failed else 0


def main():
    if "--selftest" in sys.argv:
        return selftest()
    try:
        data = json.load(sys.stdin)
        reason = decide(data, os.getcwd())
    except Exception:                                # a broken hook must not stop the work
        return 0
    if reason:
        print(json.dumps({"hookSpecificOutput": {"hookEventName": "PreToolUse", "permissionDecision": "deny",
                                                 "permissionDecisionReason": reason}}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
