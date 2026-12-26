#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Guard for AI agent sessions, called as a hook before a tool runs (luisthremer/ALF#314, #318).

Reads the hook input (JSON) on stdin and refuses two things, with the reason for the agent:
  1. making a NEW Markdown file that testsuite/Build.tests/check_ai_docs.py would reject (the list of documentation
     files is fixed; the text belongs in an existing file): with the write tool, a patch, or the common shell forms
     (a redirection, tee, touch, the target of cp and mv);
  2. a `git push` to ALF-QMC/ALF (upstream): by URL, by the name of a remote one of whose push URLs is upstream, or
     with no remote named while the default remote of the branch is upstream. The remotes are those of the folder the
     push runs in (`cd` and `git -C` are followed).
It reads the command text and does not run it: a file made by a script, or a remote hidden in a variable, passes.
Everything else passes. Configured in .claude/settings.json (PreToolUse on Write and Bash) and .codex/hooks.json
(PreToolUse on apply_patch and Bash); both tools use the same input and the same answer. A hook that fails for its
own reasons lets the tool run: the CI check and the maintainers' branch protection are the real gate.
Test: tools/hooks/agent_guard.py --selftest
"""
import json
import os
import re
import shlex
import subprocess
import sys

UPSTREAM = re.compile(r"ALF-QMC/ALF(\.git)?\b", re.I)


def git(root, *args):
    try:
        return subprocess.run(["git", "-C", root, *args], capture_output=True, text=True, timeout=10).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def repo_root(start):
    top = git(start, "rev-parse", "--show-toplevel")
    here = os.path.abspath(start)
    while not top and os.path.dirname(here) != here:      # an archive without .git: the folder with AGENTS.md
        if os.path.isfile(os.path.join(here, "AGENTS.md")):
            top = here
        here = os.path.dirname(here)
    return top or start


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


SEPARATORS = {";", "&&", "||", "|", "|&", "&", "(", ")"}
REDIRECTS = {">", ">>", "&>", "&>>", ">|"}
GIT_VALUE_OPTS = {"-C", "-c", "--git-dir", "--work-tree", "--namespace", "--exec-path"}
PUSH_VALUE_OPTS = {"-o", "--push-option", "--receive-pack", "--exec"}


def commands_of(command):
    """the simple commands of a shell command line, each a list of words without quotes (redirections are kept as
    words). Here-document bodies are dropped: they are text, not commands."""
    command = re.sub(r"(<<-?\s*['\"]?(\w+)['\"]?[^\n]*)\n.*?\n[ \t]*\2[ \t]*(?=\n|$)", r"\1", command, flags=re.S)
    try:
        lex = shlex.shlex(command.replace("\n", " ; "), posix=True, punctuation_chars=True)
        lex.whitespace_split = True
        words = list(lex)
    except ValueError:                               # unbalanced quotes: split by eye
        words = [w.strip("'\"") for w in re.sub(r"(&&|\|\||[;|\n()])", r" \1 ", command).split()]
    out, cur = [], []
    for w in words:
        if w in SEPARATORS:
            out.append(cur)
            cur = []
            if w in ("(", ")"):
                out.append([w])
        else:
            cur.append(w)
    return [c for c in out + [cur] if c]


def commands_in(command, cwd):
    """(words, folder) of every simple command: `cd` and `pushd` are followed, a subshell gives its folder back"""
    stack = []
    for words in commands_of(command):
        if words == ["("]:
            stack.append(cwd)
        elif words == [")"]:
            cwd = stack.pop() if stack else cwd
        else:
            if words[0] in ("cd", "pushd") and len(words) > 1 and not words[1].startswith("-"):
                cwd = os.path.normpath(os.path.join(cwd, os.path.expanduser(words[1])))
            yield words, cwd


def git_subcommand(words, cwd):
    """(subcommand, its arguments, the folder git works in) of a git call in a simple command, (None, [], cwd) if it
    is not a git call"""
    if "git" not in words:
        return None, [], cwd
    rest = words[words.index("git") + 1:]
    k = 0
    while k < len(rest) and rest[k].startswith("-"):
        if rest[k] == "-C" and k + 1 < len(rest):
            cwd = os.path.normpath(os.path.join(cwd, os.path.expanduser(rest[k + 1])))
        k += 2 if rest[k] in GIT_VALUE_OPTS else 1
    return (rest[k], rest[k + 1:], cwd) if k < len(rest) else (None, [], cwd)


def push_target(args):
    """the repository argument of `git push`: the first argument that is not an option, else --repo, else None"""
    repo, k = None, 0
    while k < len(args):
        w = args[k]
        if w in REDIRECTS:
            k += 2
        elif w == "--repo":
            repo, k = (args[k + 1] if k + 1 < len(args) else None), k + 2
        elif w.startswith("--repo="):
            repo, k = w[len("--repo="):], k + 1
        elif w in PUSH_VALUE_OPTS:
            k += 2
        elif w.startswith("-"):
            k += 1
        else:
            return w
    return repo


def deny_push(command, cwd):
    for words, here in commands_in(command, cwd):
        sub, args, root = git_subcommand(words, here)    # root: the folder of the repository that is pushed
        if sub != "push":
            continue
        if UPSTREAM.search(" ".join(args)):
            return "this pushes to ALF-QMC/ALF (upstream). Never push there (AGENTS.md)."
        # every push URL counts: git pushes to all of them
        upstream = [r for r in git(root, "remote").split()
                    if UPSTREAM.search(git(root, "remote", "get-url", "--push", "--all", r))]
        if not upstream:
            continue
        target = push_target(args)
        if target in upstream:
            return f"the remote '{target}' pushes to ALF-QMC/ALF (upstream). Never push there (AGENTS.md)."
        if target is None:
            branch = git(root, "branch", "--show-current")
            default = git(root, "config", f"branch.{branch}.pushRemote") or git(root, "config", "remote.pushDefault") \
                or git(root, "config", f"branch.{branch}.remote") or "origin"
            if default in upstream:
                return f"no remote named, and the default '{default}' pushes to ALF-QMC/ALF (upstream). Name the fork."
    return ""


def deny_new_doc_by_shell(command, root, cwd):
    """the common ways a shell command makes a file: a redirection, tee, touch, the target of cp and mv"""
    for words, cwd in commands_in(command, cwd):
        targets = [words[k + 1] for k, w in enumerate(words[:-1]) if w in REDIRECTS]
        plain = [w for k, w in enumerate(words) if w not in REDIRECTS and (k == 0 or words[k - 1] not in REDIRECTS)]
        while plain and plain[0] in ("git", "sudo", "command", "env"):
            plain = plain[1:]
        args = [w for w in plain[1:] if not w.startswith("-")]
        if plain and plain[0] in ("touch", "tee"):
            targets += args
        elif plain and plain[0] in ("cp", "mv") and len(args) > 1:
            targets.append(args[-1])
        for t in targets:
            if t.lower().endswith(".md"):
                why = deny_new_doc(os.path.join(cwd, t), root)
                if why:
                    return why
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
        command, here = str(inp.get("command", "")), data.get("cwd") or cwd
        return deny_push(command, here) or deny_new_doc_by_shell(command, root, here)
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
        ({"tool_name": "Bash", "tool_input": {"command": "cat > docs/PLAN.md <<'EOF'\nx\nEOF"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "echo x >> 'STATUS notes.md'"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "make all 2>&1 | tee docs/ai/LOG.md"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "touch NOTES.md && ls"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "cp AGENTS.md docs/AGENTS_COPY.md"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "git mv docs/GLOSSARY.md docs/WORDS.md"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "cd docs/ai && echo x > PLAN.md"}}, True),
        ({"tool_name": "Bash", "tool_input": {"command": "cd docs/archive && echo x > record.md"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "echo x >> AGENTS.md"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "cat docs/GLOSSARY.md > /dev/null; grep -c x README.md"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "echo x > docs/archive/new_record.md"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "echo x > build/notes.txt"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "git commit -F - <<'EOF'\nfix\n> see docs/NEW_PLAN.md\ngit push upstream\nEOF"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "git commit -m 'never git push to ALF-QMC/ALF; write > docs/X.md'"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "git stash push -m guard-test"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "make -j8 all 2>&1 | tail -3 && ls docs/*.md"}}, False),
        ({"tool_name": "Bash", "tool_input": {"command": "echo 'unbalanced > docs/Q.md"}}, True),
    ]
    # remotes by name: a scratch repository (no network; nothing is pushed)
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        fork, up = "git@example.org:someone/ALF.git", "git@github.com:ALF-QMC/ALF.git"
        for args in (["init", "-q"], ["remote", "add", "fork", fork], ["remote", "add", "mirror", up],
                     ["remote", "add", "both", fork], ["remote", "set-url", "--add", "--push", "both", fork],
                     ["remote", "set-url", "--add", "--push", "both", up]):
            git(tmp, *args)
        # a guarded file must not exist; an existing file may be rewritten
        os.makedirs(os.path.join(tmp, "docs"))
        byname = [("git push mirror HEAD", True), ('git push "mirror" HEAD', True), ("git push 'mirror' HEAD", True),
                  ("git push -o ci.skip mirror HEAD", True), ("git push --push-option ci.skip mirror HEAD", True),
                  ("git push --repo=mirror", True), ("git push --repo mirror", True), ("git -C . push -f mirror", True),
                  ("git push both HEAD", True), ("git push fork HEAD", False), ("git push -o ci.skip fork HEAD", False),
                  ("git push fork mirror", False),      # a branch that has the name of a remote
                  ("git push", False)]                  # no remote named, no remote 'origin' that is upstream
        cases += [({"tool_name": "Bash", "cwd": tmp, "tool_input": {"command": c}}, w) for c, w in byname]
        # the push happens in another checkout than the one the session is in: its remotes count
        other = os.path.join(tmp, "other")
        os.makedirs(other)
        for args in (["init", "-q"], ["remote", "add", "origin", up]):
            git(other, *args)
        cases += [({"tool_name": "Bash", "cwd": tmp, "tool_input": {"command": c}}, w) for c, w in (
            ("cd other && git push origin HEAD", True), (f"cd '{other}'; git push", True),
            ("git -C other push origin HEAD", True), ("(cd other && git status) && git push fork HEAD", False),
            ("cd other && cd .. && git push fork HEAD", False), ("cd docs && git push fork HEAD", False))]
        failed = run(cases, root)
        git(tmp, "remote", "add", "origin", up)      # now the default remote is upstream
        last = [({"tool_name": "Bash", "cwd": tmp, "tool_input": {"command": c}}, True)
                for c in ("git push", "git push --force-with-lease", "git push --repo=origin")]
        failed += run(last, root)
    print(f"agent_guard selftest: {len(cases) + len(last)} cases, {failed} failed")
    return 1 if failed else 0


def run(cases, root):
    failed = 0
    for data, want in cases:
        got = bool(decide(data, root))
        if got != want:
            failed += 1
            print("FAIL", data, "denied" if got else "allowed")
    return failed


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
