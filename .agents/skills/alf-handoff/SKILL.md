---
name: alf-handoff
description: Write the handoff for the current ALF task so that a new session of Claude Code or Codex continues without the chat. Use when a step is finished, before a session ends, when the context is getting long or the usage limit is near, or when the person says "handoff", "hand over", "a new session should continue".
---

# Write the handoff

Goal: a new session started with skill `alf-start` continues without asking anything. The form is fixed in
`docs/ai/WORKFLOW.md` section 3. Write it in English. Only the newest handoff counts, so it must stand alone.

1. **Commit or say so.** Work that is not committed is lost for the next session: commit it on the branch, or list the
   uncommitted files under `Not verified`.
2. **Verify the state** with one read-only command each, and keep the command: `git rev-parse --short HEAD` and the
   branch; open pull requests of the branch; each running job (its `rc` and `log`, the scheduler); waits and
   subagents of this session (they end with the session: list what the next session must re-arm).
3. **Write** the comment on the issue (`gh issue comment <n> --body-file <file>`); without network write the same text
   to `.scratch/HANDOFF.md` in the main checkout and say that it is not posted:

   ```
   Handoff <date>
   Branch: <branch> at <short commit>, worktree <path>
   Done: <commits, each with what was checked and the command>
   Next: <the next step; the first command or file>
   Running: <job: what, machine, run folder, rc and log path, time box and when it ends, what decides success> or "nothing"
   Open questions: <one line each> or "none"
   Not verified: <claims you did not check, uncommitted files> or "none"
   ```
4. A claim goes under `Done` only with the command that showed it. Everything else goes under `Not verified`.
5. **Tell the person** in at most five lines: the link to the comment, what is running, the first step of the next
   session, and: "In a new session of Claude Code or Codex in this repository, say: continue issue #<n>."
6. Do not start the new session yourself. Do not write a handoff file into the repository.
