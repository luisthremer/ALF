---
name: alf-start
description: Start or continue work on ALF from the issue and its newest handoff, in Claude Code or Codex. Use at the beginning of every session on this repository, when the person names an issue number, says "continue", "start the session", "pick up the handoff", or when a manager session starts you as a worker on one issue.
---

# Start or continue work on ALF

The state of the work is in the issue and the branch, never in an earlier chat (`docs/ai/WORKFLOW.md`, sections 1-2).
Change nothing before the first output is printed.

1. **Find the task.** An issue number from the person or the manager; else the issue named in the branch or in the
   newest commits (`git log -5`). No issue and the work is more than a question you can answer now: open one first
   (`docs/ai/WORKFLOW.md` section 2). Use the repository `gh repo view --json nameWithOwner -q .nameWithOwner` reports.
2. **Read**, in this order and nothing more yet: `AGENTS.md`; the issue and its newest comment that starts with
   `Handoff` (`gh issue view <n> --comments`; without network: `.scratch/HANDOFF.md` in the main checkout);
   `git status` and `git log --oneline -10` of the branch named there.
3. **Re-verify** with one read-only command each: the branch tip against the commit in the handoff; every line under
   `Running` (the `rc` and `log` files, the scheduler or the machine); every line under `Not verified` that your next
   step builds on. The repository and the job results win over the handoff text. Waits of the earlier session are
   gone: re-arm only those still needed, with `tools/alf-wait.sh` (skill `alf-job`).
4. **First output**, 5 to 8 lines: the goal, the next steps in order, what differs from the handoff, what is running
   and until when, what you will not touch.
5. **Then:** a person started you: wait for their yes or their changes. A manager session started you: go on.
6. **While working:** the rules are `AGENTS.md` and the file it links for your task. Long jobs: skill `alf-job`.
   End of the step or of the session: skill `alf-handoff`.
