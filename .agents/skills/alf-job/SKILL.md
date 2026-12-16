---
name: alf-job
description: Start and wait for a long job on ALF the cheap way. Use before starting any simulation, full test run, release gate, build or cluster job that may take longer than about 10 minutes, when handing a running job to a manager, and when a manager has to wait for a job, a remote run or a pull request check. Covers the time box, tools/alf-run.sh, tools/alf-wait.sh, the hand-back lines and the rule that nobody polls.
---

# Long jobs: start, record, do not wait

Rules: `docs/ai/WORKFLOW.md` section 5. A model never waits by itself: no `sleep`, `tail`, `until` or `while` loops,
no repeated status calls. Waiting happens in the shell, in one command.

## Starting a job (any role)

1. **Time box with a unit** (`45m`, `2h`; default `30m`). It must stop the job on the machine that runs it: for a
   remote command a `timeout` on the remote side, for a batch job the scheduler's time limit.
2. **Start it** with `tools/alf-run.sh <issue> <box> <workdir> -- <command and arguments>`. It starts the job detached,
   writes `log` and, at the end, `rc` (the exit code; 124 = the time box was hit, 137 = it had to be killed) into a run folder under `.scratch/`
   of the main checkout (or `$ALF_WORK`), adds a line to the notes of the issue there and prints the hand-back line.
3. **Check once**, after about a minute, with one command: the log shows no error and, for a remote run, the run
   folder exists there. A run that died at once is fixed and started again, not handed on.
4. **Record it** under `Running` of the handoff (skill `alf-handoff`): run folder, `rc`, `log`, time box, end time.
5. **A worker stops here** and hands back the printed line. One job per GPU: if the device is taken, hand back
   `WAITING lock <host>` instead of queueing a second run.

## Waiting (the manager only)

Start ONE background call and end your turn; its end wakes you:
`tools/alf-wait.sh file <rc> <log> [minutes] [runner]`, `tools/alf-wait.sh remote <host> <run-dir> [minutes]` or
`tools/alf-wait.sh pr <number> <head-commit> [minutes]`. It prints at most three lines.

| Exit | Meaning | Then |
|---|---|---|
| 0 | finished, ok | read the result, go on |
| 1 | finished with a failure, or the local runner is gone without `rc` | look at `rc` and `log` before anything is built on it |
| 2 | still running when the wait ended | re-arm the same call, up to the time box plus 10 minutes |
| 3 | unknown (the machine did not answer three times, or a remote run shows no `rc`, no process and no file change) | one look by hand, then re-arm once or record it |
| 4 | wrong usage | fix the call |

No `rc` after the time box means unknown, not failed: ask the scheduler or the machine.

## Roles and hand-backs

Manager: plans, starts at most two workers, waits, checks what workers claim, merges. Worker: one issue in its own
worktree, hands back exactly once, first line one of:
`SUBMITTED PR #<n> head <commit> rid <id>` · `WAITING local <rc> <log> <runner>` · `WAITING <host> <run-dir>` ·
`WAITING lock <host>` · `CONTINUE` (budget used up, notes are current) · `BLOCKED <reason>` · `NEEDS-OWNER <question>`.
Then at most five lines; the details are in the handoff on the issue.
