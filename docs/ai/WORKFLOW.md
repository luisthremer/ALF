# How work on ALF is organised

For people and for AI agents (Claude Code, Codex). The aim: work does not depend on one chat session. Any new session,
of either tool, continues from the issue and the branch.

## 1. Where the state lives

| What | Where | Never |
|---|---|---|
| A task: goal, "done when", checklist | one GitHub issue | a brief file, a status file |
| The work itself | one branch per issue, `cm/dev/<name>` or `cm/feat/<name>`, in its own worktree | uncommitted files |
| Where the work stands | the newest issue comment that starts with `Handoff` | the chat |
| A rule | `AGENTS.md` or one file it links | a new file |
| A lasting design decision | a new file in `docs/adr/` (existing records are not edited) | a note in a report |
| A bug or limit | `docs/KNOWN_ISSUES.md` (a record: rows are never deleted) | only an issue |
| An idea for speed | `docs/ai/OPTIMIZATION.md` | the chat |
| Scratch notes, logs, run folders | `.scratch/` (not tracked) | the repository |

Without access to the issue tracker (offline, a cluster login node, a fork without rights): write the same handoff text
to `.scratch/HANDOFF.md` and post it when you can.

## 2. Starting a session

1. Read `AGENTS.md`, the issue, its newest `Handoff` comment and `git log` of the branch.
2. Check what the handoff says is running (section 5) and what it marks as not verified. The repository and the job
   results win over the handoff text when they disagree.
3. Say in a few lines what you will do, then do it.

No issue yet, and the work is more than a question you can answer in this session: open the issue first. For an
investigation it states the question and what would decide it. An investigation ends with exactly one of: the answer
(close the issue with one line), a row in `docs/KNOWN_ISSUES.md`, an entry in `docs/ai/OPTIMIZATION.md`, a new task
issue with a "done when" line, or a proposal for a decision record.

## 3. Handoff

Write it when a step is finished, before a session ends, and when the person you work for says so. Only the newest one
counts. Form:

```
Handoff <date>
Done: <commits, with what was checked>
Next: <the next step; the first command or file>
Running: <job: what, machine, result folder, time box and when it ends, what decides success> or "nothing"
Open questions: <one line each> or "none"
Not verified: <claims you did not check> or "none"
```

## 4. Several agents

- One manager session talks to the person. It starts one worker per issue, each in its own worktree; at most two at a
  time. The brief of a worker is the issue number plus what it must not touch.
- A worker reports once, at the end: the handoff on its issue and one line to the manager (`ready #n`, `partial #n`,
  `blocked #n: why`, `waiting #n`). No messages in between.
- Give a worker a small, closed piece (one file group, one rule to check) and ask for evidence (`file:line`, the
  command and its output). Use the cheapest model that can do the piece; mechanical edits do not need the largest one.
- Review is done by someone who did not write the change, with the diff and the issue but not the author's conclusions;
  if both tools are available, by the other tool. The verdict goes on the issue or the pull request.

## 5. Long jobs: start, record, do not wait

For anything that may run longer than about 10 minutes (simulation, full test run, cluster job):

1. Give it a time box that stops the job on the machine that runs it.
2. Start it detached, so that it writes a log and, when it ends, its exit code into the run folder.
3. Check once after about a minute that it really started. A run that died at once is fixed and restarted, not handed on.
4. Record it in the handoff (`Running:`) and stop. A worker hands back `waiting #n`.
5. Nobody polls: no `sleep` loops, no repeated `tail` or status calls by a model. Only the manager waits, with one shell
   command that returns when the job ends or its time is up, and prints a few lines.
6. Missing exit code after the time box: the result is unknown, not failed. Ask the scheduler or the machine.
7. Report results with their numbers. A failed statistical check is investigated, not re-run until it passes.

## 6. Branches and merges

- The integration branch is named in `AGENTS.md` (one line, the only place). A change is written on its own branch and
  merged with `git merge --no-ff <branch>`, message `Merge <branch>: <one line>`, or through a pull request.
- Before a merge: the checks of `AGENTS.md` pass on the tip, CI is green on the last commit, and someone else reviewed it.
- Merges happen one after another. At most two unmerged branches per person or manager.
- After a merged pull request GitHub deletes the branch. A branch that goes away without a merged pull request gets an
  annotated tag first: `git tag -a archive/<branch> <branch> -m "<what it was, why it goes, where the results are>"`.
- Never push to `ALF-QMC/ALF`. Check with `git remote get-url --push <remote>` before a push; the name `origin` says
  nothing.

## 7. Commits

- One task per commit. Subject `<area>: <new state>`, no full stop (`lowrank: delayed scheme behind Sequential_scheme`).
- Body: what moved where, why, why results can or cannot change, which test covers it, what was left alone. Last line
  before the trailers: "Bitwise identical to <parent>." or the measured agreement. "Bitwise identical" is claimed only
  after the check in [`codemap/build.md`](codemap/build.md) §2.
- CI runs on every push to every branch and takes about an hour. Run the checks locally first and push when a step is
  finished, not every commit.

## 8. Bugs found along the way

Record the bug in `docs/KNOWN_ISSUES.md` with class and status before anything else, and check whether it is also on
`ALF-QMC/ALF` `master`.

- **A**: silently wrong results in the code being worked on or in a configuration used in production, or a guard that
  hides such failures. Stop the current step, warn whoever runs production, fix it on its own branch, merge, go back.
- **B**: a real bug outside the current code path (wrong results or crashes elsewhere, hangs). Entry and an issue;
  fixed in one batch after the current work is merged.
- **C**: cosmetic or theoretical. Entry only; fixed when that code is touched anyway.

One interruption at a time. Unsure between A and B: ask, and treat it as B meanwhile. A fixed bug keeps its row with
`fixed in <branch> (<commit>)`. For a bug that is also upstream, draft the upstream issue; the maintainer files it.

## 9. Changing a rule

A rule is changed where it stands: replace the old text, in the same commit. Do not add a second rule next to it and do
not add a file. The reason and the date go into the commit message. `testsuite/Build.tests/check_ai_docs.py` holds the
list of documentation files; a file that is not on it fails CI.
