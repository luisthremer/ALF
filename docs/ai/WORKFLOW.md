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
| A lasting design decision | With explicit approval, add a numbered record in [docs/adr/](../adr/). Cite any decision it changes. | Editing existing records or duplicating them in guides |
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
- The project owner may set another limit for a programme. For M5 and M6 (ADR 0018,
  [#407](https://github.com/luisthremer/ALF/issues/407)) the limit on the number of workers is lifted. Every worker is
  started with an explicit model, and two workers never write the same files.
- Finish the agreed milestone first. Park new ideas as issues (label `parked`) and let the project owner prioritise them.
  An idea for speed is also recorded as in section 1.
- A worker reports once at the end with the handoff on its issue and one line to the manager.
  Use `SUBMITTED PR #<n> head <sha> rid <id>`, `WAITING local <rc> <log> <runner>`, `WAITING <host> <run-dir>`,
  `WAITING lock <host>`, `CONTINUE`, `BLOCKED <reason>` or `NEEDS-OWNER <question>`. No messages in between.
- Give a worker a small, closed piece (one file group, one rule to check) and ask for evidence (`file:line`, the
  command and its output). Use the cheapest model that can do the piece; mechanical edits do not need the largest one.
- Review is done by someone who did not write the change, with the diff and the issue but not the author's conclusions;
  if both tools are available, by the other tool. The verdict goes on the issue or the pull request.

## 5. Long jobs: start, record, do not wait

For anything that may run longer than about 10 minutes (simulation, full test run, cluster job):

1. Give it a time box with a unit (e.g. `45m`) that stops the job on the machine that runs it.
2. Start it detached with `tools/alf-run.sh`, which writes `log` and, when the job ends, `rc` in the run folder.
3. Check once after about a minute that it really started. A run that died at once is fixed and restarted, not handed on.
4. Record it in the handoff (`Running:`) and stop. A worker hands back the applicable `WAITING` line from §4.
5. Nobody polls: no `sleep` loops, no repeated `tail` or status calls by a model. Only the manager waits, with one
   background call to `tools/alf-wait.sh` that returns when the job ends or its time is up and prints a few lines.
6. Missing exit code after the time box: the result is unknown, not failed. Ask the scheduler or the machine.
7. Report results with their numbers. A failed statistical check is investigated, not re-run until it passes.

## 6. Branches and merges

- The integration branch is named in `AGENTS.md` (one line, the only place). A change is written on its own branch and
  merged with `git merge --no-ff <branch>`, message `Merge <branch>: <one line>`, or through a pull request. A work
  branch may merge the tip of the integration branch in to stay current.
- Before a merge:
  - the checks of `AGENTS.md` pass on the tip, plus one more test of the feature itself (a run, a comparison);
  - the workflow "Tests" is green on the last commit that started it, and "Docs check" is green on the tip. A push
    starts "Tests" unless every changed file is Markdown on the `paths-ignore` list of `.github/workflows/tests.yml`
    (Markdown under `testsuite/` is not on it: tests read it);
  - someone who did not write the change reviewed it (section 4). The author of a change never reviews it, and every
    pull request gets a fresh reviewer.
- A pull request is merged with `--match-head-commit <full sha>`, and only when the independent review has no open finding
  and CI is green on exactly that head (a head with only ignored Markdown changes starts no "Tests"; the rule above
  applies to it).
- Merges happen one after another. At most two unmerged branches per person or manager. In M5 and M6 the limit on
  workers is lifted (section 4) and each worker has its own branch, so more branches can be open at a time; they are
  still merged one after another.
- After a merged pull request GitHub deletes the branch. After a merge by hand, delete the branch yourself, and only
  when it is merged, no worktree has it checked out and no open pull request uses it.
- A branch that goes away without a merged pull request (research, backup, abandoned work) gets an annotated tag first,
  pushed to the fork: `git tag -a archive/<branch> <branch> -m "<what it was, why it goes, where the results are>"`.
  Such a branch is deleted only after the maintainer said yes for that branch.
- Never push to `ALF-QMC/ALF`. Check with `git remote get-url --push --all <remote>` before a push; the name `origin` says
  nothing.

## 7. Commits

- One task per commit. Subject `<area>: <new state>`, no full stop (`lowrank: delayed scheme behind Sequential_scheme`);
  inside a numbered plan `<step>: <area>: <new state>`.
- Body: what moved where, why, why results can or cannot change, which test covers it, what was left alone. Last line
  before the trailers: "Bitwise identical to <parent>." or the measured agreement. "Bitwise identical" is claimed only
  after the check in [`codemap/build.md`](codemap/build.md) §2. A commit an AI agent wrote ends with its
  `Co-Authored-By` trailer.
- CI runs on every push to every branch and takes about an hour. Run the checks locally first, including the convention
  checks of `.github/workflows/tests.yml` (jobs `report_use_only`, `report_save_state`, `lint_fortitude`,
  `license_headers`) where you can, and push when a step is finished, not every commit.

## 8. Bugs found along the way

Record the bug in `docs/KNOWN_ISSUES.md` with class and status before anything else, and check whether it is also on
`ALF-QMC/ALF` `master`.

- **A**: silently wrong results in the code being worked on or in a configuration used in production, or a guard that
  hides such failures. Stop the current step, warn whoever runs production, fix it on its own branch, merge, go back.
- **B**: a real bug outside the current code path (wrong results or crashes elsewhere, hangs). Entry and an issue;
  fixed in one batch after the current work is merged.
- **C**: cosmetic or theoretical. Entry only; fixed when that code is touched anyway.

One interruption at a time. Unsure between A and B: ask, and treat it as B meanwhile.

`docs/KNOWN_ISSUES.md` is a record: never delete a row or a section. A fixed bug keeps its row with the status
`fixed in <branch> (<commit>)`; the index lists open rows first and fixed rows below; the heading of its detail section
gets "(fixed in ...)". For a bug that is also upstream, draft the upstream issue and let the maintainer file it; a text
an AI agent wrote says so in its first line.

## 9. Changing a rule

Update each rule in place and give the reason and date in the commit message. Keep guides and status out of new
files. For an explicitly approved architecture decision, follow section 1. The documentation check in
`testsuite/Build.tests/check_ai_docs.py` recognises `docs/adr/` as a record tree.
