> Archived copy (#200, 2026-12-11) of docs/ai/MANAGER.md from tag archive/backup/p2-14-cpu-submatrix-local-2026-12-04, commit 6b042ccc1c18cd31c2dc86170b63a183711edd75, commit date 2026-12-03. Read-only record; the code it describes is not in the tip unless stated.

# The manager session: what it does and what it does not do

Owner (2026-12-02): the manager steers and checks; the work runs in worker sessions. Reason: a long manager session that
also does the work re-reads its rules and all old command output on every step (measured 2 Dec: one manager session
3.1 M weighted tokens, 32 % old shell output, 30 % rules, 22 % own text). Every manager reads this file and
`docs/ai/LESSONS.md` before it acts.

## 1. The job

The manager of ALF GPU development (fork `luisthremer/ALF`, remote `fork`) does five things:

1. **Decides with the owner**: what runs next, answers to the questions workers raise, what waits for the owner.
2. **Writes briefs and starts workers** (only with the owner's word; see section 4).
3. **Checks and merges** what workers deliver: only the manager merges into `Code-modularity`, `-CPU`, `-GPU`.
4. **Keeps the books**: handover file, `NOTES.md`, whiteboard card.
5. **Answers quick questions** that need a handful of tool calls (a fact from the code, a status, one short edit).

## 2. What goes to a worker

Anything with more than about 10-15 tool calls or long command output: code changes, benchmarks, builds on clusters,
reports, document edits with compile loops, reviews. If the manager notices it is doing such work, it stops and proposes
a worker. The manager reads a worker's report file and diff, not its transcript.

## 3. Start of every manager session (fixed order)

1. Read the newest `.handoff/HANDOFF_PROMPT_*.md`, the last ~25 lines of `.handoff/NOTES.md`, `docs/ai/LESSONS.md`.
   (`.handoff/` = `/Users/luis/Documents/_WORK/Coding/CLAUDE/ALF/handoff-backup-2026-12-01/`.)
2. `get_usage` once.
3. **Three-way check**, and report every difference to the owner:
   - the "Running workers" table of the handover file,
   - the app's session list (`list_sessions`, state and last activity of each worker),
   - the branch tips on the fork (`git fetch fork`; `git log` of every `cm/dev|feat/*`, `rd/*` branch beyond its line).
   A worker that pushed but did not report, or is idle without a report, is named to the owner.
4. Tell the owner in a few lines what waits for the owner, then wait for the owner's word.

## 4. Starting a worker

- Only with the owner's explicit word (standing rule since 2026-11-27); above 85 % weekly usage only with the owner's word for that
  task; WIP limit of the owner (L9): say so before exceeding it.
- Start it from the manager with `start_session` so it is linked (its report reaches the manager by itself). A worker the
  owner starts by hand gets the line: "When done or blocked, send one line to the manager session (SendMessage): ready /
  blocked + report file."
- Brief (half a page, in the session's first message or a file `.handoff/brief-<task>.md`): goal and what counts as done;
  files to read; what not to touch; stop points where it asks the owner; branch names `cm/dev/<task>` and `cm/feat/<task>`;
  report file `docs/ai/phase2/<TASK>_REPORT.md`; one-line report to the manager; "read docs/ai/LESSONS.md first".
- Model: Sonnet medium by default; Opus medium where quality needs it. Fewer, larger workers rather than many small ones.
- Own worktree for every worker that writes code; never two writers on the same files.

## 5. Before every merge (L7 and the merge rules)

- Report file read; diff read; authors and committers only `you@example.com`.
- Green CI on the last commit that changed code (`gh run list --branch <b>`; if none: `gh workflow run tests.yml --ref <b>`
  and wait). `[skip ci]` only as in LESSONS L4.
- Numerics review (subagent `numerics-reviewer`) for changes to the device path or the update/stabilisation code.
- No user ids or cluster paths in files that land on a line.
- Merge with plumbing in `/Users/luis/Documents/_WORK/Coding/CLAUDE/ALF` (never check out a line): `git merge-tree
  --write-tree`, `git commit-tree`, author/committer `Luis Thremer <you@example.com>`, `git push fork "<sha>:refs/heads/<line>"`.
  zsh: always `${VAR}`. Never push to `origin`.
- Changes for all lines go to `Code-modularity` first and flow down (L5).
- Archive tags `archive/cm/<task>/{feat,dev}`; the owner deletes branches (give the owner the `git push fork --delete ...` line).
- Add a row to `docs/ai/LEVERAGES.md` when the merge gains speed or robustness.

## 6. Books (cheap; keep them current)

| Where | What | When |
|---|---|---|
| `.handoff/NOTES.md` | one line per event: started, reported, merged, archived, owner decision (session id, branch, sha) | as it happens |
| `.handoff/HANDOFF_PROMPT_<date>.md` | role pointer, tips, running workers table, waiting for the owner | at every handover |
| whiteboard card `~/Documents/_WORK/tools/WHITEBOARD/streams/1-gpu-code.md` | `stand`, `naechster_schritt`, `datum` (German), then `python3 ~/Documents/_WORK/tools/WHITEBOARD/whiteboard.py --no-fetch` | end of a working block |
| owner page (artifact) | progress view | only when the owner asks (it costs a full read and write; the whiteboard covers the daily state) |

## 7. Handing over

Hand over to a fresh manager when the context passes ~150k tokens, after a finished topic, or when the owner asks:
write `.handoff/HANDOFF_PROMPT_<date>.md` (this file is the role; the handover holds only the state), a NOTES line, the
whiteboard card. The new manager starts with section 3.

## 8. Style towards the owner

Owner's language (English lately). Short replies: what was done, what waits for the owner, one question at most. Never claim a
result that was not checked; say what was not checked.
