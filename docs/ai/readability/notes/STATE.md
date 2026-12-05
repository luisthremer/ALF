# Manager state for spec luisthremer/ALF#2 (readable ALF) - read this first after a restart
Updated 2026-12-06 ~00:30. Full history: STATE_LOG_2026-12-05.md (same folder). Repo copy: docs/ai/readability/notes/.

## Standing rules (owner's weekend mandate, confirmed by the owner in the manager session)
- Goal by Monday: every ticket of #2 done; priority inside each ticket: finite T, sequential updates, Ltau 0/1, every model;
  projector, global moves, Langevin/HMC keep working, second.
- NEVER ask the owner. Decisions -> steering session "ALF GPU generality assessment" (SendMessage to it; wake it any time
  batch questions with a recommendation). No answer in ~1 h and the recommendation changes no physics, I/O format or
  design principle -> take it, note it in the ticket.
- Message steering only when: blocked on a decision, a real-device gate fails, a cluster login is stuck, PR #34 should be
  merged, or all tickets done + tag `luis/spec2-done-<date>` pushed. No progress reports. Steering reviews/merges PR #34.
- Manager merges worker branches into cm/dev/readability-integrate after their gates pass (git merge --no-ff, push
  close the ticket with a short gate comment written "by Claude").
- Models: Sonnet for move/mechanical tickets, Opus for slot design (#20 #21 #22 #24 #27 #28; also used for #15 #19).
  Worker reports short. Workers in parallel as file ownership allows.
- Device order Intel (SuperMUC-NG Ph2, SYCL) > NVIDIA (A30 `ssh nividia`, fallback `ssh maksim`) > AMD (MI210, compile
  only + unit tests). Real-device replay gate on #19 #20 #21 #25 #26 #28 #30 (+ #23); pure moves byte-identical.
- SuperMUC <= 1000 GPU-h total; ledger docs/ai/readability/GPU_LEDGER.md (4.45 used after #20). Login: `supermuc2`
  skill, one session runs the expect script, others plain ssh. Never delete/overwrite remote dirs. melmac <= 48 cores
  (scp to melmac was refused once by the permission classifier; local Mac checks are fine).
- #28 = option C for every supported model (see ticket). #3: only step 1 (CI) done; rest needs its grilling (not ours).
- Do not start the next phase (speed). No canvas branches (owner 2026-12-05).

## Branches
Integration: cm/dev/readability-integrate (worktree ALF_WORKFOLDER/readability-integrate), tip d3094c5c (last code: ced94cff), draft PR #34
-> Code-modularity-GPU-luis. CI (full matrix) runs on each push to the integration branch. Ticket branches
cm/dev/readability-<n> in worktrees under ALF_WORKFOLDER/.bare/.claude/worktrees/agent-*.

## Tickets
Closed (merged): #4 #5 #6 #7 #8(owner chose A) #9 #10 #12 #13(loop stays per routine, noted) #14 #15 #16 #17 #18 #19 #20 #32 #11 #24 #27 #22(strict-flag S1 rule, ADR 0009 amendment, T22-1) #21(device_memory_mod; open for #30: tempering replay has no byte record, backend-private maps not counted) #29(slots langevin_forces, walker_sync; Device_host_sweep left for #30).
In flight (state at 2026-12-06 ~00:30; all three started 2026-12-05 from integration efcf0ecc, brief SLOT_TICKET_BRIEF.md;
their reports reach only the manager session that started them):
- #23 local-update device variants (Sonnet). Branch cm/dev/readability-23, worktree
  /Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/.bare/.claude/worktrees/agent-a72d3749f555eee23, tip f686bf4a (da2a836c: device variants, one wrap with updates,
  one vertex kernel; f686bf4a: S3 test 62-slot-local-update-device). Not yet merged the integration tip ced94cff; no gate
  commit yet -> host S1, device replay (SuperMUC, A30), MI210 compile all still to run.
- #25 stabilisation device variant (Sonnet). Branch cm/dev/readability-25, worktree
  /Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/.bare/.claude/worktrees/agent-aed611ddfac5ecf87, tip 5d52dfba = merge of integration ced94cff on top of
  90099da4 (ledger + gate commit: SuperMUC 572400, A30, MI210). Near done: was re-running host gates after that merge.
- #28 measurement device, option C for every model (Opus). Branch cm/dev/readability-28, worktree
  /Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/.bare/.claude/worktrees/agent-a006b6fce0cb65b46, tip 4053c7dc; going model by model (LRC, Z2_Matter, Spin_Peierls,
  template done in commits) with uncommitted work in Hubbard/Kondo, device_memory_mod, gpu_langevin_mod, Makefile.
  Long ticket; device gates still to run.
Cold-start resume (fresh manager, old workers gone): for each ticket above run `git -C <worktree> log --oneline -8` and
`git -C <worktree> status --short`. Do NOT discard uncommitted work: a fresh worker started in that same worktree
(cd into it, no isolation) commits it first. If the tip contains the integration tip and the last commit records gates
on SuperMUC + A30 (+ MI210 compile) -> start a worker "verify host gates of #<n> at <tip> and report"; else "continue
#<n> from <tip>: read SLOT_TICKET_BRIEF.md and the ticket, finish, run all gates". Treat any gate not recorded in a
commit message or GPU_LEDGER.md as not run. Before merging, check the branch contains the current integration tip.
Next: #26 (after 25), #30 (29 28 26 25 23)
#31 (30), #33 (30). Then: code review of the integration branch (code-review skill), one fix worker, message steering
to merge PR #34, tag luis/spec2-done-<date>.

## Mode from 2026-12-06 (owner decision via steering): one fresh session per ticket
Steering starts one session per ticket; that session reads TICKET_SESSION.md first and merges/closes its own ticket.
The old manager session only finishes #23, #25, #28 (no new workers, heartbeat cron deleted) and then stops.

## (old) Restart = compaction of this same session (steering, 2026-12-05)
Do not pause for it: keep starting workers as tickets unblock. Keep this file current after every merge and every
worker start. After a compaction: read this file first and continue from it.

## If the manager is a new session
Old workers' reports are lost. For each in-flight ticket: look at its branch/worktree (git log, git status). If the
branch has a final merge of the integration tip and a clean tree, start a fresh worker "finish and verify gates of
#<n> from tip <sha>"; otherwise "continue #<n> from tip <sha>". Treat any gate not recorded in a commit as not run.
Heartbeat (steering 2026-12-06: every 2 h, cost): CronCreate cron "13 */2 * * *", recurring, prompt:
"Heartbeat for spec luisthremer/ALF#2 (manager). Read /Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/.readability-notes/STATE.md.
Check which worker agents are still running or have stopped (worktrees under ALF_WORKFOLDER/.bare/.claude/worktrees,
branches cm/dev/readability-*). Resume stopped workers with SendMessage, merge finished tickets, and start the next
unblocked tickets. If nothing changed, do nothing and answer in one line." Session-only: a new manager must create it.
Steering session = "ALF GPU generality assessment" (find it with ListAgents); it checks every 4 h.
Worker prompts: see the #23/#25/#28/#29 starts in the session log; template = ticket + branch + integration tip +
"read SLOT_TICKET_BRIEF.md and the notes it names" + neighbours in parallel + gates + "do not push/merge/edit issues,
never ask the owner, report <= 10 lines". Model: Opus for slot design, Sonnet otherwise; Agent isolation "worktree".
Merge: in worktree ALF_WORKFOLDER/readability-integrate, git merge --no-ff cm/dev/readability-<n>, push origin (the fork;
a "bypassed rule violations" remote line is normal), gh issue close <n> -R luisthremer/ALF -c "<gates> (by Claude)",
leftovers as a comment on #30, then update this file.

## Known environment issues
macOS firewall dialog for MPI: use MPIR_CVAR_NEMESIS_TCP_NETWORK_IFACE=lo0 HYDRA_IFACE=lo0. GPU=host on macOS hangs with
>1 OMP thread (QCF1): OMP_NUM_THREADS=1. Pass configure options as separate words. Flaky tests CT1 CT2 CT3 BT2 T19-2.
T20-1: SuperMUC testsuite CMake splits the AOT flag (build S3 tests by hand).

## Rule for later slot tickets that merge duplicated arithmetic (steering 2026-12-05, ADR 0009 amendment via #22)
Strict-flag (-fno-fast-math -ffp-contract=off) S1 bitwise + identical accept/reject decisions under production flags +
production round-off <= 1e-14 relative, reported each time. Pure moves/renames: bitwise under production flags, no exception.
