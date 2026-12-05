# Manager state for spec luisthremer/ALF#2 (readable ALF) - read this first after a restart
Updated 2026-12-05 ~22:30. Full history: STATE_LOG_2026-12-05.md (same folder). Repo copy: docs/ai/readability/notes/.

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
Integration: cm/dev/readability-integrate (worktree ALF_WORKFOLDER/readability-integrate), tip efcf0ecc, draft PR #34
-> Code-modularity-GPU-luis. CI (full matrix) runs on each push to the integration branch. Ticket branches
cm/dev/readability-<n> in worktrees under ALF_WORKFOLDER/.bare/.claude/worktrees/agent-*.

## Tickets
Closed (merged): #4 #5 #6 #7 #8(owner chose A) #9 #10 #12 #13(loop stays per routine, noted) #14 #15 #16 #17 #18 #19 #20 #32 #11 #24 #27 #22(strict-flag S1 rule, ADR 0009 amendment, T22-1) #21(device_memory_mod; open for #30: tempering replay has no byte record, backend-private maps not counted).
In flight (workers started by this manager session; their reports reach only this session):
- #23 local-update device (Sonnet), #25 stabilisation device (Sonnet), #28 measurement device option C (Opus), #29 forces/tempering/global seam (Opus); all started 2026-12-05 from efcf0ecc. Branches cm/dev/readability-<n>. Brief SLOT_TICKET_BRIEF.md.
Next: #26 (after 25), #30 (29 28 26 25 23)
#31 (30), #33 (30). Then: code review of the integration branch (code-review skill), one fix worker, message steering
to merge PR #34, tag luis/spec2-done-<date>.

## Restart = compaction of this same session (steering, 2026-12-05)
Do not pause for it: keep starting workers as tickets unblock. Keep this file current after every merge and every
worker start. After a compaction: read this file first and continue from it.

## If the manager is a new session
Old workers' reports are lost. For each in-flight ticket: look at its branch/worktree (git log, git status). If the
branch has a final merge of the integration tip and a clean tree, start a fresh worker "finish and verify gates of
#<n> from tip <sha>"; otherwise "continue #<n> from tip <sha>". Treat any gate not recorded in a commit as not run.
Heartbeat: a session-only cron (:13/:43) in the old manager session; a new manager must create its own.

## Known environment issues
macOS firewall dialog for MPI: use MPIR_CVAR_NEMESIS_TCP_NETWORK_IFACE=lo0 HYDRA_IFACE=lo0. GPU=host on macOS hangs with
>1 OMP thread (QCF1): OMP_NUM_THREADS=1. Pass configure options as separate words. Flaky tests CT1 CT2 CT3 BT2 T19-2.
T20-1: SuperMUC testsuite CMake splits the AOT flag (build S3 tests by hand).

## Rule for later slot tickets that merge duplicated arithmetic (steering 2026-12-05, ADR 0009 amendment via #22)
Strict-flag (-fno-fast-math -ffp-contract=off) S1 bitwise + identical accept/reject decisions under production flags +
production round-off <= 1e-14 relative, reported each time. Pure moves/renames: bitwise under production flags, no exception.
