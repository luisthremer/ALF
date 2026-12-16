# Manager state for spec luisthremer/ALF#2 (readable ALF) - read this first after a restart
Updated 2026-12-06 (after the code review merge). Full history: STATE_LOG_2026-12-05.md (same folder). Repo copy: docs/ai/readability/notes/.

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
Integration: cm/dev/readability-integrate (worktree ALF_WORKFOLDER/readability-integrate), tip 599f64cf (code review merge; + STATE docs commit), draft PR #34
-> Code-modularity-GPU-luis. CI (full matrix) runs on each push to the integration branch. Ticket branches
cm/dev/readability-<n> in worktrees under ALF_WORKFOLDER/.bare/.claude/worktrees/agent-*.

## Tickets
Closed (merged): #4 #5 #6 #7 #8(owner chose A) #9 #10 #12 #13(loop stays per routine, noted) #14 #15 #16 #17 #18 #19 #20 #32 #11 #24 #27 #22(strict-flag S1 rule, ADR 0009 amendment, T22-1) #21(device_memory_mod; open for #30: tempering replay has no byte record, backend-private maps not counted) #29(slots langevin_forces, walker_sync; Device_host_sweep left for #30) #23(device variants = plain names, host = <name>_host; T23-1) #25(householder_qr/openmp_offload; leftovers on #30) #28(option C all models; T28-1 AMD dimer step on host) #26(slot time_displaced, gpu_tau_pass deleted; leftovers on #30, notes slot-tau.md) #30(Prog/gpu dissolved by pure moves, device_path_mod, check_vendor_names.py ALLOW list owned by #35, six red CI jobs fixed T30-1..3; leftovers on #31 #33 #35). #33(agent rules + code map, codemap/accelerate.md; tip f1606ece; leftovers named on #31 #35). #31(walker groups W1: walker_group_size in the acceleration file divides N_walkers, every step takes the group, device path runs groups of one; merged 59ab686d; notes walker-groups.md; leftover on #35). #35(kernel table accel_kernels_mod, own kernels in backends/, Accel_limit, OMP_DEV_ALLOC; merged aa30cba2; ALLOW list: 3 compiler work-arounds with reasons; KONDO/TV owned by speed phase; leftovers: HIP kernels beyond the S3 set untested on a device, blk_* provisional).
In flight: none from the old manager session (it stopped after #28, 2026-12-06).
Cold-start resume (fresh manager, old workers gone): for each ticket above run `git -C <worktree> log --oneline -8` and
`git -C <worktree> status --short`. Do NOT discard uncommitted work: a fresh worker started in that same worktree
(cd into it, no isolation) commits it first. If the tip contains the integration tip and the last commit records gates
on SuperMUC + A30 (+ MI210 compile) -> start a worker "verify host gates of #<n> at <tip> and report"; else "continue
#<n> from <tip>: read SLOT_TICKET_BRIEF.md and the ticket, finish, run all gates". Treat any gate not recorded in a
commit message or GPU_LEDGER.md as not run. Before merging, check the branch contains the current integration tip.
Next: #30 (29 28 26 25 23 all merged: unblocked)
#31 (30), #33 (30). Code review DONE (merged 599f64cf, branch cm/dev/readability-review): code-review high over
Code-modularity-GPU-luis...integrate, 8 findings; fixed 3 (long env value ignored in check_env_row; Accel_check
var_status(0) for an undeclared default variant; make tidy missed householder_qr_device_mod); open as KNOWN_ISSUES
CR2-1 (Accel lines > 256 cut), CR2-2 (spurious moved hint), class C; 4 rejected after reading the code. CT1/BT2 flake of
43-prog-checks-fail fixed (shared seeds file; one directory per case). Gates: S1 bitwise 5 variants, ctest, CI checks.
PR #34 review item (steering, 2026-12-06, merged 97f8e59d, branch cm/dev/readability-pr34-b): issue #36 (needs-triage, not spec #2) names the 23 HIP kernels outside the S3 set, KNOWN_ISSUES T35-1; strict_s1 counts "[results change]" only in the subject of the commit under test and prints the commits using it (red on a planted change, green on the tip).
CI red at 97f8e59d (Intel PP job, ctest 81, 3 of 38 runs exit 255) = flake KNOWN_ISSUES CT4: rerun of the same job green (42/42), local GNU PP green; merged 63e0d96b (branch cm/dev/readability-ci81): compare_schemes prints the stdout tail of stopped runs.
Next: message steering to merge PR #34, tag luis/spec2-done-<date>.

## Mode from 2026-12-06 (owner decision via steering): one fresh session per ticket
Steering starts one session per ticket; that session reads TICKET_SESSION.md first and merges/closes its own ticket.
The old manager session finished #23 #25 #28 and stopped ( no new workers, heartbeat cron deleted): merge, close, update this file; no line to steering after merges (a dispatcher watches issue states and starts #26 #30 #31 #33); message steering only for a decision, failed device gate or stuck login; stops after #28.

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
