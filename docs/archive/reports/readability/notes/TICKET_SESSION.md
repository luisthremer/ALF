# Read this first: one fresh session per ticket of spec luisthremer/ALF#2 (from 2026-12-06)

The steering session "ALF GPU generality assessment" starts one session per ticket. You are that session. All files
named here are in /Users/luis/Documents/_WORK/Coding/ALF_WORKFOLDER/.readability-notes/ unless a path says otherwise.

## Order of reading
1. This file (all of it).
2. STATE.md: branches, closed tickets with their leftovers, cluster rules, known environment issues.
3. IMPLEMENTER_BRIEF.md (with its update section) and SLOT_TICKET_BRIEF.md (gates, bitwise rule, post-#21 section).
4. Your ticket with comments: `gh issue view <n> -R luisthremer/ALF --comments` (#30 carries notes from #19 #21 #24 #29).
5. The notes the briefs name (slots.md, device-memory.md, replay.md, settings.md, debug.md, slot-*.md, ...) and
   AGENTS.md of the repo.

## Standing rules (owner's weekend mandate)
- NEVER ask the owner. A decision you cannot take: message the steering session (SendMessage; find it with ListAgents)
  with the question and your recommendation. No answer in ~1 h and the recommendation changes no physics, no I/O
  format and no design principle: take it and note it on the ticket.
- Message steering only when: blocked on a decision, a real-device gate fails, a cluster login is stuck, or your ticket
  is done. No progress reports. When done: ONE line (ticket, merged at <integration tip>, gates in a few words, what is
  now unblocked).
- Priority inside the ticket: finite T, sequential updates, Ltau 0/1, every model; projector, global moves,
  Langevin/HMC keep working, second.
- Branches: work on `cm/dev/readability-<n>` from the tip of `cm/dev/readability-integrate`, in a worktree of your own
  (not the integration worktree ALF_WORKFOLDER/readability-integrate, which you only use to merge). Never merge
  `Code-modularity-GPU-luis` anywhere; never push to ALF-QMC/ALF (origin = the fork luisthremer/ALF). No canvas branches.
  PR #34 (integration -> Code-modularity-GPU-luis) is reviewed and merged by steering only.
- Do not start the speed phase.

## Gates (all before merging)
- S1 host bitwise (docs/ai/codemap/build.md section 2) against the integration tip you started from: noMPI, MPI,
  GPU=host, STAB3, LOG (+ Tempering/PP if you touch their path). Configure options as separate words; MPI on loopback;
  GPU=host with OMP_NUM_THREADS=1.
- Bitwise rule: pure moves and renames are bitwise under the production flags, no exception. If the ticket merges
  duplicated arithmetic: S1 bitwise under strict flags (testsuite/Build.tests/strict_s1.py, -fno-fast-math
  -ffp-contract=off), identical accept/reject decisions under production flags, production round-off <= 1e-14
  relative; report all three. ADR 0009 amendment.
- Host speed: Start run before/after, median of 5, report the ratio (instructions > +2 % on a hot path: ask steering).
- Real-device replay (seam S2) where the ticket has a device line (#25 #26 #28 #30, #23): SuperMUC-NG Ph2 SYCL first,
  then the A30 (`ssh nividia`, fallback `ssh maksim`), MI210 HIP compile only (the merge commit says so). Pure moves
  byte-identical before/after on the same machine. Copy volume vs testsuite/GPU.tests/sync_bytes.json. Wait for device
  jobs (Monitor / until-loop) and read the results before you merge.
- Clusters: SuperMUC at most 1000 GPU-h in total; append every job to docs/ai/readability/GPU_LEDGER.md. Login with the
  `supermuc2` skill: only one session runs the expect script, the others use plain ssh over the existing master; if
  the master is gone and someone else may be using it, message steering instead of fighting over it. Your own new
  remote sub-folder; never delete or overwrite remote directories. melmac at most 48 cores (scp to melmac was refused
  once by the permission classifier; do not work around a refusal). Never change firewall settings.
- ctest green in the variants you built (flaky: CT1 CT2 CT3 BT2 T19-2); CI check scripts pass.

## Done = merge and close (you do this yourself)
1. `git merge cm/dev/readability-integrate` into your branch (it may have moved: other ticket sessions merge too);
   re-run the gates if it brought code.
2. In ALF_WORKFOLDER/readability-integrate (local branch, no pull needed): check that your branch contains its tip, then `git merge --no-ff cm/dev/readability-<n>` with message "Merge cm/dev/readability-<n>:
   <what>, closes #<n>" + device line + Co-Authored-By line; `git push origin cm/dev/readability-integrate`
   (a "bypassed rule violations" remote line is normal). If another session merged in between, merge again, never force.
3. `gh issue close <n> -R luisthremer/ALF -c "<gates, what was not run> (by Claude)"`; leftovers for later tickets as a
   comment on that ticket (usually #30).
4. Update STATE.md (closed list, tip) and copy it to docs/ai/readability/notes/ in a `[skip ci]` commit.
5. One line to steering. Then stop.

## Shared notes
Write findings later tickets need to <topic>.md in this folder; scratch files only in your own sub-folder.
