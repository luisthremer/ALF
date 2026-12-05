# Manager state for spec luisthremer/ALF#2 (read this after a restart)

Owner's weekend mandate (owner confirmed in the manager session 2026-12-05): goal = every ticket of #2 done by
Monday; decisions go to session "ALF GPU generality assessment" (reviewer), never to the owner; 1 h no answer ->
take own recommendation unless it changes physics, I/O format or a design principle (note it in the ticket).
Message reviewer only when blocked (batched), a real-device gate fails, or all done + tagged `luis/spec2-done-<date>`.
Sonnet for move/mechanical tickets, Opus for slot design (#20 #21 #22 #24 #27 #28). Worker reports <= 10 lines.
Clusters: SuperMUC-NG Ph2 <= 1000 GPU-h total, ledger in repo; CUDA gate `ssh nividia` (A30) or `ssh maksim`;
SYCL gate SuperMUC (first) or `ssh intel`; builds on `ssh melmac` <= 48 cores; never delete/overwrite remote dirs.
Device order: Intel, NVIDIA, AMD. Replay must pass once on SuperMUC + A30 before #19 starts.
#28 = option C for every supported model (helpers next to predefined obs, one definition, host bitwise; may reuse
term evaluator of Prog/obs_dev_mod.F90 on origin/cm/feat/p2-18-all-models-v2, not its Obs_dev_describe blocks).

Integration branch: cm/dev/readability-integrate (worktree ALF_WORKFOLDER/readability-integrate), draft PR #34 into
Code-modularity-GPU-luis. Ticket branches cm/dev/readability-<n>. Merge: git merge --no-ff, push, close ticket with
comment. Frontier: query open tickets with no open blockers (gh api graphql blockedBy).
Notes snapshot is committed to docs/ai/readability/notes/ at merges; this folder is the live copy.

## Log
- 2026-12-05 merged #16 (9aedeecf), #4 (f2c583fa). #8 closed (owner chose A). Tickets 19 20 21 25 26 28 30 got device gates.
- #5 done, re-checking skipped variants before merge. #6 running.
- 2940f165: #3 step 1 (CI per merge on integrate, macOS by hand) + notes committed. #28 set to option C, ready-for-agent.
- Heartbeat cron at :13/:43 in the manager session (session-only). Device gate agent running (branch cm/dev/readability-device-gate).
- Agents for #5, #6 and the device gate were stopped; new agents continue in the old worktrees (#5: agent-a2a7c63b863217685, #6: agent-a507263e5115610ff); the device gate restarts with a check for leftover jobs.
- merged #5 (1155e19a). Started #9 (Opus) and #12 (Sonnet).
