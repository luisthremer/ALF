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
- device gate passed (SuperMUC 0.51 GPU-h, A30), merged; ledger docs/ai/readability/GPU_LEDGER.md. Tempering replay not yet run on devices.
- Reviews: the steering session reviews and merges PR #34 (integration -> Code-modularity-GPU-luis). Message it when a merge is wanted, at the latest before the done-tag, with one line per ticket (gate results, anything skipped or blocked by the environment). Worker branches are merged into integrate by the manager as before.
- Wake rule: message the steering session at once whenever I would otherwise wait (PR to accept, decision, failed device gate, stuck cluster login, all done); keep working on everything else meanwhile.
- merged #12. #13 waits for nothing else now -> start.
- merged #9 (combined with #12 verified: noMPI 122, GPU=host 183). Start #10.
- merged #6. Start #7 (analysis tree) and #15 (settings tracer bullet).
- merged #7 (vendor-link gap noted on #19).
- HANDOVER DUE (manager context > 150k): once #10, #13, #15 report and are merged, hand over to a fresh manager (handoff skill); start no new workers in the old session after that. Frontier then: #11 (after #10), #14 (after #10+#12), #17 (#15+#16), #19 (#6+#15).
- merged #13 (loop stays per routine, noted on ticket).
- merged #15 (d: GPU INFO box new in info). Started #17 (debug build, Opus) and #19 (accelerate interface, Opus). Manager stays in this session past 150k because subagent reports only reach this session; hand over when no worker runs.
- merged #10. Started #11 (tempering/PP module) and #14 (entanglement replica).
- merged #17. Started #18 (remaining switches).
- merged #14.
- merged #18. #19 must reconcile with #18's env-reads check when it merges integrate.
- merged #19 (3.48 GPU-h used). Follow-up on #19 branch: HIP #if in qmc_setup -> backend; build.md names. Started #20 (Opus).
- merged #19 follow-up. ALF_GPU blocks in qmc_setup noted on #30.
