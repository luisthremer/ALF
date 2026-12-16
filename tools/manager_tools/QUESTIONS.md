# Open questions for the owner (2026-11-26)

Short form on the progress page ("Needs you"). Answer there or in the chat with the number, e.g. "Q11 yes".

## Open

(none)

## Decided 2026-11-29 (owner's chat answers to the register Y-items)

- **Y2 / P2.5:** "Also it should have a CPU column and everything that is done everywhere can be archived in the file."
  Intel login not answered: Intel column stays "untested, needs login" (open on the page).
- **Y3:** "Delete" -> fork branch `cm/dev/p26-global-r3` (23260108) deleted.
- **Y4:** "Okay, archive." -> mac-accelerate session was already archived.
- **Y5-Y7:** "Uhm, I acknowledge this."  **Y8/Y9:** "I will leave them off for now."  **Y10:** "Not yet." (parked)
- **Y11:** "Okay." -> SuperMUC session told to push its benchmark branches to fassaad/juelich.
- **Y12:** "How large is this change?" -> answered (one word in configure.sh + needs Homebrew OpenBLAS); decision open on the page.
- **Y13:** "Delete." -> old Intel-line items (V7 1e-13 limit for Mz=F, LRZ ticket 273051, det-phase fix on intel-batched) dropped.
- **.handoff archive:** "Okay" -> history files moved to `.handoff/archive/` (manager worktree, not in git).
- **Priorities:** GPU feature parity with the CPU "is the most important part"; fixing all bugs "is the second most important".
- **T4 production guards:** "Move to CG ALF" -> now CG-ALF tasks T4.1-T4.6.
- **Bookkeeping:** "Consolidate everything to the old artifact and remove the stale files." -> register moved onto the
  progress page; `tools/manager_tools/STATUS.md` removed.

## Decided (interview 2026-11-26; record with your exact words in the session notes)

- **D4 (Q1): option (b).** The 8 unguarded CPU-path changes of gpu-port come later as separate CPU-line features (one
  roadmap line each). Exceptions: (1) `QR_PREPIVOT` may come in P2.4 steps 1d/1e as a test-only flag, default off
  (GPU=none stays byte-identical); (2) `ALF_UNSTABLE_THRESHOLD` goes first in the CPU-line queue as its own small
  feature. `N_boot` rather with the MaxEnt branch; `Op_V_is_symmetric` = CG-ALF T3.
- **S1 (Q3): yes, option (a).** "Okay, just do it." Own feature after step 1d of P2.4. No LU: document the tracked phase
  (why no LU; invariant: U stays the exact product of the tracked reflectors; check mode). CG-ALF task: check that
  tracking is the right choice in general. Also wanted for CG-ALF: the LU-free phase on the CPU line.
- **Q11:** "Yes, that is what I meant": the same tracked-phase method on every vendor where possible, not a per-vendor
  patchwork. And: "the commit for no Lu has to be a single commit! so that it can be undone later!" (one commit that a
  single `git revert` removes).
- **Q4a:** `prepare_sim.py` is a general PARALLEL_PARAMS helper, not GPU- or model-specific: own feature (CPU line,
  newest version from gpu-port `Scripts_and_Parameters_files/Start_PP/`, with the Helma documentation).
- **Q4b:** "Yes, default, but report in info file!" Intel switches `ALFSH_OBSCORR=1`, `ALFSH_BLKFUSE=5`, `ALFSH_BLKPF=1`
  on by default in P2.4 step `gpu-intel` after their own check on Max 1550; active values written to the `info` file.
  CG-ALF: port the Intel ideas to CUDA/AMD; timing flag, fixed benchmark list, start-up auto-selection, mechanism for
  new hardware.
- **Q4c:** investigate the `Mz = T` deviation on Intel (L6 1.36e-10, L12 1.21e-9: grows with L) with claude-bughunter
  (Claude asks you to switch it on then).
- **Q4d:** delayed and submatrix updates for every model first (Kondo, tV, Spin_Peierls: ticket 407 / 401-A), then a
  benchmark of which scheme is best. `Lowrank_cross_slice`: investigate now in a parallel CG-ALF research branch
  (mathematically sound? fastest on CPU and GPU?), within the WIP limit.
- **Q12:** claude-bughunter for Q4c: Claude asks you to switch it on when the `Mz = T` investigation starts (P2.4 step
  `gpu-intel`).
- **Q14 (T1):** "Yes" (button on the progress page, 2026-11-26 20:14 UTC). Measure the stabilisation candidates
  (pre-pivoted unpivoted QR, CholeskyQR2 after scale separation, adaptive Nwrap) on the Helma H100, preempt partition,
  a few GPU-hours: cost per stabilisation and Precision Green against Nwrap at L = 24 and 32. Session cgalf-research.
- **Q15 (Q12):** "Yes" (button on the progress page, 2026-11-26 20:53 UTC): claude-bughunter for the Intel `Mz = T`
  investigation (gpu-intel, its section 6).
- **Q13 (T6):** "Don't merge into master, but leave it in its own branch for now." (chat, 2026-11-26 ~22:15). `Lowrank_cross_slice`
  is not brought to the CM lines; it is kept on branch `rd/lowrank-cross-slice` (= gpu-port 078d806b, where the code lives:
  `Lowrank_update_mod`, `Wrapgr_mod`, `QMC_runtime_var_mod`).
- **Q16:** "Yes" (button, 2026-11-26 21:19 UTC): the manager reviews compile-only CI-workflow commits (melmac's deploy key has no
  `workflow` scope) and pushes them from the Mac. **Q17:** "Yes replace it, it can never use my real address!" (chat): commit
  6a6d8f55 rewritten to you@example.com (be59af4f); rule: no commit ever carries the real address.
- **Q6:** GitHub plugin switched off by you (2026-11-26).
- **Q2, Q5, Q7, Q8, Q9, Q10: closed.** Upstream issues posted (#662, #663); `luisthremer/alf-ops` already deleted; research
  plugins off; Fakher asked about ALF-QMC/ALF#660 and #655 (branches `fix/det-c-underflow`, `docs/ai-development-rules`
  stay until merged/closed); Trash emptied, local alf-ops clone moved to the Trash; cluster logins asked for when P2.4
  step 2 needs them.
- Earlier: D1 dispatch in `linalg_mod`, D2 `GPU=host`, D3 Hubbard only (2026-11-26).
- **Q18, Q19, W-smuc-grant-bench:** "All questions that need me are answered with yes." (chat, 2026-11-27 ~19:30). Q18: probe branch
  `cm/dev/p26-g10-probe` (ff3812d1) deleted, kept as tag `archive/cm/p26-g10-probe/dev`. Q19: macOS Accelerate (AMX, FP64) backend
  + 1-page Metal note, branch `cm/feat/mac-accelerate`, new session. Grant: smuc-grant-bench updates
  `fassaad/juelich` SuperMUC_Phase2_Conversion_2026 with the final beta = 4 and beta = L reports.
- **Q20:** "it is ok!" (owner chat 2026-11-28 ~13:40): SuperMUC grant benchmarks used about 60 node-hours instead of the ~8 approved; accepted in hindsight.
