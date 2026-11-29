# Branching rule: dev branch, canvas branch, merge

**Rule (owner, 2026-11-25).** Every change that is merged into `Code-modularity` (and later into
`Code-modularity-CPU` / `Code-modularity-GPU`) is written twice:

1. **Dev branch** `cm/dev/<feature>` — the real work. Commit as often as you like, iterate, fix,
   until the code is correct and CI is green.
2. **Canvas branch** `cm/feat/<feature>` — made fresh from the target branch after the dev branch
   works. Re-implement the change as a sequence of tasks, **one task per commit**, in the order
   a reviewer best understands it (a "red thread" from the start to the merge). Commits may be
   large, but each does exactly one thing. The canvas is written with full knowledge of the final
   code, so it can be cleaner than the history of the dev branch.

Only the canvas branch is merged.

## Before the merge

- [ ] `git diff cm/dev/<feature> cm/feat/<feature>` is empty (same files, same content). If the
      canvas is deliberately better (a comment, a name), port that back to the dev branch first.
- [ ] Every canvas commit builds (`git rebase -x 'make -j8 program' <target>` or equivalent).
- [ ] Fork CI is green on the canvas tip.
- [ ] One more test after CI (the feature's own check, e.g. a run or the scheme comparison).
- [ ] Merge with `git merge --no-ff cm/feat/<feature>` into the target; message
      `Merge cm/feat/<feature>: <one line>`.

## After the merge: archive

```bash
git tag -a archive/cm/<feature>/dev  cm/dev/<feature>  -m "<what was tried here; merged as <merge sha>; results in <path>>"
git tag -a archive/cm/<feature>/feat cm/feat/<feature> -m "Canvas of <feature>, merged into <target> as <merge sha>"
git push fork archive/cm/<feature>/dev archive/cm/<feature>/feat
```
Add a row to the table below. Then delete both branches, on the fork and locally
(standing yes of the owner, 2026-11-26), but only when all of these hold:
- the canvas is merged (its tip is an ancestor of the target branch);
- `archive/cm/<feature>/dev` and `archive/cm/<feature>/feat` are on the fork and point exactly at the
  branch tips (`git ls-remote fork 'refs/tags/archive/cm/<feature>/*'`);
- no worktree has the branch checked out and no open pull request uses it as head.

```bash
git push fork --delete cm/dev/<feature> cm/feat/<feature>
git branch -D cm/dev/<feature> cm/feat/<feature>
```
Every other branch (R&D, production, backups, anything without an archive tag) is deleted only after
the owner says yes for that branch.

Several dev branches per feature are fine (`cm/dev/<feature>-<part>`); larger efforts may use an
integration branch (`cm/dev/<feature>-integrate`) before the single canvas.

## Archive

| Feature | Target | Merge | Dev tag | Canvas tag | What it did |
|---|---|---|---|---|---|
| ai-docs | Code-modularity | `c771d98a` (2026-11-25) | `archive/cm/ai-docs/dev` | `archive/cm/ai-docs/feat` | AGENTS.md, CLAUDE.md, docs/ai (code map, branching rule, tools, phase-2 brief and roadmap), KNOWN_ISSUES.md |
| lowrank | Code-modularity | `2bb0258a` (2026-11-25) | `archive/cm/lowrank/dev` | `archive/cm/lowrank/feat` | native delayed/submatrix update (`lowrank_update_mod`, `Sequential_scheme`, `N_delay`), tests, documentation |
| det-phase | Code-modularity | `aef50743` (2026-11-26) | `archive/cm/det-phase/dev` | `archive/cm/det-phase/feat` | CPU determinant phase without underflow for large N (DET_C), phase guard; CI green on `eed184aa` |
| known-issues | Code-modularity | `ad861fc9` (2026-11-26) | `archive/cm/known-issues/dev` | `archive/cm/known-issues/feat` | bug-hunt findings in KNOWN_ISSUES.md with classes A/B/C; owner rules for bugs, status and ideas (docs only) |
| nan-guards | Code-modularity | `f8dbc251` (2026-11-26) | `archive/cm/nan-guards/dev` | `archive/cm/nan-guards/feat` | class-A fix H1: NaN/Inf checks of Green functions and UDV scales by bit pattern; CI green on `5defa12a` (run 45785448080) |
| lowrank-fastest | Code-modularity | `eaf94e27` (2026-11-26) | `archive/cm/lowrank-fastest/dev` | `archive/cm/lowrank-fastest/feat` | P2.2 step 2: `Sequential_scheme = "auto"` (submatrix if every eligible vertex is diagonal, else delayed), timings; CI green on `0865524b` (run 45791629146) |
| cg-alf-plan | Code-modularity | `c2efcce5` (2026-11-26) | `archive/cm/cg-alf-plan/dev` | `archive/cm/cg-alf-plan/feat` | CG-ALF plan (P2.9) with the results of E0-E4 on Helma H100, GPU-hour ledger (docs only; non-.md tree equals green `0865524b`) |
| p23-split | Code-modularity | `40b05e46` (2026-11-26) | `archive/cm/p23-split/dev` | `archive/cm/p23-split/feat` | ROADMAP: P2.2 and P2.3 done; split point of `Code-modularity-CPU` / `-GPU` (docs only) |
| branch-delete-rule | Code-modularity-CPU | `b64e88b2` (2026-11-26) | `archive/cm/branch-delete-rule/dev` | `archive/cm/branch-delete-rule/feat` | rule: merged and tagged `cm/*` branches are deleted right after the merge (docs only; `Code-modularity-GPU` fast-forwarded to it) |
| inbox-tasks | Code-modularity-CPU | `fc8561cf` (2026-11-26) | `archive/cm/inbox-tasks/dev` | `archive/cm/inbox-tasks/feat` | CG-ALF tasks T3 (fast `Op_V_is_symmetric`) and T4 (production guards) from the idea inbox; inbox read every two hours (docs only) |
| manager-tools | Code-modularity | `ef77fc51` (2026-11-26) | `archive/cm/manager-tools/dev` | `archive/cm/manager-tools/feat` | owner's folder `manager_tools/` (network graph tool, STATUS.md and IDEAS.md moved from alf-ops); docs point there |
| status-in-manager-tools | Code-modularity-CPU | `2cb655e2` (2026-11-26) | `archive/cm/status-in-manager-tools/dev` | `archive/cm/status-in-manager-tools/feat` | docs point to `manager_tools/` for status and ideas; plugin decisions (docs only) |
| gpu-plan | Code-modularity-CPU | `7782f8fe` (2026-11-26) | `archive/cm/gpu-plan/dev` | `archive/cm/gpu-plan/feat` | P2.4 plan `P2_4_GPU_PLAN.md`, probe of the GPU path on the host (docs only) |
| plan-decisions | Code-modularity-CPU | `038e442a` (2026-11-26) | `archive/cm/plan-decisions/dev` | `archive/cm/plan-decisions/feat` | P2.4 plan with the owner's decisions D1-D3 (docs only) |
| mt-all-lines | Code-modularity-CPU | `7868f455` (2026-11-26) | `archive/cm/mt-all-lines/dev` | `archive/cm/mt-all-lines/feat` | `manager_tools/` on all three lines, `sync.sh`; archive rows (docs only) |
| phase6-sync | Code-modularity-CPU | `095b21a6` (2026-11-26) | `archive/cm/phase6-sync/dev` | `archive/cm/phase6-sync/feat` | Fakher's `Code-modularity_Phase6` up to `fa21b3c0` (6G.E1-E7 linalg wrappers, STAB1 projector fix) |
| b-batch-1 | Code-modularity-CPU | `bfe5aeaf` (2026-11-26) | `archive/cm/b-batch-1/dev` | `archive/cm/b-batch-1/feat` | B bugs H3 H4 H6 H7 M1 M2 M3 M4 with regression tests |
| gpu-build | Code-modularity-GPU | `fe2aec86` (2026-11-26) | `archive/cm/gpu-build/dev` | `archive/cm/gpu-build/feat` | P2.4 step 1a: `GPU=none|host` build switch |
| cgalf-ideas | Code-modularity-CPU | `03457396` (2026-11-26) | `archive/cm/cgalf-ideas/dev` | `archive/cm/cgalf-ideas/feat` | CG-ALF ideas I11-I13 (docs only) |
| gpu-state | Code-modularity-GPU | `eb5b1022` (2026-11-26) | `archive/cm/gpu-state/dev` | `archive/cm/gpu-state/feat` | P2.4 step 1b: `gpu_state_mod`, device mirror of model and walker (Hubbard), CI job `gpu_host`; CI green on `984e3833` (run 45838961102) |
| gpu-wrap-update | Code-modularity-GPU | `0c222961` (2026-11-26) | `archive/cm/gpu-wrap-update/dev` | `archive/cm/gpu-wrap-update/feat` | P2.4 step 1c: `gpu_wrap_mod`, `gpu_update_mod`, `gpu_lowrank_mod` (device wraps, local updates, delayed/submatrix), Wrapgr hooks, `la_zgemm_cr`; CI green on `10d21073` (run 45854274445) |
| gpu-stab | Code-modularity-GPU | `36d17988` (2026-11-26) | `archive/cm/gpu-stab/dev` | `archive/cm/gpu-stab/feat` | P2.4 step 1d: `gpu_stab_mod` (device UDV stabilisation, LU phase as `LU_PHASE_SAFE`), `la_zqrpp`, `la_dznrm2`, `Control_PrecisionG_vals`, test-only `QR_PREPIVOT`; CI green on `fc0bcd0b` (run 45868504866) |
| owner-decisions | Code-modularity-CPU | `255251ff` (2026-11-26) | `archive/cm/owner-decisions/dev` | `archive/cm/owner-decisions/feat` | owner decisions of the QUESTIONS interview in the plans: D4, S1 (step 1f), CPU-line queue, CG-ALF T5-T11 (docs only) |
| p25-features | Code-modularity-GPU | `9ebe5897` (2026-11-26) | `archive/cm/p25-features/dev` | `archive/cm/p25-features/feat` | P2.5 GPU feature table, first draft (docs only) |
| cgalf-t6-t1 | Code-modularity-CPU | `e58a99bd` (2026-11-26) | `archive/cm/cgalf-t6-t1/dev` | `archive/cm/cgalf-t6-t1/feat` | CG-ALF T6 (cross-slice: sound, not faster on the CPU) and T1 (stabilisation survey) results (docs only) |
| gpu-obs-tau | Code-modularity-GPU | `b75f9d91` (2026-11-26) | `archive/cm/gpu-obs-tau/dev` | `archive/cm/gpu-obs-tau/feat` | P2.4 step 1e: `gpu_obs_mod` (device observables incl. local h0, H7 weights), `gpu_tau_mod` (device tau pass), env allow-list pruned; CI green on `cb50dc68` (run 45876811655) |
| prepare-sim | Code-modularity-CPU | `954ba129` (2026-11-26) | `archive/cm/prepare-sim/dev` | `archive/cm/prepare-sim/feat` | `Scripts_and_Parameters_files/Start_PP/` with `prepare_sim.py` (general PARALLEL_PARAMS helper, CPU-line queue item 2); CI green on `e415422f` (run 45875219107) |
| gpu-hopd-optin | Code-modularity-GPU | `a576c1b6` (2026-11-26) | `archive/cm/gpu-hopd-optin/dev` | `archive/cm/gpu-hopd-optin/feat` | G2: dense hopping product `Hd` opt-in (`ALF_GPU_HOPD=1`); G3: device precision check uses `G_thresh`; CI green on `7915d429` (run 45881567484) |
| unstable-threshold | Code-modularity-CPU | `73fb16b8` (2026-11-26) | `archive/cm/unstable-threshold/dev` | `archive/cm/unstable-threshold/feat` | `ALF_UNSTABLE_THRESHOLD` (env) sets the G precision abort threshold (default 10), test 45; CI green on `596fcc50` (run 45871811810); GPU line merge `39384898` |
| gpu-s1 | Code-modularity-GPU | `a3e1220f` (2026-11-26) | `archive/cm/gpu-s1/dev` | `archive/cm/gpu-s1/feat` | P2.4 step 1f (S1): CGR phase from the tracked det(U), no LU; CI green on `1f77ab4a` (run 45886167489, 30/30); the LU removal is the single commit `789fe086` (`git revert 789fe086` restores the LU version); GPU=none byte-identical |
| trace-updates | Code-modularity-CPU | `0440f859` (2026-11-26) | `archive/cm/trace-updates/dev` | `archive/cm/trace-updates/feat` | `Trace_updates_mod`, debug trace of Metropolis decisions (`ALF_TRACE_UPDATES`, all code behind the macro, default build unchanged); CI green on `3ba157df` (run 45888075085); GPU line merge `0bc71e66` |
| alf-exit | Code-modularity-CPU | `7466aa71` (2026-11-26) | `archive/cm/alf-exit/dev` | `archive/cm/alf-exit/feat` | `alf_exit`: clean exit with status; invalid `ALF_UNSTABLE_THRESHOLD` exits 2; CI green on `395bd827` (run 45890618713); GPU line merge `04c26bce` |
| timers | Code-modularity-CPU | `1576be3c` (2026-11-26) | `archive/cm/timers/dev` | `archive/cm/timers/feat` | `Timers_mod`, exclusive stack timers behind `ALF_TIMERS` (CPU-line queue 4, base of CG-ALF T8; temporary tool); default build byte-identical; CI green on `a7ed7113` (run 45894236283); GPU line merge `1fbe8cde` (conflict in `qmc_sweep_mod` resolved) |
| b-batch-2 | Code-modularity-CPU | `bce3cfbe` (2026-11-26) | `archive/cm/b-batch-2/dev` | `archive/cm/b-batch-2/feat` , `archive/cm/b-batch-2/feat-prerebase` | B bugs batch 2: H5 G wrapped outside the sequential range, M5 stop on Langevin/HMC no-op parameters, M6 Precision Green warning, MK `Prog` rebuilt after module changes; canvas renamed `cm/feat/b-batch-2-rebased` (tag `feat` points at it; the pre-rebase canvas is the tag `feat-prerebase`); default path bitwise (`Wrapgr_PlaceGR` is a no-op for equal ends); CI green on `f5950603` (run 45900600928); GPU line merge `b57da795` |
| p25-evidence | Code-modularity-GPU | `aecd9d1b` (2026-11-26) | `archive/cm/p25-evidence/dev` | `archive/cm/p25-evidence/feat` | P2.5 GPU=host run evidence, 107 runs (54 works, 49 refused, 4 stops, 0 wrong results) (docs only, no CI) |
| p26-stab | Code-modularity-GPU | `b20674d5` (2026-11-27) | `archive/cm/p26-stab/dev` | `archive/cm/p26-stab/feat` | STAB3 on the GPU path (CGR/CGR2_2 with D+/D-, host ZGEQP3); STAB1/2 still refused |
| p28-fuzz | Code-modularity-CPU | `a218e35c` (2026-11-27) | `archive/cm/p28-fuzz/dev` | `archive/cm/p28-fuzz/feat` | P2.8 round 1: input fuzzing harness `testsuite/fuzz`, size limits, fixes Z1-Z7 (Z8-Z10 open, C); CI 46021305301 |
| g11 | Code-modularity-CPU | `f708694b` (2026-11-27) | `archive/cm/g11/dev` | `archive/cm/g11/feat` | G11: CPU delayed/submatrix rank-r accept in Upgrade2's grouping; CI 46035079864 |
| p26-projector | Code-modularity-GPU | `562a24f0` (2026-11-27) | `archive/cm/p26-projector/*` | `archive/cm/p26-projector/*` | Projector (WF_L/WF_R, CGRP on the device); NBin test fix; `sp-standard` floor 5e-10 |
| mac-accelerate | Code-modularity-CPU | `f777bd59` (2026-11-27) | `archive/cm/mac-accelerate/dev` | `archive/cm/mac-accelerate/feat` | Q19: `ALF_MAC_BLAS` (default Accelerate = unchanged), benchmark, Metal note; KNOWN_ISSUES MAC1 (f9de0972) |
| gpu-g11 | Code-modularity-GPU | `c66dbe1e` (2026-11-27) | `archive/cm/gpu-g11/dev` | `archive/cm/gpu-g11/feat` | G11 on the device (`k_gen_accept` X/Tri) + CPU line f9de0972; 62-rank-r-precision delayed 18.1x -> 0.99x; floors 5e-10 for sp-delayed/submatrix-N4; CI 46070275942 |
| intel-p26-check | Code-modularity-GPU | `34a31f2b` (2026-11-28) | — | `archive/cm/intel-p26-check/feat` | P2.5 Intel Max 1550 column of GPU_FEATURES (docs only); KNOWN_ISSUES G9 Max 1550 numbers |
| p26-tempering | Code-modularity-GPU | `bca2d8e9` (2026-11-28) | — | `archive/cm/p26-tempering/feat` | Tempering (replica exchange without PP) on the GPU path, CI job gpu_host_tempering |
| gpu-amd-g10 | Code-modularity-GPU | `1b27f175` (2026-11-28) | `archive/cm/gpu-amd-g10/dev` | `archive/cm/gpu-amd-g10/feat` | G10 on GPU=amd: HIP `alfhk_rk_accept` in Upgrade2's grouping; CI 46091222790 |
| p26-langevin | Code-modularity-GPU | `4027f2e2` (2026-11-28) | `archive/cm/p26-langevin/dev` | `archive/cm/p26-langevin/feat` | Langevin part A: field type 3 vertices, force pass, storage reset on the device; CI 46151285947 |
| p26-global | Code-modularity-GPU | `c5fe4bff` (2026-11-28) | `archive/cm/p26-global/dev` | `archive/cm/p26-global/feat` | Global_tau moves + Propose_S0 on the GPU path; Global_moves refused; CI 46159506885 |
| p24-step3 | Code-modularity-GPU | `09318389` (2026-11-28) | `archive/cm/p24-step3/dev` | `archive/cm/p24-step3/feat` | One e2e tolerance rule max(1e-11, 100 PG, 30 null), TOL_FLOOR removed; la_device_sync/finalize; CI 46166148250 |
| p262-scheme | Code-modularity-GPU | `59b9e427` (2026-11-28) | `archive/cm/p262-scheme/dev` | `archive/cm/p262-scheme/feat` | Sequential_scheme auto on the GPU path: submatrix if all vertices diagonal, else standard; CI 46171916510 |
| p24-step4 | Code-modularity-GPU | `93665b06` (2026-11-29) | `archive/cm/p24-step4/dev` | `archive/cm/p24-step4/feat` | Timers_mod/ALF_TIMERS removed (last tree: tag `archive/timers-mod`); CI 46195759504 |
| p28-round2 | Code-modularity-CPU | `231de25f` (2026-11-29; into GPU `cc38c804`) | `archive/cm/p28-round2/dev` | `archive/cm/p28-round2/feat` | P2.8 round 2 bug hunt: parameter edges, fpe/fcheck/valgrind/ASan, differential, concurrency; Z11 fixed, Z12/Z13 open (C); CI 46203355698 |
| ft-phase-table | Code-modularity-CPU | `74775b75` (2026-11-29; into GPU `06fca1d8`) | `archive/cm/ft-phase-table/dev` | `archive/cm/ft-phase-table/feat` | Fourier_R_to_K phase table + OpenMP over (tau, orbital pair), bitwise; 4x on the transform; OpenMP path skipped below 256 sites (valgrind), so threaded path not under valgrind; CI 46208882571 |
| t12-walker-gpu-b | Code-modularity-GPU | `ef03adaf` (2026-11-29) | `archive/cm/t12-walker-gpu-b/dev` | `archive/cm/t12-walker-gpu-b/feat` | T12 part B: B0 batched ZGEMM bitwise on H100, B1 device state per walker (N_walkers > 1 on host/nvidia); B2 not done; CI 46216379761 |
| p26-g10-probe | — (deleted, Q18) | — | `archive/cm/p26-g10-probe/dev` | — | G10 probe branch, kept only as tag |

## Docs merged from `rd/` branches (no archive tags)

| Branch | Target | Merge | What it did |
|---|---|---|---|
| `rd/cgalf-t4` | Code-modularity-GPU | `d8a769eb` (2026-11-26) | CG-ALF T4: review of the Intel production guards (docs only, `[skip ci]`) |
| `rd/cgalf-t5` | Code-modularity-GPU | `826dd301` (2026-11-26) | CG-ALF T5: tracked-phase check, 62 cases, max abs(tracked - LU) 8.1e-15 (docs only, `[skip ci]`) |
| `rd/lowrank-cross-slice` | — (not merged) | — | kept on owner decision Q13; same commit as `gpu-port` `078d806b` |
