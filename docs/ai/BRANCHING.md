# Branching rule: feature branch, merge

**Rule (owner, 2026-11-25; canvas branch removed by the owner on 2026-12-05).** Every change is written on one
feature branch and merged from there. There is no separate clean canvas branch any more.

- **Feature branch** `cm/feat/<feature>` (CI runs on its pushes) or, for work checked only locally,
  `cm/dev/<feature>` (no CI). Several branches per feature are fine (`cm/dev/<feature>-<part>`); larger efforts
  use an integration branch (`cm/dev/<feature>-integrate`) that collects them.
- Commit as you go; each commit does one thing and says so (see "Commits" in `AGENTS.md`).

## Before the merge

- [ ] The tip builds and the checks of "Checks before you say done" in `AGENTS.md` pass.
- [ ] Fork CI is green on the last commit that changed code (for `cm/feat/*`), or the local checks are recorded.
- [ ] One more test of the feature itself (e.g. a run or the scheme comparison).
- [ ] Merge with `git merge --no-ff <branch>` into the target; message `Merge <branch>: <one line>`.

## After the merge

GitHub deletes the head branch of a merged PR by itself (repository setting `delete_branch_on_merge`, on since
2026-12-11). Nothing more to do: no tag, no manual delete, no table row. The commits stay reachable through
`refs/pull/<N>/head`. `gh pr merge --delete-branch` is not needed.

A merge done by hand (`git merge --no-ff`, no PR) is the exception: delete the branch yourself afterwards, only when
it is merged, no worktree has it checked out and no open pull request uses it as head.

## Branches without a merged PR: archive tag

A branch that goes away **without** a merged PR (R&D, backups, abandoned work) gets an annotated tag on its tip first:

```bash
git tag -a archive/<branch> <branch> -m "<what it was; why it goes away; results in <path>>"
git push origin archive/<branch>
```
`origin` is the owner's fork `luisthremer/ALF` (itself a fork of `ALF-QMC/ALF`). Nothing is pushed to `ALF-QMC/ALF`.
The tag message is the record; do not add a table row. Other branches (R&D, production, backups) are deleted only after
the owner says yes for that branch.

Branches archived from 2026-12-11 on: index in `docs/archive/README.md`.

Rows before 2026-12-05 list a dev tag and a canvas tag from the old two-branch rule; rows from 2026-12-05 on have one
tag per branch (table "Archive since 2026-12-05" further down). These old tables stay as they are.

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
| manager-tools | Code-modularity | `ef77fc51` (2026-11-26) | `archive/cm/manager-tools/dev` | `archive/cm/manager-tools/feat` | owner's folder for status and ideas (STATUS.md and IDEAS.md moved from alf-ops; now `docs/ai/manager/`); docs point there |
| status-in-manager-tools | Code-modularity-CPU | `2cb655e2` (2026-11-26) | `archive/cm/status-in-manager-tools/dev` | `archive/cm/status-in-manager-tools/feat` | docs point to the owner's folder (now `docs/ai/manager/`) for status and ideas; plugin decisions (docs only) |
| gpu-plan | Code-modularity-CPU | `7782f8fe` (2026-11-26) | `archive/cm/gpu-plan/dev` | `archive/cm/gpu-plan/feat` | P2.4 plan `P2_4_GPU_PLAN.md`, probe of the GPU path on the host (docs only) |
| plan-decisions | Code-modularity-CPU | `038e442a` (2026-11-26) | `archive/cm/plan-decisions/dev` | `archive/cm/plan-decisions/feat` | P2.4 plan with the owner's decisions D1-D3 (docs only) |
| mt-all-lines | Code-modularity-CPU | `7868f455` (2026-11-26) | `archive/cm/mt-all-lines/dev` | `archive/cm/mt-all-lines/feat` | the owner's folder (now `docs/ai/manager/`) on all three lines; archive rows (docs only) |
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

## Archive since 2026-12-05

One tag per branch, `archive/cm/<feature>`, annotated, on `origin`. The table below has the 51 branches archived on
2026-12-11 (28 in the first round, 23 in the second); all were merged and had no worktree with changes and no open pull
request. For each one the tag sits exactly on the old branch tip, the tip is contained in `Code-modularity-GPU-luis`
(`50f9d7cd`), and the branch name was deleted on `origin`. Target is the branch it was merged into; the `warp-*` and
`coverage-*` rows went into the integration branch `cm/dev/coverage-integrate`, which is merged and still kept (it is the
base of open pull request #116).

To bring one back: `git push origin 'archive/cm/<feature>^{commit}':refs/heads/<branch>`.

| Feature | Target | Merge | Tag | What it did |
|---|---|---|---|---|
| coverage-dimer | cm/dev/coverage-integrate | `550e3830` (2026-12-06) | `archive/cm/coverage-dimer` | #44: dimer and cotunnelling on the device for every N_SUN / N_FL (PR #47) |
| coverage-obs | cm/dev/coverage-integrate | `d75c61c5` (2026-12-06) | `archive/cm/coverage-obs` | #38: device measurement for every supported model (PR #43) |
| coverage-s0-local | cm/dev/coverage-integrate | `89c5dab3` (2026-12-06) | `archive/cm/coverage-s0-local` | Vertex-block update chosen by the declared slice-local bare action (ADR 0010) (PR #46) |
| coverage-report | cm/dev/coverage-integrate | `358a1a77` (2026-12-07) | `archive/cm/coverage-report` | Device coverage report at start-up and coverage_strict (#40) (PR #48) |
| warp-baseline | cm/dev/coverage-integrate | `7d81ad86` (2026-12-07) | `archive/cm/warp-baseline` | #42: per-slot timers and baseline timing of every supported model (PR #74) |
| warp-cleanup | cm/dev/coverage-integrate | `9ff799e3` (2026-12-07) | `archive/cm/warp-cleanup` | #60: release cleanup script and compact AI guide ai/ (PR #75) |
| warp-covmatrix | cm/dev/coverage-integrate | `29ea7a6b` (2026-12-07) | `archive/cm/warp-covmatrix` | Coverage matrix test over the supported models (#41) (PR #70) |
| warp-hostchain | cm/dev/coverage-integrate | `77b780ce` (2026-12-07) | `archive/cm/warp-hostchain` | #56: speed setting gpu_vxb_host, vertex chain on a host core (default off, host-assisted in the coverage) (PR #73) |
| warp-investigate | cm/dev/coverage-integrate | `56e28a81` (2026-12-07) | `archive/cm/warp-investigate` | #54: T23-1 fixed (submatrix block bookkeeping), CT4 not reproduced (evidence) (PR #67) |
| warp-machfiles | cm/dev/coverage-integrate | `a9a5645d` (2026-12-07) | `archive/cm/warp-machfiles` | Machine files for the Max 1550 and the A30 (#58) (PR #77) |
| warp-obszero | cm/dev/coverage-integrate | `0f51df09` (2026-12-07) | `archive/cm/warp-obszero` | Observable arrays zeroed at allocation (#50) (PR #66) |
| warp-qr | cm/dev/coverage-integrate | `bd893487` (2026-12-07) | `archive/cm/warp-qr` | Speed setting: QR without the vendor routine, gpu_stab_bgs / gpu_stab_bgs_cgr (#55) (PR #72) |
| warp-replay | cm/dev/coverage-integrate | `d3ca5119` (2026-12-07) | `archive/cm/warp-replay` | Replay with production binaries (REPLAY build switch) (PR #64) |
| warp-small | cm/dev/coverage-integrate | `112513fe` (2026-12-07) | `archive/cm/warp-small` | Small fixes: MALA guard, long acceleration-file lines, spurious hint (#51) (PR #76) |
| warp-symm | cm/dev/coverage-integrate | `7aea40e5` (2026-12-07) | `archive/cm/warp-symm` | Speed setting gpu_meas_symm_fact: factorised Symm step in the device measurement (#57) (PR #71) |
| 100-tdgf-fourier-tests | Code-modularity-GPU-luis | `e1d48408` (2026-12-08) | `archive/cm/100-tdgf-fourier-tests` | Core tests: time-displaced Green functions and Fourier transforms (#100) (PR #130) |
| 101-model-weight-tests | Code-modularity-GPU-luis | `b1dc9746` (2026-12-08) | `archive/cm/101-model-weight-tests` | Weight tests of the seven models against the documented Hamiltonian; Spin_Peierls Part fix (#101) (PR #131) |
| 102-mala-vs-ed | Code-modularity-GPU-luis | `2d7b391d` (2026-12-08) | `archive/cm/102-mala-vs-ed` | MALA physics check against exact diagonalisation (#102, CI-2) (PR #132) |
| 103-testsuite-audit | Code-modularity-GPU-luis | `0d38c7bc` (2026-12-08) | `archive/cm/103-testsuite-audit` | testsuite: audit table of every test directory (#103) (PR #119) |
| 106-hmc-ergodicity | Code-modularity-GPU-luis | `7f8e066a` (2026-12-08) | `archive/cm/106-hmc-ergodicity` | HE1: confirm the cause (det_up walls), HMC-vs-exact test on continuous fields (#106) (PR #135) |
| 107-m8-master-equivalence | Code-modularity-GPU-luis | `bffcf1ae` (2026-12-08) | `archive/cm/107-m8-master-equivalence` | Fix M8: global tau threshold as on master; 1e-14 master differences explained (#107) (PR #134) |
| 108-g13-host-gcc11-scalars | Code-modularity-GPU-luis | `5245ab86` (2026-12-08) | `archive/cm/108-g13-host-gcc11-scalars` | Fix G13: map target reduction variables tofrom (GCC 11 device scalars were 0) (PR #136) |
| 109-qcf1-omp-deadlock | Code-modularity-GPU-luis | `db4c2aa2` (2026-12-08) | `archive/cm/109-qcf1-omp-deadlock` | Fix QCF1: GPU=host target regions with one thread (macOS libgomp hang) (#109) (PR #137) |
| 110-qcf3-omp-barriers | Code-modularity-GPU-luis | `392d8860` (2026-12-08) | `archive/cm/110-qcf3-omp-barriers` | QCF3: cause is a nested collapse(2) in target regions, not barriers; check target-collapse (#110) (PR #139) |
| 111-add-ignored-selftest | Code-modularity-GPU-luis | `4a1d6fe2` (2026-12-08) | `archive/cm/111-add-ignored-selftest` | Add the RG8 release self-test that .gitignore hid (#111) (PR #143) |
| 111-gate-release-tooling | Code-modularity-GPU-luis | `ec9f32b0` (2026-12-08) | `archive/cm/111-gate-release-tooling` | Release tooling: warp_release self-test, process words out of kept files (RG5 confirmed, RG6, RG8; #111) (PR #140) |
| 112-flaky-macos | Code-modularity-GPU-luis | `7d4cd981` (2026-12-08) | `archive/cm/112-flaky-macos` | Class C batch: flaky tests and the macOS environment (#112) (PR #138) |
| 113-class-c-batch | Code-modularity-GPU-luis | `900f2669` (2026-12-08) | `archive/cm/113-class-c-batch` | Class C batch #113: PO1 and T38-2 fixed, QCF4 understood, decisions for the other rows (PR #141) |
| 86-machine-gate-v0 | Code-modularity-GPU-luis | `4f3aeddd` (2026-12-08) | `archive/cm/86-machine-gate-v0` | Machine gate v0: release_gate.py machine (build, full ctest, one result file per test, verdict) (#86) (PR #120) |
| 87-gate-skips-planted | Code-modularity-GPU-luis | `dc2262fe` (2026-12-08) | `archive/cm/87-gate-skips-planted` | Machine gate: skips are skips, planted runs for this gate version (#87) (PR #127) |
| 88-pipeline-manager | Code-modularity-GPU-luis | `9d85f12a` (2026-12-08) | `archive/cm/88-pipeline-manager` | Pipeline manager v0: submit, queue, GPU lock, result block, merge check (#88) (PR #121) |
| 89-pipeline-stat-failure-rule | Code-modularity-GPU-luis | `c1ac9b9c` (2026-12-08) | `archive/cm/89-pipeline-stat-failure-rule` | Pipeline manager: failure rule for statistical tests (#89) (PR #124) |
| 90-machine-gate-gpu | Code-modularity-GPU-luis | `7d7bf907` (2026-12-08) | `archive/cm/90-machine-gate-gpu` | Machine gate on the GPU machines: GPU lock refusal, device checks, remote runs (#90) (PR #142) |
| 91-machine-gate-mpi | Code-modularity-GPU-luis | `b5bbcd6c` (2026-12-08) | `archive/cm/91-machine-gate-mpi` | Machine gate for MPI, Tempering, PP and ifx (#91) (PR #144) |
| 92-unit-tests-can-fail | Code-modularity-GPU-luis | `57c59c9b` (2026-12-08) | `archive/cm/92-unit-tests-can-fail` | Unit tests 13, 17, 18, 19, 24, 27 can fail on a wrong result (#92, TA1) (PR #123) |
| 93-skips-vacuous-tests | Code-modularity-GPU-luis | `5c49134b` (2026-12-08) | `archive/cm/93-skips-vacuous-tests` | Tests that cannot fail, part 2: skips and vacuous device tests (#93) (PR #125) |
| 98-upgrade2-core-tests | Code-modularity-GPU-luis | `0deb112e` (2026-12-08) | `archive/cm/98-upgrade2-core-tests` | Core tests: Upgrade2 against a dense recomputation (standard, delayed, submatrix) (#98) (PR #129) |
| 99-wrap-tests | Code-modularity-GPU-luis | `d72162a3` (2026-12-08) | `archive/cm/99-wrap-tests` | Core tests: wrap routines against a dense reference (#99) (PR #128) |
| alpha1-note | cm/dev/coverage-integrate | `83bc9869` (2026-12-08) | `archive/cm/alpha1-note` | Alpha note and KNOWN_ISSUES CI-4 for warp-1.0-alpha1 (#85) (PR #118) |
| known-issues-59 | cm/dev/coverage-integrate | `3655149c` (2026-12-08) | `archive/cm/known-issues-59` | KNOWN_ISSUES: findings of release gate round 6 (RG1-RG9, #59) (PR #83) |
| 94-max1550-testsuite | Code-modularity-GPU-luis | `c8cd52af` (2026-12-09) | `archive/cm/94-max1550-testsuite` | Max 1550 testsuite build and ctest (#94, T20-1, T94-1) (PR #133) |
| 95-96-97-a30-recheck | Code-modularity-GPU-luis | `717b8785` (2026-12-09) | `archive/cm/95-96-97-a30-recheck` | A30 recheck at 0ca07bc9: KNOWN_ISSUES MG10-MG13, ledger (#95 #96 #97) (PR #149) |
| 95-rg1-rg2-device-failures | Code-modularity-GPU-luis | `d51121ea` (2026-12-09) | `archive/cm/95-rg1-rg2-device-failures` | Fix RG1/RG2 (and MG2): fuzz expectations for lenient runtimes, RLIMIT_DATA, device-sized exact-enum tests (#95) (PR #145) |
| 96-device-independent-ref | Code-modularity-GPU-luis | `98c0b76c` (2026-12-09) | `archive/cm/96-device-independent-ref` | Release gate: separate CPU reference build for the device path, one CPU reference per GPU (#96, RG7) (PR #147) |
| 97-orphaned-tests-gate | Code-modularity-GPU-luis | `54b97d87` (2026-12-09) | `archive/cm/97-orphaned-tests-gate` | Orphaned tests in the machine gate (#97) (PR #146) |
| 154-merge-kernels | Code-modularity-GPU-luis | `2d1d3075` (2026-12-10) | `archive/cm/154-merge-kernels` | gpu: merge small device kernels into one target region for small N (#154) (PR #155) |
| 96-97-a30-jobs1 | Code-modularity-GPU-luis | `ae8105a4` (2026-12-10) | `archive/cm/96-97-a30-jobs1` | A30 gate at tip 2d1d3075 with --jobs 1: known issues MG1/MG10-MG14, ledger (#95 #96 #97) (PR #159) |
| a30-open-items | Code-modularity-GPU-luis | `50f9d7cd` (2026-12-10) | `archive/cm/a30-open-items` | KNOWN_ISSUES: MG11 alone-run result, issue #162 (PR #163) |
| alpha-1-1-changelog | Code-modularity-GPU-luis | `146ef1db` (2026-12-10) | `archive/cm/alpha-1-1-changelog` | CHANGELOG: warp-1.0-alpha1.1 (PR #150) |
| mg14-correction | Code-modularity-GPU-luis | `3397d146` (2026-12-10) | `archive/cm/mg14-correction` | docs: correct KNOWN_ISSUES MG14 (gpu-slot-timers not caused by #155) (PR #161) |
| tip-ci | Code-modularity-GPU-luis | `5adf3040` (2026-12-10) | `archive/cm/tip-ci` | Fix GitHub Tests failures on the tip (STOP lint, PGI norm2, 71-wrap-dense mpiexec, HMC timeout) (PR #153) |

Notes on this table:
- Six tags (`coverage-dimer`, `coverage-obs`, `warp-baseline`, `warp-cleanup`, `warp-hostchain`, `warp-investigate`)
  were created with a message that starts with `#`, which git dropped: the tags have no message. The rows above
  carry the text from the pull request.
- 49 older tagged features (tags made before 2026-12-11) have no row in either table yet.
  `git tag -l 'archive/cm/*' -n1` lists every archive tag with its message; 50 of the older ones are lightweight (no message).

## Docs merged from `rd/` branches (no archive tags)

| Branch | Target | Merge | What it did |
|---|---|---|---|
| `rd/cgalf-t4` | Code-modularity-GPU | `d8a769eb` (2026-11-26) | CG-ALF T4: review of the Intel production guards (docs only, `[skip ci]`) |
| `rd/cgalf-t5` | Code-modularity-GPU | `826dd301` (2026-11-26) | CG-ALF T5: tracked-phase check, 62 cases, max abs(tracked - LU) 8.1e-15 (docs only, `[skip ci]`) |
| `rd/lowrank-cross-slice` | — (not merged) | — | kept on owner decision Q13; same commit as `gpu-port` `078d806b` |

## BACKUP tags (handle later)

On 2026-12-11, 22 local branches held commits that were in no branch on `origin` and in no tag. They were not merged,
not reviewed, and the owner did not decide about them. To make sure nothing is lost if the Mac fails, each got one
annotated tag `BACKUP/<branch name>` on its tip, pushed to `origin`. The local branches are untouched.

This is a safety copy, not an archive. **Still to do (owner decision per branch):** keep as a branch, give it a proper
name (`archive/rd/<name>` or `archive/cm/<feature>`) after review, or drop it. Do not delete a `BACKUP/*` tag before that
decision. Branches sharing a tip (`rd/night-cgrlu2` and `rd/night-all-lu`, `rd/night-all` and `rd/night-all2`,
`rd/night-flush` and `rd/night-chain`, `luis/onsager` and `heat-current`) have separate tags on the same commit.

| Branch | Tip | Commits only here | Tag |
|---|---|---|---|
| `rd/night-cgrlu2` | `df1729b8` | 19 | `BACKUP/rd/night-cgrlu2` |
| `rd/night-all-lu` | `df1729b8` | 19 | `BACKUP/rd/night-all-lu` |
| `rd/night-flush2` | `932a5181` | 17 | `BACKUP/rd/night-flush2` |
| `rd/night-all2` | `11d3bdc2` | 16 | `BACKUP/rd/night-all2` |
| `rd/night-all` | `11d3bdc2` | 16 | `BACKUP/rd/night-all` |
| `rd/night-tau` | `cae00d99` | 15 | `BACKUP/rd/night-tau` |
| `rd/night-flush` | `d701ac7a` | 14 | `BACKUP/rd/night-flush` |
| `rd/night-chain` | `d701ac7a` | 14 | `BACKUP/rd/night-chain` |
| `rd/night-cgrlu` | `273584f8` | 13 | `BACKUP/rd/night-cgrlu` |
| `rd/night-qr` | `4c51f3fa` | 9 | `BACKUP/rd/night-qr` |
| `rd/night-consts` | `e44b0075` | 8 | `BACKUP/rd/night-consts` |
| `rd/night-vxhost` | `ea25c1cf` | 5 | `BACKUP/rd/night-vxhost` |
| `Code-modularity-GPU-luis-heat-current` | `f4fac369` | 5 | `BACKUP/Code-modularity-GPU-luis-heat-current` |
| `rd/night-launch` | `a381f931` | 4 | `BACKUP/rd/night-launch` |
| `rd/night-tune` | `ee06a303` | 2 | `BACKUP/rd/night-tune` |
| `rd/night-meas` | `e262634a` | 2 | `BACKUP/rd/night-meas` |
| `luis/onsager` | `b2cce9e5` | 2 | `BACKUP/luis/onsager` |
| `heat-current` | `b2cce9e5` | 2 | `BACKUP/heat-current` |
| `rd/night-vxskip` | `ea757e42` | 1 | `BACKUP/rd/night-vxskip` |
| `cm/fix/mg14-slot-timers` | `6e386cd8` | 1 | `BACKUP/cm/fix/mg14-slot-timers` |
| `cm/fix/mg11-hmc-a30-size` | `2b2c62fb` | 1 | `BACKUP/cm/fix/mg11-hmc-a30-size` |
| `cm/dev/readability-8-prototype` | `9eb2be92` | 1 | `BACKUP/cm/dev/readability-8-prototype` |

To bring one back: `git branch <branch> BACKUP/<branch>` (or from `origin`: `git fetch origin 'refs/tags/BACKUP/*:refs/tags/BACKUP/*'` first).
