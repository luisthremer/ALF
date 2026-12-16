# Consolidation of `docs/` (issue #81, acceptance item 1)

Draft of 2026-12-16 (session docs-consolidate, branch `cm/dev/root-cleanup-docs-consolidate`). Nothing is moved before the
owner has gone through this table. Rows marked **owner** are open decisions.

Scope: every tracked file under `docs/` (327 files, 2.6 MB) except `docs/ai/*.md`, `docs/ai/codemap/` and `docs/agents/`
(session ai-docs). No file under `docs/` is on ALF-QMC/ALF `master` (`git ls-tree origin/master docs` is empty), so no
upstream rule applies.

Kinds: **finding** (a result, rule or reason a later reader needs), **process** (task state, briefs, plans, hand-overs),
**raw** (logs, tables of runs, job output), **script** (harness, job file, reproducer).
Decisions: **keep**, **merge into X** (then drop), **archive** (move to `docs/archive/reports/<old path>`), **tag** (remove from
the tree; stays in annotated tag `archive/docs-raw-results`), **tools** (move to `tools/` with a README line).

Rule for every move: `git grep` the old path and fix each reference in the same commit; a link to a tag-only file becomes
"(tag `archive/<name>`, path `<path>`)".

## 1. Loose files at `docs/`

| Path | Size | Kind | Decision | Reason |
|---|---|---|---|---|
| `docs/gpu-tolerance-rule.md` | 3.4 KB | finding | keep | The newer, reader-facing text of the rule; `testsuite/GPU.tests/{CMakeLists.txt:564,gpu_e2e.py:22,gpu_replay.py:14}` point here. |
| `docs/WARP_ALPHA.md` | 2.8 KB | finding (release note) | **owner**: move next to the release documents, or archive if the alpha is over | Note on warp-1.0-alpha1 (2026-12-08); its limits list duplicates open KNOWN_ISSUES rows. |

## 2. `docs/adr/` (11 files, 19 KB)

| Path | Kind | Decision | Reason |
|---|---|---|---|
| `0001`–`0011-*.md` | finding (design decisions) | keep | Live decision records (#81 point 3: design decisions). |

## 3. `docs/ai/manager/` (3 files, 18 KB)

| Path | Kind | Decision | Reason |
|---|---|---|---|
| `IDEAS.md`, `QUESTIONS.md`, `README.md` | process (owner inbox) | keep | Live; AGENTS.md rule. Fix the dangling link `IDEAS.md:31` (#216 H2). |

## 4. `docs/ai/phase2/` top level

| Path | Size | Kind | Decision | Reason |
|---|---|---|---|---|
| `ROADMAP.md` | 15 KB | process (live) | keep | Live plan, named in AGENTS.md. Fix links into `docs/gpu/` (#208 P29b). |
| `OWNER_BRIEF.md` | 11 KB | process (live) | keep | Named in AGENTS.md. |
| `FINDINGS.md` | 8 KB | finding (live) | keep | The one findings list; receives the findings of the archived reports below. |
| `GPU_FEATURES.md` | 40 KB | finding (live) | keep | Feature table per backend. Fix `:153-154` (`docs/gpu/`) and `:177` (#216 H6). |
| `CG_ALF_PLAN.md` | 32 KB | process (live) | keep | Live plan. Fix `docs/gpu/` links (`:12-16,52,69,258`). |
| `CG_ALF_LEDGER.md` | 0.8 KB | process (live) | keep | GPU-hour ledger. |
| `GPU_SCHEME_RULE.md` | 2.2 KB | finding | keep | Basis of `Sequential_scheme = auto`. Its data link points to `campaign/bench/fastest_scheme.md`, copy in `docs/archive/reports/cm/dev/p262-scheme/`: relink. |
| `GPU_TOLERANCE_RULE.md` | 2.8 KB | finding (older text) | merge into `docs/gpu-tolerance-rule.md`, then drop | Same rule. Unique here: the list of the 12 cases above the rule (5 groups) and the Mz caveat; check and copy if missing. 10 references to update. |
| `P2_4_GPU_PLAN.md` | 11 KB | process (finished) | archive | P2.4 done 2026-11-28. Fix `docs/gpu/` links first or in the archived copy note. |
| `P2_4_step2_amd_verification.md` | 13 KB | finding report (finished) | archive; findings → FINDINGS.md | AMD results; R2/R4 already in KNOWN_ISSUES. |
| `P2_11_HANDOFF.md` | 11 KB | process (finished) | archive | Hand-over of P2.11. |
| `P2_11_REPORT.md` | 10 KB | report (finished) | archive; findings → FINDINGS.md | Kondo GPU speed-up; numbers also in `docs/benchmarks/sng2/KONDO_TV_SPEEDUP_TABLE.md`. |
| `P2_13_PLAN.md` | 8 KB | process (finished) | archive | |
| `P2_13_REPORT.md` | 19 KB | report (finished) | archive; findings → FINDINGS.md | GPU local-update profile and items 1-3. |
| `T1_stab_results.md` | 5 KB | report (finished) | archive; findings → FINDINGS.md | Stabilisation candidates on H100. |
| `T4_production_guards.md` | 12 KB | report (finished) | archive | Read-only review of production guards. |
| `T5_tracked_phase.md` | 7 KB | report (finished) | archive; finding → FINDINGS.md | Tracked det phase = LU phase in all tested cases. |
| `T12_WALKER_GPU.md` | 29 KB | process (design note, finished) | archive | Walker work done (#31, ADR 0005). |
| `TAU1_SPEED.md` | 7 KB | report (finished) | archive; findings → FINDINGS.md | Ltau = 1 speed on the GPU path. |
| `CPU_QR_PREPIVOT.md` | 5.5 KB | report (finished) | archive | Fix `docs/gpu/` link (`:5`). |
| `CPU_S1_tracked_phase.md` | 4.5 KB | report (finished) | archive | |
| `MAC_ACCELERATE.md` | 4.4 KB | finding report | archive; finding (Accelerate vs OpenBLAS numbers) → FINDINGS.md | Basis of the macOS BLAS choice in `configure.sh`. |
| `MAC_METAL_NOTE.md` | 3 KB | finding (feasibility note) | archive; one line → FINDINGS.md | Answer to Q19 (Metal: not useful). |
| `RD_2026-12-01_RESULTS.md` | 20 KB | finding report | archive; findings → FINDINGS.md | R&D results of 2026-12-01. Its links to `production-QCF-pinning-*` reports (#216 H2, `:73,97,123,124,141,166,185,203`) point to the copies in `docs/archive/reports/`. |
| `cgalf_t6_raw.txt` | 5 KB | raw | tag | |
| `cpu_s1_timing.py` | 2 KB | script | **owner**: tag (one-off) or `tools/` | `docs/ai/EXPERIMENT_PROTOCOL.md` (ai-docs file) names it as an example timing script. |
| `mac_blas_bench.py` | 2 KB | script (one-off) | tag | |
| `mac1_zgeqr2_repro.f90` | 1.3 KB | script (reproducer) | tag | |

## 5. `docs/ai/phase2/` sub-folders

| Path | Files / size | Kind | Decision | Reason |
|---|---|---|---|---|
| `campaign/README.md` | 1 / 7 KB | finding (data README) | archive; keep a line "raw data: tag `archive/docs-raw-results`, path `docs/ai/phase2/campaign/`" | The campaign behind the tolerance and scheme rules. |
| `campaign/tol/*` (`*.tsv`, `rule_check.txt`, `rule_evaluation.txt`) | 9 / 124 KB | raw | tag | Quoted by the tolerance rule; rule text keeps the numbers. |
| `campaign/tol_rule.py`, `tol_rule_check.py` | 2 / 5 KB | script (on that data) | tag | Only useful with the data. |
| `intel/RESULTS.md` | 1 / 8 KB | report (finished) | archive; findings → FINDINGS.md | P2.4 step 2 on Max 1550. |
| `intel/*.sh`, `*.py`, `*.sbatch` | 30 / 41 KB | script (SuperMUC jobs) | **owner**: tag, or `tools/machines/supermuc2/` for `env_smuc2.sh`, `build_smuc2.sh`, `job_ctest.sbatch` | Job files of one campaign; the build/env pair may be reused. |
| `intel/ctest_94/**` | 42 / 180 KB | raw | tag | ctest logs of jobs 574229/574256/574230. |
| `nvidia/RESULTS.md` | 1 / 6 KB | report (finished) | archive; findings → FINDINGS.md | P2.4 step 2 on H100. |
| `nvidia/*.sh`, `*.py`, `*.sbatch` | 13 / 20 KB | script (Helma jobs) | **owner**: tag, or `tools/machines/helma/` for `ctest.sbatch`, `hbuild.sh` | `testsuite/GPU.tests/replay_helma.sbatch:8` names `ctest.sbatch` and `hbuild.sh`: relink to the tag or to `tools/`. |
| `p25_runs/PHYSICS_CHECK_GLOBAL_MOVE.md` | 1 / 5.5 KB | finding | archive; finding → FINDINGS.md | Physics check of Hubbard `Global_move` against ED. |
| `p25_runs/*.tsv`, `ctest_gpu_host.txt` | 7 / 126 KB | raw | tag | |
| `p25_runs/*.py`, `*.sh` | 14 / 40 KB | script | tag | Superseded by `testsuite/GPU.tests/gpu_cases.py` (its docstring names `p25_run.py` as origin; reword to the tag). |
| `p26_runs/README.md`, `p26_runs/tempering/README.md` | 2 / 11 KB | report (finished) | archive; findings → FINDINGS.md | P2.6.1 and tempering evidence. |
| `p26_runs/**/*.tsv`, `*.txt` | 20 / 68 KB | raw | tag | |
| `p26_runs/**/*.py`, `plant.sh` | 11 / 17 KB | script | tag | |
| `p2_11/KONDO_GPU_ANALYSIS.md` | 1 / 17 KB | finding (analysis) | archive | Code analysis of Kondo slowness, done in P2.11. |
| `p2_11/block_oracle.py` | 1 / 3 KB | script | tag | Named in a comment, `Prog/montecarlo/update/local/gpu_vxblock_mod.F90:54`: rewording that comment touches `Prog/` (not `[skip ci]`). |
| `p2_11/parameters_kondo_L16_ltau0.txt` | 1 / 1.3 KB | raw (input) | tag | |
| `t5/*` | 4 / 6 KB | script | tag | |
| `upstream_issues/*.md` | 3 / 11 KB | process (drafts, not filed) | **owner**: keep until filed (move to `docs/ai/manager/`), or archive | Upstream filing is a manager task (AGENTS.md). |

## 6. `docs/ai/readability/` (37 files)

| Path | Size | Kind | Decision | Reason |
|---|---|---|---|---|
| `SPEC.md` | 26 KB | process (spec #2, done) | archive | The spec lives in issue #2. |
| `GRILL_NOTES.md` | 30 KB | process (interview log) | archive | Decisions went to ADRs and GLOSSARY. |
| `GPU_DESIGN_PRINCIPLES_RESEARCH.md` | 21 KB | finding (research notes) | archive | Input to `docs/ai/DESIGN_PRINCIPLES.md`. |
| `CI_TICKET.md` | 1.3 KB | process | archive | |
| `ENV_INVENTORY.md` | 7 KB | process (ticket #15, done) | archive | |
| `DEVICE_GATE_REPLAY.md` | 1.8 KB | finding (how-to + result) | keep | AGENTS.md (`:143`) names it. |
| `GPU_LEDGER.md` | 68 KB | process + findings | **owner**: still the live ledger? If yes keep; if no archive | Named by `docs/ai/EXPERIMENT_PROTOCOL.md:77`, `WARP_ALPHA.md` and `testsuite/Release.tests/release_gate.py` (as a process-file example). |
| `gate_hosts.json` | 1.3 KB | config | keep (later maybe `testsuite/Release.tests/`, other group) | Used by `testsuite/Release.tests/README.md:170-193`. |
| `notes/slots.md`, `accelerate-interface.md`, `settings.md`, `debug.md`, `device-memory.md`, `replay.md`, `measure-device.md`, `walker-groups.md` | 31 KB | finding (developer how-to) | keep (later merge into `docs/ai/codemap/`, ai-docs group) | `Libraries/accelerate/README.md:67` and `slots/README.md:4` point to `slots.md`; #81 names the slot notes as material to keep. |
| `notes/IMPLEMENTER_BRIEF.md`, `SLOT_TICKET_BRIEF.md`, `STATE.md`, `STATE_LOG_2026-12-05.md`, `TICKET_SESSION.md` | 25 KB | process | archive | Session state of spec #2. |
| `notes/main-program.md`, `build-subfolders.md`, `lib-layout.md`, `prog-layout.md`, `observables.md` | 12 KB | process (ticket notes, done) | archive | Result is in the code and the folder READMEs. |
| `rg95/*.log`, `*_probe.txt`, `*_rlimit_as.txt` | 7 / 70 KB | raw | tag | Release-gate round logs. |
| `rg95/compiler_reproducers.txt`, `huge_reproducer.f90`, `nml_reproducer.f90`, `run_reproducer.sh` | 4 / 4 KB | script (compiler-bug reproducers) | **owner**: tag (brief rule), or keep while RG1 is open | Could be sent to compiler vendors. |

## 7. `docs/archive/` (37 files)

| Path | Kind | Decision | Reason |
|---|---|---|---|
| `README.md`, `ROADMAP.md`, `BRAINSTORMING.md` | process (index) / upstream history | keep | Archive index; add a section for this consolidation and the new tag. |
| `reports/**` (34 files, 0.4 MB) | archived reports | keep | Already archived (#200). They hold findings for #216 H5/H6 (`P2_14_REPORT.md`, `P2_20_REPORT.md`). |
| `CONSOLIDATION_81.md` | process | keep | This table. |

## 8. `docs/benchmarks/` (45 files)

| Path | Files / size | Kind | Decision | Reason |
|---|---|---|---|---|
| `sng1/README.md`, `table.md` | 2 / 8.5 KB | finding | keep | CPU node benchmark SNG Phase 1. |
| `sng2/README.md`, `KONDO_TV_SPEEDUP_TABLE.md` | 2 / 11.5 KB | finding | keep | Named by `Scripts_and_Parameters_files/Accel_SuperMUC-NG-Phase2:6`. |
| `sng1/*.csv`, `sng2/results.csv` | 3 / 27 KB | raw | tag | Tables in the READMEs keep the numbers. |
| `sng2/ANSWER_FAKHER.txt` | 1 / 1.5 KB | process (mail answer) | archive (or merge its three points into `sng2/README.md`) | Content is a summary of the README. |
| `warp_baseline/README.md` | 1 / 22 KB | finding | keep | Baseline of ticket #42; `testsuite/GPU.tests/gpu_slot_timers.py:14` points here. |
| `warp_baseline/results/a30_slots.md`, `max_slots.md` | 2 / 7 KB | finding (tables) | keep | |
| `warp_baseline/results/*.log`, `*.jsonl`, `*_timing.txt` | 11 / 658 KB | raw | tag | Biggest raw files (#187). |
| `warp_baseline/harness_a30/*`, `harness_max/*.py`, `*.sh`, `*.sbatch` | 19 / 45 KB | script | **owner**: tag, or `tools/benchmarks/warp_baseline/` if the baseline is to be re-run (#45 speed work) | |
| `warp_baseline/harness_max/*.txt` | 4 / 23 KB | raw | tag | |

## 9. Totals of the proposal

- tag (raw data and one-off scripts): about 210 files, 1.4 MB, out of the tree.
- archive: about 40 reports and process notes to `docs/archive/reports/`, each finding first copied into `FINDINGS.md`.
- keep in place: about 45 files. Open owner rows: 9.

## 10. Not in this table

- `KNOWN_ISSUES.md` (185 KB): proposal only (brief step 7), see the session's question to the owner.
- `docs/ai/*.md`, `docs/ai/codemap/`, `docs/agents/`: session ai-docs.
