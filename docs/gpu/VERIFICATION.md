# Verification standard (2026-10-29; approved by the owner subject to a second independent review, DECISIONS.md)

Goal: no error reaches a commit. Correctness ranks above speed. Tooling: `testsuite/gpu_reference/acceptance/`
(README there). Owner decisions: [DECISIONS.md](DECISIONS.md). Measurements behind the rules: gate report of
2026-10-29 (determinism, MPS, CPU-alongside) and the research notes R4–R9 (outside the repo).

## 1. Test the artifact we commit
- Acceptance runs only on binaries built from `git archive <candidate-sha>` (`acc_ship.sh`, `acc_build.sh`): the build
  tree is extracted from the tarball after its sha256 is re-checked, and the build record carries that hash, which the
  verdict checks; each party (implementer, manager) has its own candidate root, so T2 never reuses T1's binaries. A working tree
  is not a candidate. The tools that judge a candidate (`acceptance/`, `compare2.py`, `configs*.py`) and its acceptance
  file must be unchanged since the pre-registration commit; `acc_ship.sh` refuses otherwise.
- The committed sha equals the accepted sha, except for `docs/**` (`acc_check_commit.sh`). Any other change after
  acceptance, including a comment in a `.F90`, needs a new acceptance run of the deterministic tier; the reviewer
  decides and records whether the statistical tier must be repeated.

## 2. Provenance stamp on every run
`acc_run.sh` writes `provenance.json` into every run directory: candidate sha, tree hash, tarball sha256, binary
sha256, configure line and flags, compiler/CUDA/driver versions, the complete environment, parameter and seed
hashes, GPU processes before and after, start/end time, exit code, timeout flag, sha256 of every output file and of
every `data.h5` dataset. Runs use `env -i` plus the tool's env file plus an explicit whitelist. Debug and fault
variables (`ALF_GPU_FAULT*`, `_TAUSWAP`, `_TAU_NS`, `_NS`, `_STABCHECK`, `_STABMIX`, `_TAUDIAG*`, `_NOUPDATE`,
`_SELFTEST`, `_UPDTEST`, `_EXIT`, `_TAUTIME`, `_STABTIME`, `_DISABLE`) and the `alf_la` test variables `ALF_LA_TEST_*`
(since 2026-10-31) are refused unless the acceptance file declares the run as a self-test or control run, or as a
diagnostic gate run (the 207 paired test needs `ALF_GPU_TAUDIAG`; the file says so in the gate's reason). GPU builds run
with `OMP_TARGET_OFFLOAD=MANDATORY`; `GPU=intel` builds also with `ONEAPI_DEVICE_SELECTOR=level_zero:0`. Both are set by
`acc_run.sh` and `acc_ctest.sh` after the env file and asserted, not overridable; an env file that sets
`ZE_AFFINITY_MASK` or another device-ordering variable, or tries to change the harness's own variables, stops the run.
`verdict.py` checks the recorded env of runs, `acc_ctest.sh` the recorded env of each ctest repetition (INVALID
otherwise). Every run of a GPU build must show the ACTIVE lines of the GPU paths; an INACTIVE line, or a line the
acceptance file lists in `forbidden_lines`, is an input error. A log without a stamp that matches the candidate is not
evidence.

## 3. Pre-registration
Each ticket has `testsuite/gpu_reference/acceptance/NNN.json`, committed **before** implementation results are seen,
and frozen with the candidate (the driver refuses any other copy). It holds configs, seed sets, bins and sweeps, each
gate's statistic, threshold and reason, α and the multiple-comparison correction, the expected counts, and the
positive controls with their expected outcome. Development uses the committed dev seeds; acceptance seeds are drawn
fresh by the driver (`secrets.randbits`) after the candidate is frozen. Changing the file needs the owner's quoted,
dated approval (in the file's `approvals` and in DECISIONS.md) **and** fresh seeds afterwards. A statistical FAIL goes
to the owner; "re-run until green" is forbidden. When a sound criterion fails, relaxing it is never put forward as the first
or recommended option. Sound means calibrated: correct code (e.g. CPU variants with another rounding order) passes it
and a planted defect fails it; if measurements show that correct code cannot meet a criterion, the manager tells the
owner plainly, with the numbers, and recommends a calibrated replacement (CLAUDE.md, working principle).

## 4. Scripted verdicts
`verdict.py` computes PASS/FAIL for every gate from raw outputs and writes `verdict.json`/`verdict.md`; report tables
are generated from it, never assembled by hand. NaN or Inf, a missing file, line or dataset, an empty comparison set,
a count differing from the acceptance file, a nonzero exit, a timeout, a GPU-inactive run and a provenance mismatch
are never a PASS: they give INPUT_ERROR (the gate could not be evaluated), which is also never counted as a
detection. FAIL means the gate's own criterion caught something. BLOCKED items (owner-decided, e.g. 207 acceptance 6)
make the overall verdict BLOCKED, never PASS; a ticket with a BLOCKED verdict closes only with the owner's explicit OK. A gate may be `report_only` (run and shown, not deciding) only by an
owner decision cited in its reason (the lint checks it), e.g. 207's LOG 12×12 same-seed pair, split off to ticket 213. `verdict.py --selfcheck` (synthetic data, CPU only) must PASS whenever
the script changes; `verdict.py --lint` must pass for every acceptance file (the driver refuses otherwise).
`compare2.py` is fail-closed since 2026-10-29 (exit 3: NaN, missing observables, m = 0, identical seeds or means
without `--same-seed`). The per-ticket `tNNN_*` scripts are development tools only.

## 4b. QREF accuracy gates (ticket 207-5; decisions 33, 35, 36, 37)
Gate type `qref` judges the accuracy of the device's τ-pass CGR2_2 output against a binary128 reference by calling the approved 207-2 gate
`docs/gpu/scripts/nividia/t207_d5_gate.py --spec --spec-sha --prog --report` on the harness's own evidence (`qref_gate.py`); the harness decides
nothing about accuracy itself. Its exit status maps to the verdict: PASS 0 → PASS, FAIL 1 → FAIL, INPUT_ERROR 2, DEV-ONLY 3 (a gate no
control trips), TEST-ONLY 4 (spec marked `test_only`) and anything else → INPUT_ERROR.
- **Pre-registered** in the acceptance file: the gate's `spec` (the 207-2 spec: path, `host_member`, members per role, frozen `refs`, qs, null
  codes, cover 1, KEEP, HOSTIN, `min_reprocessed`, expected points per measure, `src_sha`, env roles with stride 3 (decision 35), `n_runs`,
  every gate with measure, statistic, pool and bound, every control) with `spec_template_sha256` = sha256 of its canonical form (sorted keys,
  no blanks, newline), `runs` (main), `ctl_runs` (`{role: [run ids]}`), `tools_sha256` of the 207-2 scripts, and per run a `qref` entry
  (path, qs, nul, hostin, keep = the spec's). `acc_ship.sh` also pins `docs/gpu/scripts/nividia/t207_d5_*` with the judging tools.
- **Instance fields** (known only after the candidate is built and the seeds are drawn, section 3): `binary_sha256`, `prog_sha` and `seeds`
  may be `"@harness"`; `parameters_sha256` is known at pre-registration and must be concrete outside a DRAFT (manager decision 2026-11-01; lint).
  The verdict fills `"@harness"` from its records (ALF build record from the verified tarball, offline build record
  `bin/qref_<path>.qbuild.json` from the same tarball, the driver's seeds record per role); a concrete value must equal the harness value.
  `"@harness"` seeds pin only what the driver's seeds record holds, so outside a DRAFT every run of the gate and of its controls must use
  acceptance (`acc*`) seeds and the record is required; dev seeds only with concrete hashes in the spec (lint and verdict). Since fix round 4
  the verdict checks this against the record, not by name: the record holds the run's `acc*` set for its config with the run's seeds hash, the
  hash is not the committed dev seeds of the config, and no other `acc*` set of the config has the same hash. The filled spec and its sha256 (passed as `--spec-sha`) and the gate report are written next to `verdict.json`.
- **Runs** (`acc_run.sh --qref`): only `ALF_GPU_*` extra variables; the verdict refuses any recorded variable the gate cannot see: anything
  `ALF*` besides the declared `ALF_GPU_*` tokens (`ALFSH_*`, `ALF_LA_TEST_*`, ...), `LD_PRELOAD`/`LD_AUDIT`, `OMP_TARGET_OFFLOAD` ≠ MANDATORY,
  thread counts ≠ 1, and every name outside the harness's own variables and the file's `qref_env_allowed` (what the env file sets; the lint
  and the verdict refuse debug, fault and steering names there, matched case-insensitively since fix round 4). A name refused by name although
  the env file sets a harmless value goes into `qref_env_pinned` `{NAME: value}` with `_qref_env_pinned_reason`: allowed only with exactly
  that value (and then required), and only pairs of the allow-list `PIN_OK` in `qref_gate.py` (fix round 4, a positive list in code instead of
  a deny-list; today only `NEO_CACHE_PERSISTENT=0`, the confinement setting of `~/alf-gpu/env/intel.sh`); lint and verdict refuse every other
  pin. Fault variables (`ALF_GPU_FAULT*`) are allowed exactly as declared in declared control runs (the spec's control roles, the fault runs
  of a fault control) and never in a main run. The run's binary must come from the candidate (build source `src`, never a `base_*` build) and its env file must be the one
  of its build record (sha256; the env file could otherwise re-point the device libraries). This holds for control runs too: their faults are the gate's `ALF_GPU_*` control roles.
- **Processing** right after each run, before the next (`acc_qproc.sh` → `t207_d5_proc.sh`): bridge records in the 207-2 layout generated from
  the harness provenance (the reviewed parser is not taught a second format), strict check, manifest, thinning by the gcd keep rule; the
  interpreter (`D5_PYTHON`) and the machine (host, `/etc/machine-id`, the libopenblas the program loads, and every library `ldd` resolves for
  the offline program, with path and sha256) are recorded.
- **Stamps:** after the processing (and after `mutate.py qref_swap` for a control copy) the driver writes a `qref_stamp` line per run into the
  attempt log outside the run directory: sha256 of every file of the run directory (records, `qref.txt`, `qref_proc.json`, `qref_manifest.txt`,
  `acc_qproc.json`, every kept dump). Before calling the gate the verdict demands exactly one stamp per run, no file added, missing or changed,
  no symbolic link; it checks them again after the gate. It also checks the offline build record (candidate, tarball, source = `src_sha`,
  program hash, scripts), the bridge records against the harness provenance, and that processing and verdict run on the same machine (the
  gate's exact re-processing depends on the system OpenBLAS).
- **The gate** (207-2, approved) re-derives everything from the run directories, re-runs the pinned offline program on the kept dumps
  (exact equality; the dumps are hashed again afterwards), pins binary, parameters and seed sets, and decides device and controls. Its
  limits (only every KEEP-th dump re-computed; only `ALF_GPU_*` visible; binary↔source pairing) are covered by the stamps, the env check and the
  builds from the tarball above.
- **Controls:** inside the gate the stand-in `var8` and the production control role (`TAU_NS=0` / `TAUSWAP=8` / the 207-3 fault
  `ALF_GPU_FAULT_TAU=eps:<x>`, optionally localized by `ALF_GPU_FAULT_TAU_AT=<nst>:<nfe>`, which needs `FAULT_TAU`) must be killed,
  else FAIL. The harness control of a qref gate (it must expect FAIL outside a DRAFT) is, per gate, one of two kinds (manager decision
  2026-11-02, fix round 4):
  - **swap copies** `{"like": <qref gate>, "replace": {"runs": [...]}}` (NVIDIA): copies of exactly the gate's main runs, in their order (lint),
    made by `mutate.py qref_swap:dev:var8` (device and var8 exchanged in the kept dumps and in `qref.txt`, so that the re-processing agrees;
    `mutations` entries, lint); it must FAIL **through the device**: it counts as a detection only if the gate report shows a gate with
    `passed` false and device value > bound, and the copies' device numbers (pooled and per run) equal the clean gate report's var8 numbers. In
    the copies the gate's internal var8 holds the real device data, so a FAIL by "control var8 not killed" alone says nothing about the device:
    INPUT_ERROR ("uninformative control"), never a detection.
  - **device output-fault runs** `{"like": <qref gate>, "replace": {"fault_runs": [...]}}` (needed on Intel, where var8 / NS=0 / TAUSWAP are
    no defect, 302c-2): declared debug control runs, same build and config as the main runs (one binary, one parameter set: verdict), each on its
    own `acc*` seed set of the driver's record, ALF_GPU_* env exactly the spec's `env_roles.main` plus `ALF_GPU_FAULT_TAU=eps:<x>` and
    optionally `ALF_GPU_FAULT_TAU_AT=<nst>:<nfe>` (values as the 207-2 gate's FAULTS table accepts them; the size from the 207-6 calibration);
    real runs, never mutated copies. The 207-2 gate fixes the env of its main role in code, so fault runs cannot be its main runs: the harness
    calls the gate on the gate's own runs plus the fault runs as one more run-control role `harness_fault`, with one control per gate of the
    spec that trips it (the gate's statistic, pool and bound applied to the fault runs' device output `dev`; `each_run`: every fault run).
    Detection (outcome FAIL) only if the report shows a fault runs' device value above its bound while on the same call the main runs' device
    passes every gate and every control of the spec is killed; the fault runs' device within every bound is outcome PASS (not killed, never a
    detection); a refused, missing or crashed run, a gate INPUT_ERROR / DEV-ONLY / TEST-ONLY: INPUT_ERROR. The derived spec and its report are
    written next to `verdict.json` like the gate's.
- **Hang guard:** the gate subprocess has a timeout (default 7200 s, `qref_gate_timeout_s`; decision 16, never a criterion): INPUT_ERROR; the
  gate and the offline program it runs are stopped together (own process group).
- Gate type `h5_identical`: `data.h5` of a QREF run and of a production run (same build, config, seeds), every dataset byte-identical;
  control: a mutated copy (`mutate.py scale:…:1e-12`).
- **Limits of the stamps:** they detect edits after the stamp, not fabrication before it: the attempts log is writable by the same user that
  runs the harness. They bind the evidence to the run as far as the user account can be trusted (README of the harness).
- `verdict.py --selfcheck --qref-fixture CANDROOT` (on the machine of a finished QREF dry run) runs the cases against the real gate: NaN,
  Infinity, an E-less number, a missing member, a missing point, shifted fields, a changed header, device and var8 swapped (in `qref.txt` only:
  INPUT_ERROR; consistently: FAIL), a control not killed, a defect in one of two statistics, DEV-ONLY, TEST-ONLY, an extra `ALF_GPU_*`,
  `ALF_LA_TEST_*`, `ALFSH_*`, `OMP_TARGET_OFFLOAD=DISABLED`, `LIBOMPTARGET_DEBUG`, `LD_PRELOAD`, an unknown variable, a changed script or
  program hash, altered records, a deleted or symlinked kept dump, another machine, a missing or doubled stamp, a changed spec; since fix round 3
  also the harness control through the device (detection), the same without the clean result, a FAIL only by the internal var8, copies whose
  device is not the clean var8, the control on unswapped runs, a base build record, another env file, `proc_rc` ≠ 0, a missing `qproc/`, edited
  bridge `provenance.json` / `stamp.txt`, `qref_proc.json` with another interpreter, a changed library, stamps of another candidate,
  `"@harness"` seeds without the record or with dev seeds in a frozen file, concrete `parameters_sha256` (equal: PASS; different), a pinned
  variable with its value (PASS), another value, unpinned; synthetic: the full `intel` environment with `NEO_CACHE_PERSISTENT=0` pinned. Since fix
  round 4 also: refused pins `MKL_CBWR=AVX2`, `MKL_ENABLE_INSTRUCTIONS=SSE4_2`, `OPENBLAS_CORETYPE=Haswell`,
  `SYCL_PROGRAM_COMPILE_OPTIONS=-cl-fast-relaxed-math`, `IGC_x=1`, `CUDA_FORCE_PTX_JIT=1`, `NEOReadDebugKeys=1`, `NEO_CACHE_PERSISTENT=1` (lint and,
  bypassing the lint, the verdict); case-insensitive `qref_env_allowed`; swap copies in reversed order (lint); fault controls: a planted device
  fault detected, a fault not killed (PASS, and in `evaluate()` not as expected), fault variables in a main run, a fault run on another binary,
  a crashed, missing or unprocessed fault run, a mutated fault run, another declared fault size, the fault-run lint cases; acc seeds missing from
  or colliding in the driver's record; the runtime gate timeout. Part B prints the fixture's candidate sha and tree next to the tree the
  self-check runs from and labels a fixture of another tree, or a patched one, "dev fixture (not evidence)". Without the fixture the self-check
  ends INCOMPLETE (exit 4), never PASS.

## 5. Positive controls for every gate
Each gate has at least one control, run on the same build profile and judged with the gate's own criterion
(`"like": <gate>`), that must FAIL; `verdict.py --lint` refuses an acceptance file with an uncovered gate. A control
is killed only by the criterion (outcome FAIL): a crash, a timeout or a missing directory is an INPUT_ERROR and never
counts as a detection. Planted NaN or dropped datasets are expected as INPUT_ERROR. A gate whose control is not killed
is not a gate.

| Gate | Control (must FAIL) |
|---|---|
| kernel self-test | the `ALF_GPU_FAULT*` classes; a graded fault near 10× the tolerance (hardening ticket) |
| same-seed vs CPU oracle | `mutate.py scale:<tau dataset>:1e-3` on the smallest entry above 1e-5 of the maximum (FAIL; detection limit ~1e-9 × max\|dataset\|); `nan:`, `drop:` (INPUT_ERROR) |
| paired same-trajectory | `ALF_GPU_TAUSWAP=8` (LOG), `ALF_GPU_TAU_NS=0` (default); `mutate.py taudiag_inflate/taudiag_bias` |
| precision mean | `ALF_GPU_NS=0` (once per toolchain; on the B580/oneMKL it cannot degrade precision, so 302b uses the graded device fault `ALF_GPU_FAULT_STAB=eps:<x>` instead, decisions 26–27); known blind spot: the 207 ZUNMQR defect (+17 % on the τ mean) |
| compare2 | `mutate.py shift:<obs>:5` (5 standard errors of the mean, FAIL); `nan:` (INPUT_ERROR) |
| QREF accuracy (207) | the stand-in `var8` and the production control run (`TAU_NS=0` / `TAUSWAP=8` / graded fault) inside the gate; per gate either `replace: {runs: [qref_swap copies]}` (`mutate.py qref_swap:dev:var8`, FAIL through the device: a gate with device > bound, device = the clean var8; else INPUT_ERROR) or `replace: {fault_runs: [...]}` (device output-fault runs `ALF_GPU_FAULT_TAU=eps:<x>` [+ `_AT`], FAIL only if the fault runs' device exceeds a bound with the gate otherwise as on the clean runs; within the bounds: PASS = not killed); a mutated `data.h5` copy for the QREF identity pair |
| GPU=none identity | a planted declaration appended to a compared file (`acc_gpunone.sh --plant`); a copy of the ctest log with one failed test; other seeds (`data.h5` identity) |
| replay / determinism | a 1-ulp-level difference (`mutate.py scale:…:1e-12`) |

## 6. Statistical gates with known power
Calibrate each with a null run (CPU vs CPU, fresh seeds) and a known small bias. Errors are autocorrelation-corrected
from ≥ 30 independent bins. The CPU reference has ≥ ~10× the statistics of the test or errors are combined in
quadrature. Next to every PASS the report states the detectable effect size. Every compare2 gate carries a **null
control** (CPU vs CPU on two fresh seed sets, `"null": true`, expect PASS; enforced by the lint): in the harness test
of 2026-10-29 a short run (40 bins × 5 sweeps, 6×6) gave a false FAIL on `E` (t = −3.5) that the identical CPU-vs-CPU
comparison reproduced digit for digit, while GPU and CPU agreed to 1e-11 on the same seeds. **Approved 2026-10-29:** maximum-error
statistics are information only; acceptance is on the mean (a fixed quantile over a fixed number of stabilizations
only once calibrated), and maxima are compared only between runs of identical length.

## 7. Determinism (from the measurement of 2026-10-29)
- Where bit identity holds — same binary re-run, same commit rebuilt with the same toolchain — it is demanded.
  Measured 2026-10-29 (stamped, `env -i`, 12×12 β = 10, same binary twice): the LOG path is bitwise reproducible
  (all 38 datasets and the full-precision Precision lines); the default path is **not** (20 of 38 datasets differ, first
  in `Den_eq/back` at ~1e-12 relative; Precision Green mean 6.188 vs 6.180e-10). Until the hardening ticket (212) makes
  it reproducible, replay and non-interference gates run on the LOG path only, and this is stated in the file.
- MPS and CPU jobs alongside do not change results: LOG runs under MPS (2 clients), next to a time-sliced second
  process, or next to 2–3 CPU runs gave `data.h5` bit-identical to a solo run (2026-10-29).
- Across source changes: the documented relative bounds (same-seed per-bin 1e-9 overall and in the τ line, no bin
  above 1e-4) and statistical comparisons.
- Precision summary numbers are never compared to 4 digits.

## 8. Who runs what (tiers; tolerances identical in every tier)
| Tier | Who | Content | GPU time (207-sized ticket) |
|---|---|---|---|
| T0 fast | implementer, every iteration | self-tests and fault controls; 6×6 same-seed both paths | ~2.5 min |
| T1 pre-candidate | implementer, once, on its own frozen candidate (`git archive`; `acc_driver.py --who agent` maps every acceptance set accN to devN = dev seeds rotated by 37·N lines) | the full acceptance on dev seeds | ~90 min |
| T2 acceptance | manager, frozen candidate, unattended (`acc_driver.py`) | all deterministic gates in full; every statistical gate once on fresh seeds; all positive controls | ~120 min |

On top of T2 the manager audits the implementer's report against the raw outputs (`audit.py`) and lists every
mismatch, and an independent `acceptance-verifier` recomputes every verdict (section 10). A ~2 h unattended T2
sequence needs the owner's standing approval of the budget. Runs have no fixed time limit (decision 16): the acceptance
file's `timeout_s` is a hang guard, never a criterion, and run times are not acceptance criteria unless the ticket is about
performance.

## 9. Evidence retention
Raw outputs (`info`, `data.h5`, `run.log`, `provenance.json`, verdict files) stay until the owner's gate, then go to
`~/alf-gpu/archive/tNNN/` with a sha256 manifest. Budget: ~0.6 GB per acceptance; the driver refuses to start below
5 GB free; archive ≤ 2 GB unless the owner approves more. Agents never delete raw evidence; cleanup removes build
trees only. Run directories are never overwritten (the scripts refuse).

## 10. Independent review and verification
- `numerics-reviewer` (Opus) reviews three things separately: (a) the code diff, (b) the acceptance file, (c) scripts
  and verdict tooling. (b) and (c) are reviewed before T2 starts; a finding on (b) after T2 data exists is a criteria
  change (section 3). Any diff touching tests, references, thresholds or seeds is flagged in the review and in the
  owner's gate report.
- `acceptance-verifier` (Opus, fresh, read-only) gets only the candidate sha, the acceptance file and the manager's
  raw outputs; it recomputes every verdict with its own code, then reads the implementer's report and the manager's
  summary and lists every mismatch. A ticket closes only when the scripted verdict, the verifier and the reviewer agree;
  disagreements go to the owner.
- The implementer never edits the acceptance file after the freeze, and never certifies its own corrections.

## 10b. Agent lifecycle
- Implementers on Sonnet by default; the manager may propose Opus per ticket for numerically delicate work.
- Verification never runs in the implementer's context. Corrections of a report go to a fresh verifier.
- When an implementer passes ~250k tokens, or at a phase boundary (candidate → review fixes), it writes a handoff note
  into the ticket (state, decisions, what was tried, open problems, evidence paths) and a fresh agent continues.
- Resuming the same agent is fine only for interruptions (rate limits, deadline changes). After a change to an agent
  definition, spawn new agents.
- The manager restarts per phase from a written handoff; every owner decision lives in the ticket and DECISIONS.md.

## 11. CPU reference cache
`refcache.py` stores CPU reference runs in `~/alf-gpu/refcache/` keyed by the CPU-path sources, build, toolchain,
parameters and seeds; any mismatch is a miss. Only the manager writes to it; budget ≤ 2 GB (oldest entries removed
first, after the owner's gate of the tickets that used them). Details in [BASELINE.md](BASELINE.md).
