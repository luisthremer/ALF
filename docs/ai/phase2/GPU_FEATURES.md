# P2.5 — GPU feature table: run evidence per backend (CPU, GPU=host, nvidia, amd, intel)

Refreshed 2026-11-29 on `Code-modularity-GPU` tip **1d4951bd** (P2.4 steps 1-4 and all P2.6 merges; the later tips 00eefde9 and 4ebca99c change only a job script and the macOS
`configure.sh` branch). Spec: ROADMAP.md section P2.5. The previous version (GPU=host on b0effdbd plus the copied gpu-port doc columns) is section 3 (history).

## How to read it

Cell values (one cell per backend, counted over the runs of the row; `(n)` = n runs, all with that verdict):
- **works** — GPU backends: info says `GPU path (gpu_state): ACTIVE` and a run agrees with the CPU path of the same binary (`ALF_GPU_DISABLE=1`) under the tolerance rule.
  CPU column: the GPU=none build runs the case with exit code 0.
- **refused** — `gpu_supported` refuses; info says `INACTIVE, reason: ...`; the run uses the CPU path and its files are byte-identical to `ALF_GPU_DISABLE=1`. Never a silent wrong answer.
- **stops** — the model or the input reader stops the run (rc != 0).
- **FAIL** — outside the tolerance rule, or rc != 0 on the device path only. Every FAIL is explained below the table.
- **untested** — nothing run settles it (reason in the text).

Columns: **CPU** = GPU=none build (gfortran, melmac); **host** = GPU=host (OpenMP host fallback, melmac); **nvidia** = GPU=nvidia (nvhpc 25.7, Helma H100); **amd** = GPU=amd
(gfortran-14 amdgcn + hipBLAS + HIP, MI210, **experimental, KNOWN_ISSUES R2 open**); **intel** = GPU=intel (ifx 2025.3 + oneMKL + SYCL, SuperMUC-NG Phase 2, Max 1550).
A GPU cell that says *refused* where CPU says *works* is a feature that falls back by design; that is a gap of the GPU line, not a failure.

## How the evidence was made

Every backend ran the same harness (`p25_runs/`; the harness, the TSVs and the other `p25_runs/`, `p26_runs/`, `campaign/` files named below are only in tag `archive/docs-raw-results`, under `docs/ai/phase2/`): one script per machine, `run_backend.sh build|run <repo> <work> <MACHINE> <GPU>` (builds the variants of `build_variants.sh`
first, then the main binary; `run` calls `run_all.sh` and `run_p26.sh`). The CPU column is `run_cpu.sh` (the `--cpu` mode of `p25_run.py`: one run per case on a GPU=none build,
`works` = rc 0). `OMP_TARGET_OFFLOAD=MANDATORY OMP_NUM_THREADS=1`.
Each case (cases in `cases_*.py`, P2.6 cases in `p26_runs/`): Hubbard 4x4 (some 6x6, 8x8, 12x12; 2-20 sweeps) from `Scripts_and_Parameters_files/Start/parameters` with a few edits, same seeds,
run twice by the same binary: GPU path and `ALF_GPU_DISABLE=1`.
- *works*: `confout` byte-identical, every other output file equal to max(1e-11, 100 x Precision Green mean of the CPU run, 30 x null of the case) (rule of `docs/gpu-tolerance-rule.md`,
  `testsuite/GPU.tests/gpu_e2e.py`). Continuous-field cases (Langevin, `P25_CONFOUT_NUMERIC=1`) apply the rule to `confout` too.
- *refused*: info INACTIVE with the quoted reason and every file byte-identical to the CPU run.
- Builds: serial, LOG, STAB1/2/3, QRREF, MPI (np 2), TEMPERING (np 2, 2 groups), PARALLEL_PARAMS (np 2, 2 groups), HDF5, per machine.
- The `expect` column of the TSVs of host and nvidia was rewritten to the P2.6 state (predictions of the 2026-11-26 draft that P2.6 changed); amd and intel keep the literal
  prediction, so their `MISMATCH` rows are the places where that backend differs from the host line.

Run counts and verdicts per backend (`make_features_table.py --counts`; TSVs `results_cpu.tsv`, `results.tsv` (host), `results_h100.tsv`, `results_amd.tsv`, `results_max1550.tsv`):

```
CPU     143 runs  {'works': 139, 'stops': 4}
host    181 runs  {'works': 158, 'refused': 17, 'stops': 5, 'FAIL': 1}
nvidia  180 runs  {'works': 158, 'refused': 17, 'stops': 4, 'FAIL': 1}
amd     199 runs  {'refused': 49, 'works': 134, 'FAIL': 11, 'stops': 5}   (FAIL: R4 rows and the negative control tp-neg-temper)
intel   200 runs  {'works': 166, 'stops': 9, 'refused': 23, 'FAIL': 2}   (2 FAIL = the negative controls tp-neg-temper and fault-gtau, both must fail)
```

**0 wrong results on host, nvidia and intel** (every `works` is inside the tolerance; every `refused` is byte-identical to the CPU path). The one FAIL on host and nvidia is the
negative control `TEMPERING-np2/tp-neg-temper` (`ALF_GPU_FAULT=temper`, it must fail); on intel the same control fails as it should. **amd has one class-A finding (R4).**
Sensitivity of the comparison: the negative controls of ctest `gpu-state-e2e` (`ALF_GPU_FAULT=upd|obs`, tau faults, `ALF_GPU_FAULT_STAB=perm|det`).

Findings of this round (KNOWN_ISSUES rows):
- **R4 (class A, open)**: GPU=amd, `LOG` build, SU(2) Hubbard with `Ltau = 1`: `SpinZ_tau` is written with NaN on the device path, rc 0 (10 cases; `p25_runs/repro_amd_log_su2.sh`). Fix later.
- **I1 (class B, open)**: LRC cases abort with `double free or corruption` in the ifx build, with the device path, with `ALF_GPU_DISABLE=1`, and in an ifx GPU=none build (checked): not a GPU bug, a compiler/LRC host-code issue; gfortran CPU/host/nvidia/amd pass.
- Not findings: amd (after `rf-amd`) still refuses STAB3 (R5, R2) and global tau moves (R6), see the Findings rows; tempering, Propose_S0 and projector were lifted by `rf-amd` (MI210, `p26_runs/results_rf_amd.tsv`, cases `cases_rf_amd.py`, 54 runs); intel: the refusals of Langevin, field type 3, global tau moves, Propose_S0 and projector were lifted by feature `rf-intel` (job 568125, 43 runs, all inside the tolerance rule; `p26_runs/results_rf_intel_max1550.tsv`, cases `p26_runs/cases_rf_intel.py`); only the LRC cases (I1) stay out.

Machines and GPU-hours: melmac (no GPU); Helma H100 (preempt jobs 1494464, 35 min on 1 GPU, and 1496688, Langevin rerun, ~0.7 GPU-h in all, cap 4);
amd MI210 (interactive, not timed); SuperMUC (test partition, job 567922 on one node, limit 59 min, and 568078, HDF5 rerun with the LRZ module `hdf5/1.14.5-intel25`, limit 20 min; cap 10 GPU-h, used at most ~1 node-hour = 4 GPU-h for the first job and ~0.1 for the second; `sacct` was unreachable, so not read back).

## 1. Feature table (16 rows not done on every backend; rows done everywhere are in the Archive at the end)

| Feature | CPU | host | nvidia | amd | intel | Evidence `[build/case]` |
|---|---|---|---|---|---|---|
| LRC (field type 3, Langevin) | works (3) | works (3) | works (3) | works (3) | stops (3) | `serial/mod-LRC, lrc-lang-*` |
| N_delay = -1 (timed) | works (1) | refused (1) | refused (1) | refused (1) | refused (1) | `serial/sch-timed-N-1` |
| Global moves | works (1) | refused (1) | refused (1) | refused (1) | refused (1) | `serial/mv-global` |
| Global moves, discrete Hubbard | stops (1) | stops (1) | stops (1) | stops (1) | stops (1) | `serial/mv-global-discrete` |
| Global tau moves | works (1) | works (1) | works (1) | refused (1) | works (1) | `serial/mv-global-tau` |
| HMC | works (1) | refused (1) | refused (1) | refused (1) | refused (1) | `serial/mv-hmc` |
| MALA | works (3) | refused (3) | refused (3) | refused (3) | refused (3) | `serial/mv-mala-*` |
| LOG | works (17) | works (17) | works (17) | works 9, FAIL 8 of 17 | works (17) | `LOG/hub-* (17 cases)` |
| STAB3 | works (2) | works (18) | works (18) | refused (20) | works (18) | `stab3/*, STAB3/* (P2.6 cases)` |
| STAB1 / STAB2 | works (4) | refused (4) | refused (4) | refused (4) | refused (4) | `stab1/*, stab2/*` |
| QRREF | untested | works (3) | works (3) | works (3) | works (3) | `QRREF/*` |
| MPI + Kondo / Global_moves | works (2) | refused 1, works 1 of 2 | refused 1, works 1 of 2 | refused 1, works 1 of 2 | refused 1, works 1 of 2 | `MPI-np2/mod-kondo, mv-global` |
| Tempering with exchange | works (2) | works 10, stops 1 of 11 | works (10) | works 10, stops 1 of 11 | works 10, stops 1 of 11 | `TEMPERING-np2/temper-*, tp-*` |
| Tempering without determinant (tp-mz-nodet) | untested | stops (1) | untested | stops (1) | stops (1) | `TEMPERING-np2/tp-mz-nodet` |
| HDF5 | untested | works (4) | works (4) | works (4) | works (4) | `HDF5/*` |
| Restart | untested | works (2) | works (2) | works (2) | works (2) | `serial/restart-*` |

Reading the rows that are not all-works:
- Columns CPU = works with GPU cells *refused* (timed `N_delay`, Global_moves, HMC, MALA, STAB1/2): the GPU line falls back to the CPU path by design; `refused` is verified byte-identical.
- *MPI + Kondo / Global_moves*: the Kondo case works, the Global_moves case is refused (as serial).
- *Tempering without determinant* and *Global moves, discrete Hubbard*: the model stops the run on every path (CPU included).
- *LOG, amd*: the FAIL cells are R4.
- *CPU untested* cells (QRREF, HDF5, Restart, tempering p26 cases): the CPU is the reference side of every GPU comparison; HDF5/restart/QRREF compare two runs and have no GPU=none run in this harness.

## 2. What is still refused or untested (ranked by how often production needs it)

1. **GPU=amd (R2 / R4 / R5 / R6)** — production needs it most where MI210 time is available: STAB3 (NaN `Green_tau` for Hubbard with `Ltau = 1`, R5) and global tau moves (Mz Hubbard aborts, R6) stay refused; tempering, Propose_S0 and projector run since `rf-amd`; `LOG` + SU(2) + `Ltau = 1` writes NaN (R4, class A, open: the first fix).
2. **GPU=intel** — nothing refused any more for verification reasons (`rf-intel`: Langevin, field type 3, global tau moves, Propose_S0, projector run and agree); LRC aborts in every ifx build (I1, also GPU=none). Port work is verification runs, not new kernels.
3. **All GPUs** — `Global_moves` (needs field type 3 on the device and a host hook in `Global_mod`), timed `N_delay = -1`, HMC, MALA, STAB1/2 (kept refused by design, see P2.6 stab): fall back to the CPU, never wrong.
4. **Untested, no stock model reaches them** (each needs a unit test that builds `Op_V` directly, > 150 lines per case: left untested in P2.5): HS field type 4 with diagonal operators, vertices with differing field types between flavours, time-dependent coupling `g_t`, a static element after a time-dependent one.
5. **Not on this line / not run**: defect model with time-dependent hopping, entanglement (Renyi), a full-model run at N ~ 3000 (the det-phase fix is covered by unit tests only), tempering without determinant (stops everywhere).


## P2.6 stab: STAB1, STAB2, STAB3 (2026-11-27)

Feature `p26-stab` (design `.handoff/P2_6_stab_design.md`). **STAB3 ported, STAB1/STAB2 kept refused.**

Why STAB1/STAB2 stay refused: (1) nobody runs them: no production run (none of 9185 `info` files on the owner's Mac is from a STAB1/2
build), no CI job, and the upstream manual (`Documentation/running.tex`) calls STAB1 "for reference only"; (2) a port is a second device
stabilisation, not a variant: their own wrap order (`wrapur/wrapul`: B-product from the identity, then x U x D), two decompositions
(`UDV_WRAP_Pivot`), their own CGR (UDV of TPUP, `INV`, `ZGETRF`, `ZGETRS`) and CGR2_2, about the size of P2.4 steps 1b-1d; (3) the tracked
phase (S1) does not apply (their CGR needs the LU for G itself; `Det_C` in STAB1's pivot is the raw product of the underflow class), so the
device would need the LU at every CGR; (4) the refusal already gives output byte-identical to `ALF_GPU_DISABLE=1`: slower, never wrong.

STAB3 on the device: decompose, wraps, scale test and det tracking are the default ones (STAB3 changes only CGR and CGR2_2 on the CPU).
CGR: `k_tpup_stab3` (the four cases of `cgr1_mod`), RHS rows / columns scaled by 1/D where D > 1 (`k_rowscale_d`, `k_colscale_d`); CGR2_2:
D1m/D2m split and rows of V1^-1 / U2^dagger scaled (`k_dm_d`, `k_rowscale_d`). The QR of CGR and CGR2_2 is host ZGEQP3, as for STABLOG
(16 N^2 B each way per CGR): with the device pre-pivoted QR (`la_zqrpp`) the split matrix, whose columns are not graded, gave a Precision Green
twice as noisy as the default path (table). What remains: at L = 16 the STAB3 device Precision Green is 3x the CPU (default device path
1.5x), at L = 8 the same as the default path; the device decompose (pre-pivoted, shared with the default path) is the suspected source, not
proven. The CGR itself is exact against the host STAB3 CGR on the same states (self-test 3e-15).

Evidence (melmac, gfortran, GPU=host, `OMP_NUM_THREADS=1`, Hubbard from `Scripts_and_Parameters_files/Start`, 6 sweeps x 2 bins, GPU path vs
`ALF_GPU_DISABLE=1` of the same binary, same seeds; scripts `~/work/ALF_P2/p26stab/` on melmac):

| Check | Result |
|---|---|
| GPU=none default and STAB3, GPU=host default and LOG: branch vs base ad11a3b4, 16 serial scenarios of `test_branch_parameters.json` | all byte-identical (4 x 16) |
| ctest, STAB3 GPU=host build | 144/144 (gpu-stab-selftest: device vs host CGR max rel diff G 3.1e-15, phase 0; tracked vs LU phase 0; gpu-state-e2e incl. tau pass, faults, phase modes) |
| ctest, STAB1 / STAB2 GPU=host builds | 105/144: the 39 GPU self-tests need an active GPU path; same failing list on the base build (pre-existing, no CI job builds these) |
| STAB1, STAB2: Start run, GPU path vs `ALF_GPU_DISABLE=1` | refusal in `info`; all 33 output files byte-identical |
| Precision Green mean GPU/CPU, Mz Hubbard, geometric mean of the ratio over seeds | L = 8 (8 seeds): default 1.76, STAB3 **1.80** (with the device pre-pivoted QR in CGR: 3.74, not used); L = 16 (4 seeds): default 1.45, STAB3 **2.99** |
| Precision Green mean, Mz L = 16, Start seed (GPU / CPU) | default 8.4e-11 / 6.2e-11; STAB3 1.7e-10 / 6.5e-11; STAB3 with the pre-pivoted QR in CGR 8.7e-10 / 6.5e-11 |
| **CUDA, Helma H100** (nvhpc 25.7, STAB3 GPU=nvidia build of cb921d86, preempt job 1468768, ~0.5 GPU-h in all) | ctest 147/147; GPU vs `ALF_GPU_DISABLE=1`: confout identical and observables within the rule at Mz L = 8 (2.7e-10, tol 2.3e-9), with submatrix, SU(2) L = 8, Mz L = 16 (1.7e-9, tol 4.2e-9); Precision Green GPU/CPU at L = 8 over 8 seeds 1.39 |
| STAB3 GPU vs CPU, `confout` | byte-identical in every case (4x4 e2e set, L = 8 Mz / SU(2) / submatrix, L = 16, L = 8 Beta = 20 U = 8) |
| STAB3 GPU vs CPU, observables (rule of `gpu_e2e.py` before P2.4 step 3: max(1e-11, 100 x Precision Green mean of the CPU run); now `docs/gpu-tolerance-rule.md`) | within the rule: 4x4 e2e set, SU(2) L = 8 (5e-13), Mz L = 16 (1.9e-10, tol 6.5e-9), Beta = 20 U = 8 (3.1e-4, tol 4.3e-4); **just above it** on the Start seed at Mz L = 8, also with submatrix: SpinXY_eq 7.5e-9 against 6.5e-9 (default build, same seed: 3.9e-9), because the GPU run's Precision Green there is 3.3x the CPU one |

## P2.6 global: global tau moves and Propose_S0 (2026-11-28)

Feature `p26-global` rebased on `Code-modularity-GPU` d8ec98eb (projector, G11, STAB3 included). Code commits: `gpu_update` device PlaceGR / H5, global tau moves (INTERMEDIATE mode, G backup `G_st_d`), `gpu_state` refusals + tests.

**melmac (GPU=host / GPU=none, GNU)**
- GPU=none: 16/16 models byte-identical to d8ec98eb.
- GPU=host: identical except LRC and Hubbard_Global_moves (info line only: refusal text) and Z2_Matter (now on the GPU path; confout identical, observables within 7e-15).
- ctest GPU=host: 159/159.
- 51 GPU vs `ALF_GPU_DISABLE=1` comparisons (`extra.py`: L 4/8, N_Global_tau 1/4, full/partial range, 3 schemes, Ltau 0/1, CGR_LU=2, Z2, Spin_Peierls and Hubbard S0): all OK, confout identical; PG ratio GPU/CPU <= 2.2; fault-upd seen.

**Helma H100 (GPU=nvidia, job 1476030, 12 min)**: ctest `gpu-|52-global` 56/56. GPU vs disabled, same seeds, confout identical in all cases:

| case | max scaled diff (tol) | PG ratio | CPU time act / dis [s] |
|---|---|---|---|
| mz L8 gt4 partial | 3.3e-11 (7e-8) | 1.32 | 8.6 / 1.2 |
| mz L8 gt4 full Ltau=1 | 6.2e-12 (3.7e-10) | 1.34 | 5.8 / 2.0 |
| mz L8 gt4 partial submatrix | 3.3e-11 (7e-8) | 1.33 | 5.6 / 1.4 |
| mz L16 gt8 partial | 1.9e-10 (1.4e-7) | 2.23 | 38.5 / 56.4 |
| mz L16 gt8 partial submatrix | 1.8e-10 (1.4e-7) | 2.23 | 24.2 / 55.8 |
| Z2 L8 gt | 1.8e-14 (1e-11) | 1.01 | 16.6 / 1.2 |
| Spin_Peierls L12 Propose_S0 | 9.6e-11 (2.9e-9) | 1.61 | 20.2 / 7.3 |

Open nit: `G_st_d` (Ndim^2 N_FL, 16 B) is allocated lazily and never freed. Global tau + projector on the device is not covered by a dedicated case.

## 3. History: the table of 2026-11-26 (GPU=host on b0effdbd, gpu-port doc columns)

Kept as it was, for the prose of the cells and the copied gpu-port doc columns (NVIDIA / Intel / AMD "doc" columns: copied from `fork/gpu-port:docs/gpu/{FEATURES,NOT_IMPLEMENTED,VERIFICATION}.md`
and `docs/gpu/platforms/*` (all: tag `archive/gpu-port-unified`, path `docs/gpu/`), state 2026-11-13, *not re-checked*; `works*` = the doc says the code path exists, no run on that vendor documented). The "New line, GPU=host (run)" column here
is the evidence of b0effdbd (107 runs, `p25_runs/results_b0effdbd.tsv`) and the P2.6 additions written into it; **section 1 supersedes it with runs on the current tip**.
Some cells below still say "vendor columns do not exist yet" or give single-backend statements; read them as history.

Backends of gpu-port: NVIDIA = nvfortran OpenMP offload + cuBLAS/cuSOLVER; Intel = ifx + oneMKL + SYCL shim; AMD = gfortran amdgcn + hipBLAS + HIP kernels.

| Feature | NVIDIA (gpu-port doc) | Intel (doc) | AMD (doc) | New line, GPU=host (run) | Evidence (run `[build/case]` or test) |
|---|---|---|---|---|---|
| **Models** | | | | | |
| Hubbard, `N_FL` 1 or 2, field types 1, 2, rank-1 diagonal vertices | works | works | works | **works**: Mz (N_FL 2) and SU(2) (N_FL 1), 4x4 and 6x6 (20 sweeps), N_leg ladder, bilayer square | `[serial/hub-mz-4x4]`, `hub-su2-4x4`, `hub-mz-6x6-20sw`, `hub-su2-6x6-20sw`, `hub-ladder`, `hub-bilayer-square`; ctest `gpu-state-e2e` |
| Kondo | host-assisted only if structure tests pass; not run | same | same | **works** (P2.6.1): standard, delayed N_delay 4 / 16 (rank-2 delayed device path), submatrix 4; max scaled diff 2.5e-12; GPU=amd works (`gpu-amd-p26`, MI210 2.5e-12; 8x8 Dimer_tau G9) | P2.6.1 `p26_runs/` (GPU path ACTIVE vs ALF_GPU_DISABLE=1, same seeds: confout identical, observables within the e2e rule); ctest `gpu-state-e2e` cases `kondo-*`, `tV-*`, `sp-*` |
| tV | same | same | same | **works** (P2.6.1): standard, delayed 4 / 16, submatrix 4, and Ltau = 1 (tau pass with operator segments); max scaled diff 1.9e-13; GPU=amd works (`gpu-amd-p26`, MI210 1.2e-13) | P2.6.1 `p26_runs/` (GPU path ACTIVE vs ALF_GPU_DISABLE=1, same seeds: confout identical, observables within the e2e rule); ctest `gpu-state-e2e` cases `kondo-*`, `tV-*`, `sp-*` |
| Spin_Peierls | same | same | same | **works** (P2.6.1, field type 4 on the device): standard, delayed 4 / 16, submatrix 4; max scaled diff 8.9e-11 (tol 2.5e-10); GPU=amd works at 6x6 (`gpu-amd-p26`, MI210 2.1e-10); 12x12 KNOWN_ISSUES G10 (all vendors' device algorithm, also GPU=host) | P2.6.1 `p26_runs/` (GPU path ACTIVE vs ALF_GPU_DISABLE=1, same seeds: confout identical, observables within the e2e rule); ctest `gpu-state-e2e` cases `kondo-*`, `tV-*`, `sp-*` |
| Z2_Matter | same | same | same | **refused**: `Hamiltonian Z2_Matter: Op_V(1,1) is not diagonal` | `[serial/mod-Z2-matter]` |
| LRC | same | same | same | **works** (P2.6 `p26-langevin`, field type 3 on the device, Langevin runs): `lrc-lang-4x4`, `lrc-lang-12x12`; GPU=intel works since `rf-intel` (was: refuses, Langevin not verified there) | `p26_runs/cases_langevin.py` |
| Plain_Vanilla | same | same | same | **works** (P2.6 `p26-calcfl`): device updates (standard, delayed, submatrix) and stabilisation with `ham%weight_reconstruction` in the ratio and the CGR phase; observables and tau pass on the host (`GR(T)_reconstruction`; info `GPU observables: HOST`, `GPU tau pass: OFF, reason: Projector or reconstruction`). Same seeds vs `ALF_GPU_DISABLE=1`: confout byte-identical, scaled diff <= 1.3e-11 (U > 0 half filling, 4x4 and 6x6) and <= 7e-16 (U < 0 off half filling); CUDA H100 the same (<= 2.5e-12, also 8x8). GPU=amd works (`gpu-amd-calcfl`, MI210: 4x4 and 8x8, <= 3.2e-10 at half filling (tol >= 2.5e-9), <= 2.9e-14 for U < 0). With `Projector = T`: `projector code is not supported` | ctest `gpu-state-e2e` cases `pv-*` (GPU=host, melmac); Helma job 1468063 (GPU=nvidia); `[serial/mod-plain-vanilla-proj]` |
| LR_Jz_Test | not run | same | same | n/a (not built on this line) | `Prog/Hamiltonians/` |
| Non-diagonal `Op_V` | refused | refused | refused | **works** (P2.6.1; N <= 8): dense-block wraps (N_Type 1 and 2), operator segments in the slice kernels; device kernels against Operator_mod 0 .. 5e-17 (`ALF_GPU_SELFTEST=2`); GPU=amd works (`gpu-amd-p26`: HIP versions of the wrap and rank-r kernels) | `p26_runs/`; ctest `gpu-state-e2e` |
| HS field type 3 (continuous) | refused | refused | refused | **works** (P2.6 `p26-langevin`; Hubbard `Continuous = T`, sequential updates): phi = Re f on the device, exp formed on the device (nd path); GPU=intel works since `rf-intel` | `p26_runs/cases_type3.py` |
| HS field type 4 | refused | refused | refused | **works** for non-diagonal operators (Spin_Peierls; exp(Phi g E) formed on the device); diagonal type-4 operators refused (no stock model) | `p26_runs/` sp-* |
| Rank > 1 vertices (`N_non_zero` > 1) | refused | refused | refused | **works** (P2.6.1): r x r block D->H, Upgrade2's ratio on the host, accept G <- G - G(:,P) W R on the device; delayed: r new columns of X, Y per accept | `p26_runs/` (Kondo, tV, Spin_Peierls: r = 2) |
| Field type differs between flavours | refused | refused | refused | untested (no stock model produces it) | code only |
| Time-dependent coupling of `Op_V` (`g_t`) | refused | refused | refused | untested (no model with `g_t` on this line) | code only |
| `Calc_Fl` / weight reconstruction | refused | refused | refused | **works** (Plain_Vanilla, row above; device observables for the `Calc_Fl` reconstruction since 8488890f, `Predefined_Obs_Recon_mod.F90`); GPU=amd works (`gpu-amd-calcfl`) | ctest `gpu-state-e2e` `pv-*` |
| **Hopping, Trotter** | | | | | |
| Checkerboard hopping | works | works | works | **works** (default) | all Hubbard runs; ctest `gpu-wrap-selftest` |
| Dense hopping | works | works | works | **works** (`Checkerboard = F`) | `[serial/hub-checkerboard-F]`; ctest `gpu-state-tables-dense`, `gpu-wrap-selftest-dense` |
| Symmetric Trotter (`Symm`) | works | works | works | **works** with `Symm = T` (default) and `Symm = F` | `[serial/hub-symm-F]` |
| Time-dependent hopping `Op_T` with `g_t` (defect) | works | works | works | untested on this line (defect model not on this line, no test for the `td_*` tables) | none; P2.6 "defect model" |
| Static element after a time-dependent one | refused | refused | refused | untested (no model) | code only |
| N_SUN | untested | untested | untested | **works**: `N_SUN = 4` with Mz = F (N_FL 1) and Mz = T (N_FL 2) | `[serial/hub-nsun4-su2]`, `hub-nsun4-mz` |
| Complex hopping | works | works | works | **works**: twist `Phi_X = 0.25` and flux `N_Phi = 1` (complex `Op_T`) | `[serial/hub-complex-phiX]`, `hub-complex-flux` |
| **Update schemes** | | | | | |
| Sequential local updates, rank 1 | works | works | works | **works** | `[serial/hub-mz-4x4]`; `gpu-state-e2e` |
| Delayed updates | works | works | works | **works** (`N_delay` 4, 16) | `[serial/sch-delayed-N4]`, `sch-delayed-N16-su2` |
| Submatrix updates | works | works | works | **works** (`N_delay` 4) | `[serial/sch-submatrix-N4]` |
| Delayed/submatrix for non-Hubbard models, rank > 1, non-diagonal vertices | refused | refused | refused | **works** (P2.6.1): delayed keeps G = G0 - X Y^T across general vertices (rank-r columns, X/Y follow the dense wraps); submatrix flushes before them as the CPU does (K_ND = 1); schemes agree bin for bin within 6.3e-11 (gate K4 1e-9), confout identical | `p26_runs/`, K4 check |
| `Sequential_scheme = "auto"` | n/a | n/a | n/a | **works** (P2.6.2): diagonal vertices -> submatrix, non-diagonal -> standard, printed in the info file; rule and data in `GPU_SCHEME_RULE.md` | `[e2e mz-auto-N4, kondo-auto]`, `[serial/sch-auto]` |
| Timed `N_delay = -1` with delayed/submatrix | untested | untested | untested | **refused**: `timed automatic N_delay (N_delay = -1) is not supported on the GPU path` | `[serial/sch-timed-N-1]` |
| `Lowrank_cross_slice` | refused | refused | refused | n/a: the input reader stops (unknown namelist variable, exit 2) | `[serial/sch-lowrank-cross-slice]` |
| Global moves (`Global_moves`) | refused | refused | refused | **refused** (P2.6 `p26-global`): `global moves (Global_moves) are not supported on the GPU path: no device-path model implements Global_move (Hubbard only for type-3 fields)`; discrete Hubbard `Global_moves = T` stops in the model on every path (`Global_move not implemented`). Port when field type 3 reaches the device: host-fallback hook in `Global_mod` | `[serial/mv-global]`, `mv-global-discrete`; ctest `gpu-state-refusals` |
| Global tau moves (`Global_tau_moves`, `N_Global_tau` > 0, partial `Nt_sequential` range) | refused | refused | refused | **works** (P2.6 `p26-global`): `gpu_random_update` mirrors `Wrapgr_Random_update` (host proposal, standard device wraps and updates, INTERMEDIATE / FINAL modes, device copy of G for a rejected multi-flip move), `gpu_placegr` the H5 placement; same random numbers as the CPU. GPU=intel: **works** since `rf-intel` (job 568125, `mz-gtau-*`, `z2-gtau*`, negative control `fault-gtau` fails as it must). GPU=amd: **refused** (`global tau moves are not supported on GPU=amd (KNOWN_ISSUES R6)`: `rf-amd` run, Mz Hubbard cases abort with "Unstable matrix") | ctest `gpu-state-e2e` `mz-gtau-*`, `z2-gtau*`, negative control `fault-gtau`; `52-global-tau-range` (H5) on the GPU path |
| Langevin | refused | refused | refused | **works** (P2.6 `p26-langevin`, part A): force pass and storage reset on the device (`gpu_langevin_mod`); field update, S0, clipping and random numbers stay on the host in CPU order; with Ltau = 1 device observables are refused (Tau_m measures on the host); GPU=intel works since `rf-intel` (job 568125) | `p26_runs/cases_langevin.py` |
| HMC | refused | refused | refused | **refused**: `HMC is not supported on the GPU path` (part B) | `[serial/mv-hmc]` |
| MALA (sequential, global, global-tau) | refused | refused | refused | **refused**: `MALA updates are not supported on the GPU path` (all three) | `[serial/mv-mala-seq]`, `mv-mala-global`, `mv-mala-global-tau` |
| `Propose_S0` | refused | refused | refused | **works** (P2.6 `p26-global`): the T0 test of WRAPGRUP/DO was already mirrored, only the refusal went. GPU=intel: **works** since `rf-intel`; GPU=amd: **works** since `rf-amd` (`mz-propose-s0*`, `z2-propose-s0`, `mv-propose-S0`, MI210) | ctest `gpu-state-e2e` `mz-propose-s0*`, `z2-propose-s0` (type-1 vertices only, as on the CPU) |
| **Stabilisation** | | | | | |
| Default (pre-pivoted QR) | works | works | works | **works**: info `GPU stabilization (step 1d): ACTIVE`, CGR phase from the tracked reflector determinants (1f) | all `serial` Hubbard runs; ctest `gpu-stab-selftest`, `gpu-stab-selftest-nwrap7` |
| `LOG` | host-assisted | same | same | **works** (host `ZGEQP3` in CGR, `STABLOG`): the whole case table (41 cases: 20 works, 19 refused, 2 stops) gives the same verdicts as the serial build | `[LOG/*]`; info `GPU tau pass ... CGR2_2 QR: host ZGEQP3 (STABLOG)` |
| STAB3 | refused | refused | refused | **works** (P2.6 `p26-stab`): info `... STAB3: D+/D- split and host ZGEQP3 in CGR`; CGR and CGR2_2 split the scales as `cgr1_mod` / `cgr2_2_mod`, QR by host ZGEQP3 as STABLOG; tracked det(U) phase (S1) applies. GPU=amd: **refused** (`STAB3 is not supported on GPU=amd (KNOWN_ISSUES R2, R5: NaN in the tau observables)`; `rf-amd`: Kondo, tV, Spin_Peierls pass, Hubbard with `Ltau = 1` writes NaN in `Green_tau`) | [§ P2.6 stab](#p26-stab-stab1-stab2-stab3-2026-11-27); ctest 144/144 in a STAB3 GPU=host build (gpu-stab-selftest: device vs host STAB3 CGR 3.1e-15, gpu-state-e2e); CI job GPU=host STAB3 |
| STAB1, STAB2 | refused | refused | refused | **refused** (compile-time, whole build): `STAB1/STAB2 (legacy stabilization, reference only) are not supported on the GPU path: use the default, STAB3 or LOG`; output byte-identical to `ALF_GPU_DISABLE=1` | [§ P2.6 stab](#p26-stab-stab1-stab2-stab3-2026-11-27) |
| `QRREF` | untested | untested | untested | **works** (3 cases, `QRREF is defined` in info, GPU path ACTIVE) | `[QRREF/hub-mz-4x4]`, `hub-su2-4x4`, `sch-delayed-N4` |
| Determinant-phase underflow, N >~ 2950 | fixed only on `fix/det-phase-underflow` | same | AMD own branch | **works as a unit test** (tracked det(U) formula at n = 3200 gives modulus 1 and the analytic phase; LU phase rule bitwise); no full-model run at that N here (needs a lattice of ~3000 sites) | ctest `gpu-stab-phase`, `gpu-stab-refdet`, `gpu-stab-refdet-3200`; KNOWN_ISSUES DP-GPU |
| **Observables** | | | | | |
| Equal-time, Hubbard | works | works | works | **works on the device**: `GPU observables (step 1e): DEVICE` (also with `ham_h0 /= 0` pinning, `LOBS_ST/LOBS_EN = 10/40` window, `Ltau = 0`) | `[serial/hub-h0-pinning]`, `hub-lobs-window`, `hub-ltau0`; ctest `gpu-obs-*` |
| Equal-time, other models | host-assisted | same | same | refused with the model (whole run on the CPU path) | `[serial/mod-*]` |
| Custom user observables | host-assisted | same | same | n/a on the device (observables of a model are on the device only for Hubbard; other models never get there) | as above |
| Time-displaced, `Ltau = 1`, Hubbard | works | code only | code only | **works**: `GPU tau pass (step 1e): ACTIVE`, `Green_tau`, `SpinZ_tau`, ... compared in every Ltau = 1 run | `[serial/hub-mz-4x4]`; ctest `gpu-tau-selftest-*` |
| Defect local observables | works | works | works | n/a (defect = P2.6) | — |
| Entanglement (Renyi) | CPU only | CPU only | CPU only | CPU only (not run) | — |
| **Projector, MPI, I/O** | | | | | |
| Projector (`Projector = .T.`) | refused | refused | refused | **works** (feature p26-projector): device decompose of the Ndim x N_part states and CGRP, host `Tau_p` for Ltau = 1 (udvr and G exported once per sweep); Mz and SU(2), Ltau 0 and 1, standard / delayed / submatrix, Nwrap > Thtrot+1, Theta 2 and 5; GPU=host and CUDA (H100). GPU=intel works since `rf-intel` (`proj-*`, `mod-plain-vanilla-proj`). GPU=amd works since `rf-amd` (`proj-*`, `mod-plain-vanilla-proj`, MI210, all within the rule) | e2e `proj-*` cases (`gpu_e2e.py`); ctest `gpu-stab-selftest-proj`, `gpu-stab-fault-proj-*` |
| MPI independent walkers | works | works | untested | **works** with `mpirun -np 2` (MPI build, GPU=host): Mz, SU(2), delayed, submatrix ACTIVE and equal to the CPU path; Kondo refused as serial | `[MPI-np2/hub-mz-4x4]`, `hub-su2-4x4`, `sch-delayed-N4`, `sch-submatrix-N4`, `mod-kondo`, `mv-global` |
| `PARALLEL_PARAMS` (PP) | works | works | works | **works**: two groups of one rank (Temp_0: U = 4, Temp_1: U = 3.5), Mz and SU(2) delayed ACTIVE, every `Temp_k` file equal to the CPU path | `[PP-np2/grp-mz-4x4]`, `grp-su2-4x4-delayed` |
| Tempering with state exchange | works (P2.6, H100, 2 ranks on 2 GPUs: `p26_runs/tempering`) | works (P2.6, Max 1550, 2 and 4 replicas) | works since `rf-amd` (MI210, 2 ranks: 10 of 10 cases, negative control fails) | **works** (P2.6 `p26-tempering`): host Exchange_Step bracketed by gpu_temper_pre/post; 2 and 4 replicas, std/delayed/submatrix, Ltau 0/1, LOG, Spin_Peierls; every `Temp_k` equal to the CPU path; negative control `ALF_GPU_FAULT=temper` fails | `p26_runs/tempering/`, `[TEMPERING-np2/temper-mz-4x4]` |
| HDF5 output | works | works | untested | **works**: `data.h5` equal to the CPU path (`h5diff -d tol`), `confout_0.h5` exact; Kondo refused with exact h5 equality | `[HDF5/hub-mz-4x4]`, `hub-su2-4x4`, `sch-delayed-N4`, `mod-kondo` |
| Restart (`confin`/`confout`) | works | untested | untested | **works**: second run from `confout` -> `confin`, 2 + 2 bins, GPU path and CPU path equal (Mz; SU(2) delayed) | `[serial/restart-mz]`, `restart-su2-delayed` |
| Rank-to-GPU binding | wrapper | `ZE_AFFINITY_MASK` | untested | n/a (no device) | — |
| `ALF_GPU_DISABLE=1` | refused-by-request | same | same | **refused**: `GPU path (gpu_state): INACTIVE, reason: disabled by ALF_GPU_DISABLE=1` (the CPU side of every comparison) | every `disabled` run; ctest `gpu-state-disable` |
| No offload device | refused | refused | refused | allowed in GPU=host: `ACTIVE ..., OpenMP host fallback (no offload device)` | every active run |

Run evidence in the gpu-port docs (not repeated on the new line):

| Backend | Where | What | Scope |
|---|---|---|---|
| AMD MI210 | `CONSOLIDATION.md` (gpu-port) | GPU vs same-compiler CPU 1.15e-14 (L=6), 5.0e-14 (L=12); L=6..24 | Hubbard defect, `Symm = T`, `N_FL = 2` |
| Intel Max 1550 | same, `platforms/intel_pvc_supermuc_ng2.md` | 2.2e-15 (L6F) .. 5.5e-11 (L6T); L6T with V7 switches 1.36e-10 against tolerance 1e-10 (noise-limited, open) | Hubbard defect, L=6..24; 8..32 rank runs |
| NVIDIA A30 | `BENCHMARKS.md`, `MPI_GPU.md`, `PP_GPU.md` | production and acceptance; unified-commit comparison **not run** | Hubbard, defect, MPI, PP |
| NVIDIA H100 (Helma) | `platforms/helma_h100.md` | L=8 5.2e-13, restart, benchmarks to L=32; nvhpc 24.11 aborts at L=8 (`la_qrpp` NaN), use 25.7 | Hubbard defect, PP, MPS |
| New line, GPU=host | `p25_runs/` | 107 runs listed above, 51/51 GPU ctests | Hubbard 4x4/6x6 and the stock models (refusals), no vendor |

## 4. Open items for the owner / manager

- R4 (class A, GPU=amd, `LOG` + SU(2) + `Ltau = 1`): open, fix is its own feature (reproducer `p25_runs/repro_amd_log_su2.sh`). I1 (class B, LRC abort in every ifx build, also GPU=none): open.
- Refusals that need a fix, not a verification run: GPU=amd STAB3 (R5), GPU=amd global tau moves (R6). Intel (`rf-intel`) and the other amd rows (`rf-amd`) are done.
- Rows left untested for lack of a model: field type 4 diagonal, differing field types, `g_t`, static after time-dependent (a unit test that builds `Op_V` directly; not done in P2.5, > 150 lines per case).
- The table must be refreshed at each merge of the GPU line: `run_backend.sh` on each machine, then `make_features_table.py`.

## rf-intel2 (2026-11-30): the remaining refused features, on GPU=host, GPU=intel (Max 1550) and GPU=nvidia (H100)

Evidence: `p26_runs/results_rf_intel2_{host,max1550,h100}.tsv`, cases `p26_runs/cases_rf_intel2.py` (serial), `p25_runs/cases_main.py --only mv-global,mod-kondo` (MPI-np2),
`p26_runs/tempering/cases_tempering.py` (TEMPERING-np2); GPU path vs `ALF_GPU_DISABLE=1`, same seeds, tolerance rule. GPU=amd not run (owner: no AMD this week); its rows stay as in the table above.

| Feature | host | intel | nvidia | How | Negative control |
|---|---|---|---|---|---|
| Global moves (`Global_moves`, continuous) | works | works | works | host `Global_Updates` bracketed by `gpu_temper_pre/post` (as the tempering exchange) | `mv-global-neg` (`ALF_GPU_FAULT=temper`, discrete moves with accepted flips) fails on all three |
| MPI + Kondo / Global_moves | works | works | works | no code change (same bracket per rank) | as above |
| HMC | works | works | works | leapfrog of the device force pass + storage reset (Langevin hooks); determinants by the host `Compute_Fermion_Det` on a host-rebuilt storage; device observables refused with Ltau = 1 | `mv-hmc-neg` (`ALF_GPU_FAULT=lang`) fails |
| MALA, global | works | works | works | as HMC | `mv-mala-global-neg` fails |
| MALA, sequential and global tau | works | works | works | **host sweeps** (`gpu_host_sweep`): the sweep runs on the host, no device speed-up; result = CPU result (scaled diff 0) | none possible (no device state is used) |
| LRC on intel | works | works (I1 fixed) | works | `LRC_Print`: explicit format (ifx runtime bug, KNOWN_ISSUES I1) | - |
| Global moves, discrete Hubbard | works | works | works | new model code: site flip `f -> -f` along time; **physics check against runs without the move and ED: `p25_runs/PHYSICS_CHECK_GLOBAL_MOVE.md`** | via `mv-global-neg` |
| Tempering with exchange (the "stops") and without determinant | works | works | works | the "stops" was the test `tp-mz-nodet` (Hubbard U replicas with an action-only weight: wrong on the CPU too, stops by design); new valid cases `tp-z2-det`, `tp-z2-nodet` (Z2_Matter replicas in `ham_K`) | `tp-z2-nodet-neg`, `tp-neg-temper` fail |

Notes: (1) `Global_moves` on the device path costs a full D->H and H->D of all stacks and G every sweep (the host `Global_Updates` bracket); HMC and global MALA do the same per determinant. (2) HMC with Global_moves and HMC with the tempering exchange work since `gpu-followup-1` (the stale-L_Forces bug HF1 is fixed on the CPU path); projector + Langevin / HMC / global MALA with Ltau = 1 (PJ1) works since `bugs-gpu-1` (the host `udvst` for `Tau_p` is filled with N_part columns, as in the sweep). (3) The negative controls `mv-hmc-neg`, `mv-mala-global-neg` (`ALF_GPU_FAULT=lang`, stale `nsigma_d` in `gpu_lang_reset`) fail through the observables and G (Den_eq, Green_eq, Ener_scal), not through acceptance rates.

Counts: host {'works': 23, 'FAIL': 5, 'stops': 1, 'refused': 5}; intel {'works': 30, 'refused': 5, 'FAIL': 5, 'stops': 1}; nvidia {'works': 30, 'refused': 5, 'FAIL': 5, 'stops': 1} (FAIL = negative controls, stops = `tp-mz-nodet`, refused = the L1 / L2 refusals and `mv-hmc-global`, byte-identical to the CPU path).

## Archive (done everywhere)

Rows whose every column (CPU, host, nvidia, amd, intel) is *works*, moved here by `make_features_table.py` (22 rows). Evidence key `[build/case]` as above.

| Feature | CPU | host | nvidia | amd | intel | Evidence `[build/case]` |
|---|---|---|---|---|---|---|
| Hubbard Mz / SU(2), 4x4 .. 6x6, ladder, bilayer | works (11) | works (11) | works (11) | works (8) | works (11) | `serial/hub-*` |
| Kondo | works (5) | works (5) | works (5) | works (5) | works (5) | `serial/mod-kondo; p26 cases_p26` |
| tV | works (6) | works (6) | works (6) | works (6) | works (6) | `serial/mod-tV; p26 cases_p26` |
| Spin_Peierls (field type 4, non-diagonal) | works (5) | works (5) | works (5) | works (5) | works (5) | `serial/mod-spin-peierls; p26 cases_p26` |
| Z2_Matter | works (1) | works (1) | works (1) | works (1) | works (1) | `serial/mod-Z2-matter` |
| Plain_Vanilla (Calc_Fl) | works (9) | works (9) | works (9) | works (9) | works (9) | `serial/mod-plain-vanilla, pv-*` |
| HS field type 3, sequential (Hubbard Continuous) | works (11) | works (11) | works (11) | works (11) | works (11) | `serial/t3-*, mv-continuous-seq` |
| N_SUN 4 | works (2) | works (2) | works (2) | works (2) | works (2) | `serial/hub-nsun4-*` |
| Complex hopping | works (2) | works (2) | works (2) | works (2) | works (2) | `serial/hub-complex-*` |
| Dense hopping (Checkerboard = F) | works (1) | works (1) | works (1) | works (1) | works (1) | `serial/hub-checkerboard-F` |
| Symm = F | works (1) | works (1) | works (1) | works (1) | works (1) | `serial/hub-symm-F` |
| Delayed (Hubbard) | works (3) | works (3) | works (3) | works (3) | works (3) | `serial/sch-delayed-*` |
| Submatrix (Hubbard) | works (4) | works (4) | works (4) | works (4) | works (4) | `serial/sch-submatrix-N4` |
| Sequential_scheme = auto | works (1) | works (1) | works (1) | works (1) | works (1) | `serial/sch-auto` |
| Propose_S0 | works (1) | works (1) | works (1) | works (1) | works (1) | `serial/mv-propose-S0` |
| Langevin (Hubbard, ladder) | works (9) | works (9) | works (9) | works (9) | works (9) | `serial/lang-*, mv-langevin` |
| Stabilisation default | works (4) | works (4) | works (4) | works (1) | works (4) | `serial/hub-mz-4x4 (all serial runs)` |
| Ltau = 1 tau pass | works (6) | works (6) | works (6) | works (3) | works (6) | `serial/hub-mz-4x4, tV-std-tau, lang-mz-4x4-tau` |
| Ltau = 0 | works (1) | works (1) | works (1) | works (1) | works (1) | `serial/hub-ltau0` |
| Projector | works (2) | works (2) | works (2) | works (3) | works (3) | `serial/proj-hubbard, mod-plain-vanilla-proj` |
| MPI independent walkers (Hubbard) | works (1) | works (4) | works (4) | works (4) | works (4) | `MPI-np2/hub-*, sch-*` |
| PARALLEL_PARAMS | works (2) | works (2) | works (2) | works (2) | works (2) | `PP-np2/*` |
