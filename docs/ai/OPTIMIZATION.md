# Optimisation ideas for ALF on the GPU

This file is the register of milestone **M6 (speed)**. Milestone M5 is the architecture: one sweep for all models, walker
groups and two defaults per slot ([ADR 0018](../adr/0018-one-universal-sweep.md), state in
[#407](https://github.com/luisthremer/ALF/issues/407)). M6 starts from the slots that M5 fixes.

The one list of optimisation ideas, merged 2026-12-05 from:
[GRILL_NOTES.md](../archive/reports/readability/GRILL_NOTES.md) (GN),
[GPU_DESIGN_PRINCIPLES_RESEARCH.md](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md) (RES),
[CG_ALF_PLAN.md](phase2/CG_ALF_PLAN.md) (CG), [ROADMAP.md](phase2/ROADMAP.md) (RM), [LEVERAGES.md](LEVERAGES.md) (LEV),
[docs/archive/manager/IDEAS.md](../archive/manager/IDEAS.md) (IDEAS), [KNOWN_ISSUES.md](../KNOWN_ISSUES.md) (KI, performance items
only), and the owner's progress page (PAGE, <https://claude.ai/artifact/PmMk2VMb8iUzXtnEYUcHc3>; read through its
database, Kanban cards up to 2026-12-03; cards are cited by their key). From now on new optimisation ideas go here
(GN Q41).

**Three-level rule.** Each fix goes to the lowest level that solves it.
- **L3 Tuning:** choose variants and parameters. No code change.
- **L2 New variant:** a new kernel or implementation inside a slot. The algorithm stays the same.
- **L1 Algorithm research:** slot boundaries, stabilisation schemes, update schemes, batching, Nwrap control.

Status words: open, measured, done, rejected, parked (owner postponed). An idea that is measured but has an open next
step stays in its level. Closed ideas are in the last section, so nobody repeats them. "GPU/CPU node" is the throughput
of one GPU node over one CPU node.

**Method of M6** (project owner, 2026-12-25). Correctness comes before speed.
1. Profile first. Then remove the largest measured cost.
2. Make one change at a time. Each has a switch and a measurement before and after.
3. General improvements come before special fast paths, because every model can gain from them.
4. A fast path is chosen automatically from a property of the model and the size, and keeps a general route behind it.
5. Stop when every stage has a measured gap to its hardware limit and three further attempts in a row gain less than 2 %.
6. No model may become slower than today without the owner's agreement.

**Targets of M6.**
- Pinned Hubbard at L = 44, beta = 22, U = 5.25, dtau = 0.1: within 20 % of the standalone prototype on the same hardware,
  then beyond it. Compare the sweep time without ALF's extra measurements. The prototype reached 1,556 walker-sweeps/h on
  one MI210 with 16 walkers over 3 sweeps, 1,539 over 100 and 1,492 over 300, and 4,853 on one Max 1550 node with 128
  walkers (one run of 2 sweeps, about 4,750 by the slowest tile). For planning use 1,490 to 1,540 and about 4,750.
- The prototype pins one site in the first time slice only. ALF's `ham_h0` is a static field in every slice. Check whether
  ALF can represent the same case; if not, use the closest one and state the difference.
- Every other model: the gain against today's ALF, the speed against ALF's own CPU build on the same node, and the gap to
  the hardware limit.

---

## L3 Tuning (no code change)

**L3.1 Acceleration profile: one place for all tuning.** Every acceleration parameter, including the update variant
(standard/delayed/submatrix) and N_delay, goes into one optional F90 namelist; precedence parameters > profile > default;
a "GPU INFO" box in the info file lists each parameter and its source. Unknown name, set but unused by the chosen variant,
unused anywhere, or out of range: error at start-up. Status: built as the acceleration file (`Accel_file` in `&VAR_QMC`, ADR 0004; the box in the info file is the "GPU INFO"
box). What it does today is described in `docs/ai/codemap/accelerate.md`, not here.
Sources: [GN Q17, Q18, Q28, facts "where vendor and tuning live"](../archive/reports/readability/GRILL_NOTES.md).

**L3.2 Tuner `alf_tune` (strategy debatable later).** Owner 2026-12-05: conditional search space (categorical choice first,
then its own parameters; compare optimum against optimum); full search on small/medium sizes; scaling-law model per variant
(Extra-P style) for large sizes; memory computed, not learned (hard limit on walkers); short check of the top 3 at the target
size; ML (decision trees, GPTune-style transfer) only if the scaling laws fail. Results keyed by machine, backend, Ndim, N_FL,
scheme, code version. Tune end to end (time per sweep); the tuning order changes the result, so each variant is tuned to its
own optimum first. Status: open. Sources: [GN Q17, Q25, Q29](../archive/reports/readability/GRILL_NOTES.md),
[RES §3](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md#3-choosing-variants-and-tuning-parameters), PAGE PK-T9/T10.

**L3.3 Start-up auto-tune and untuned hardware.** Owner: a few trial sweeps at start-up, keep the fastest setting, bit-identical
or the switch says otherwise (ALFSH_QRNB/BLKFUSE/BLKPF/ASYNCBLK, ALF_GPU_TL/TR/VB, processes per tile, threads). Scan N_delay,
submatrix size, Nwrap and walkers per tile together (coordinate descent at L = 24, 40, 56). T10: only if the gain beats the
selection cost. T11: warn or fail when the device is not in the tuned table (design note). Status: open / parked.
Sources: [IDEAS 2026-11-27 (two lines)](../archive/manager/IDEAS.md),
[CG T10, T11](phase2/CG_ALF_PLAN.md#3a-tasks-from-the-owners-idea-inbox-docsaimanagerideasmd-formerly-alf-ops), PAGE T10, T11, PK-T11.

**L3.4 Nwrap per model and size.** H100 Hubbard: Nwrap 10 -> 20 gives -20 % per sweep; thermalised Precision Green max
4.0e-11 (L = 24), 5.2e-10 (L = 32); Nwrap 30 only 2x margin; Nwrap 40 breaks 1e-8 at L = 32. Max 1550 L = 28: Nwrap 20 +
N_delay 64 gives 21.4 s/sweep/chain against 29.2 (base); L = 40 usable Nwrap ~15-20. Status: measured; re-check at L >= 40 and
other models open. Sources: [LEV 4, 14](LEVERAGES.md), PAGE T1, SP-NW, [IDEAS 2026-12-01](../archive/manager/IDEAS.md).

**L3.5 N_delay / flush block size per machine.** E1 (H100 cuBLAS alone): rank-k flush at k = 32 runs at 10-17 TFLOP/s,
k = 128 doubles it. But the full CUDA build gains nothing (L = 32 beta = 32: N_delay 64/128/256/512 -> 15.0/16.8/34/128 s per
sweep). Max 1550: N_delay 64/128 alone no gain, 64 helps with Nwrap 20. Submatrix block size per machine is open too.
Status: measured, sources disagree; parked (PK-I7, PK-SUB). Sources: [CG I7, E1](phase2/CG_ALF_PLAN.md#7-results),
[IDEAS 2026-11-28, 2026-12-01](../archive/manager/IDEAS.md), [RM P2.2 (c)](phase2/ROADMAP.md), [LEV 14](LEVERAGES.md).

**L3.6 Update scheme per model: do not trust the defaults.** Owner: try every scheme, tune each to its own optimum, then
compare. The GPU `auto` rule (P2.6.2) picks submatrix or standard; P2.11 found GPU Kondo/tV running standard while the CPU ran
delayed. Status: open. Sources: [GN Q17](../archive/reports/readability/GRILL_NOTES.md), [RM P2.6.2](phase2/ROADMAP.md), PAGE P2.11.

**L3.7 Process layout and core pinning.** H100: 8 chains under MPS give 1.18 sweeps/s per GPU (~4x one chain); 2 walkers
without MPS are 4.5x slower. Max 1550 L = 28: 4 processes per tile (`ZEX_NUMBER_OF_CCS=4`) 2.95x over 1 process. Exclusive
pinning (`PINMODE=excl`) 1.35-1.73x, w4t3 best; open: L = 32/40, Hubbard, make excl the job-script default (owner OK).
Status: measured, partly open. Sources: [LEV 7, 15](LEVERAGES.md), [IDEAS 2026-11-28](../archive/manager/IDEAS.md), PAGE P2.21.

**L3.8 Stacks on the Max 1550.** One MPI rank per stack against implicit scaling, as a machine-profile entry. Implicit
scaling adds ~3 µs launch latency and needs ~262,144 work-items to fill both stacks [unverified snippet]. Status: open.
Sources: [RES P6, §4 Q7](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md).

**L3.9 Idle host time on the Max 1550.** L = 36-40: GPU utilisation 59-72 % but EU array active only 12-43 %. Try more host
threads, hyperthreads (224 logical cores), fewer syncs. Measured at L = 28: 6 threads = 3 threads, 1 thread 39.5 s/sweep.
Status: parked ("do not launch yet"). Sources: [IDEAS 2026-11-27, 2026-12-01](../archive/manager/IDEAS.md), PAGE PK-INT-i.

**L3.10 Ltau = 1 measurement budget.** An Ltau = 1 sweep costs ~3x Ltau = 0 (A30 L = 56). Measure time-displaced observables
only every n-th sweep (LT2, cost / n); fewer tau points via LOBS_ST/LOBS_EN (LT3); switch off unused tau observables, each
$O($N^2$)$ per slice (LT4). Status: open. Sources: PAGE LT2, LT3, LT4.

**L3.11 Mac BLAS.** OpenBLAS is 10-20 % faster than Accelerate on the M1 Pro (Hubbard 16x16: 2.9 vs 3.2 s/sweep); results
change at round-off; GitHub macOS runners have no OpenBLAS. Status: measured, postponed (T13). Sources:
[CG T13](phase2/CG_ALF_PLAN.md#3a-tasks-from-the-owners-idea-inbox-docsaimanagerideasmd-formerly-alf-ops), PAGE 7, T13.

**L3.12 Profiling and benchmark list (feeds every level).** Fixed benchmark list + tuning script with a correctness gate (T9);
compile-time timing flag (T8, parked after Timers_mod removal); profile H100, Max 1550, MI210 and rank the bottlenecks,
before/after table and a LEVERAGES row per fix (T2, T18); metric = efficiency per kernel class against the roofline (E0-E3).
Owner Q36: optimisation and profiling must not be forgotten. Status: open. Sources: [CG §1, §2, T2, T8, T9, T18](phase2/CG_ALF_PLAN.md),
[GN Q36](../archive/reports/readability/GRILL_NOTES.md), PAGE T2, SP-T2, SP-REP, PK-T8.

**L3.13 Walker group size and layout per backend.** One large group in one library call, or several groups side by side on
independent queues (streams). MI210, L = 44: 16 walkers in one group 1,421 walker-sweeps/h, 2 x 8 (streams x walkers) 1,556,
4 x 4 1,555, so 2 x 8 and 4 x 4 tie. A second stream hides about 3.6 s per sweep of work limited by latency. Max 1550: one
large group per tile is best, and a second stream hurts. At 16 walkers it takes 1.14 to 1.25 s per walker-sweep of 48 slices,
against 1.26 for 4 processes x 4, 1.29 for 2 x 8 on a split tile and 1.43 for two groups of 8 in one process; 22 walkers take
0.93. These Intel times are single runs, and a neighbour tile moves them by up to about 10 %.
Valid for: L = 44, equal-time measurements only, 2.7 GiB per walker (at most 18 walkers on an MI210, 22 on a tile).
Does not carry over: the numbers themselves. ALF's memory per walker, its measurements and smaller lattices shift the best
layout, so it is a setting per backend, matrix size and memory. Several groups at once need the group context of ADR 0018.
Status: open. Source: standalone prototype, measured on MI210 / Max 1550.

---

## L2 New variant (same algorithm, new kernel)

**L2.1 GPU-only QR on Intel.** oneMKL `?geqrf` is hybrid (partly host, synchronous). Measured at L = 28: `zgeqrf` is
host-assisted (`geqrf_wy_lookahead_hybrid`, 60 % of host cycles in MKL host kernels). Variant: GPU-only (batched) QR, e.g. a
port of the hand-written SYCL Householder QR of `stp/...-team-combined` (-team-sycqr). The grilling also proposed the QUEST pre-pivot
and a longer stab interval checked against docs/gpu-tolerance-rule.md. Status: open (host part confirmed). Sources:
[RES P3, §4 Q3](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md), [GN Q9](../archive/reports/readability/GRILL_NOTES.md),
[LEV 15](LEVERAGES.md), [IDEAS 2026-12-01](../archive/manager/IDEAS.md).

**L2.2 Device pivoted QR for STAB3/STABLOG and CGR2_2 (G5).** Remove the host QR copies ($32N^2$ per CGR, $128N^2$ per CGR2_2,
plus serial host $O($N^3$)$): device pre-pivoted QR with graded fallback, Householder QR with pivoting, or shifted CholeskyQR3.
Risk: precision on non-graded columns; 6-8 days. On H100 the remaining tau cost is the stab points (cuSOLVER QR, 298 ms at
L = 32). Status: open. Sources: PAGE G5, P2.10.

**L2.3 One stabilisation status buffer per stab point (G4).** Collect testscale, phase, precision and branch flags of
CGR/decompose/CGR2_2 in one device array: one D->H per flavour per stab point; CGR2_2 branch, NaN guard and pivot sort on
the device. 38-43 % of a Hubbard auto sweep is sync wait; expected 20-30 % of the sweep. Status: open. Sources: PAGE G4,
[CG E2](phase2/CG_ALF_PLAN.md#7-results) (168,490 stream syncs in 2 sweeps).

**L2.4 Launch once, replay: graphs and fused hopping wraps (G11).** A sweep repeats the same sequence Ltrot times: CUDA Graphs /
SYCL Graph / persistent kernels; fused hopping wrap per slice; `ALF_GPU_HOPD` default for small N. 57-71k API calls per
Hubbard sweep, est. 10-15 %. Caveats: oneMKL calls cannot be recorded in a SYCL graph; graphs pay only if reused many times;
KI QCF4: `ALF_GPU_HOPD=1` may not take effect. Status: closed in #113, not a bug (with Checkerboard F the dense product is the same
ZGEMM as the per-group path; with Checkerboard T `gpu_hopd` changes the bits). Sources: [CG I6](phase2/CG_ALF_PLAN.md),
[RES P6](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md), PAGE G11, PK-I6, [KI QCF4](../KNOWN_ISSUES.md).

**L2.5 Asynchronous slots: async/fused/prefetch as a general backend (P2.24).** Slots launch into one in-order queue per walker;
the host waits only at decisions (OpenMP/SYCL/oneMKL share it via `interop`; check whether Intel orders OpenMP target regions
on it). Today ALFSH_ASYNCBLK/BLKFUSE/BLKPF exist only in the Hubbard submatrix update; make them general (all schemes, stab,
tau pass, every model; Intel tricks on CUDA/AMD = T7). P2.24 absorbs G4 and G11. Ticket #35 moved the block path into the
SYCL backend as kernel-table entries `blk_setup/begin/end/drain/report` (`sycl_kernels_mod.F90`): provisional, moved as is,
with their old arguments; this item replaces them by a general interface (the program runs correctly with all `blk_*`
empty: the generic block path). Status: open. Sources:
[RES P7, §4 Q6](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md), [CG T7](phase2/CG_ALF_PLAN.md), PAGE P2.24, PK-T7.

**L2.6 Accept/reject on the device.** Saves one sync per vertex (~10-50 µs each, matters at small Ndim). Needs the RNG and a
replay on the device; both variants kept, switch in the debug namelist. Owner 2 Dec: device RNG by default + CPU-RNG switch
(G17, G19). The P2.13 vertex-block kernel already decides in every thread. Status: open, partly done. Sources:
[GN Q35](../archive/reports/readability/GRILL_NOTES.md), [RES §4 Q5](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md),
[LEV 21](LEVERAGES.md), PAGE P2.17, G17, G19.
Note 2026-12-25: under ADR 0018 the decision formula has one home. A device kernel uses that rule and keeps no copy of it. The
block form is L2.24.

**L2.7 Device residency: remaining host paths (P2.17).** Owner: "WE NEED TO SPEED UP THE CODE, but in a general way!"
Inventory of every host<->device transfer (running). [Correction 2026-12-25: no inventory is running. The list below predates the
walker groups. The review at `26493240` found three blocking host transfers per vertex and group in the group route; what runs where is
kept in the coverage table on #407.] Left: observables of Z2_Matter; projector tau pass (G16); Langevin/HMC/MALA with Ltau = 1 (G17); `gpu_supported` refusals (G8); Global_moves copy and
HMC/MALA host storage rebuild per sweep (T18). A host fallback costs ~10x, silently (E3). Done since 8488890f (`Predefined_Obs_Recon_mod.F90`): device observables for Plain_Vanilla and the `Calc_Fl` reconstruction (G15).
P2.20 profile (tag `archive/cm/dev/p2-20-vertex-speed`, `P2_20_REPORT.md`): Spin_Peierls L24 Ltau = 1 on the vertex-block kernel is 3.0-4.4x faster than before but still 0.45x of a CPU node; its sweep is ~59 % tau pass and ~25 % update, so the update alone caps it at ~0.6x. Open cards: G19b (kernel limits: rank up to 8, N up to 8, N_FL > 1; no stock model needs it today) and G19c (models with slice-coupled S0, Z2_Matter and LRC: the up-front proposal is invalid, needs S0 on the device or per-block host round trips). Status: open. Sources: PAGE P2.17,
G8, G15, G16, G17, [CG E3, T18](phase2/CG_ALF_PLAN.md).

**L2.8 Out-of-core UDV stack.** For large Ndim the stack (about $L_{trot}/N_{wrap} \times$ a few $N_{dim}^2$ complex) dominates memory. Keep it
in host memory and stream blocks to the GPU, overlapping the $O($N^2$)$ transfer with the $O($N^3$)$ QR; lets larger systems fit.
Stabilisation variant "stack on host". Status: open. Sources: [GN round 6](../archive/reports/readability/GRILL_NOTES.md),
[RM P2.9.7](phase2/ROADMAP.md).

**L2.9 Reduce memory per walker.** Audit what each walker stores on the device (G, UDV stack $N_{stm} \times 3 N^2$); recompute instead
of store; FP32 storage of the stack. Goal: L = 64+ with many chains. Count bytes at run time if cheap and print them in the info
file (GN Q33, settled). Status: open (PK-I9 parked). Sources: [CG I9](phase2/CG_ALF_PLAN.md),
[GN Q33](../archive/reports/readability/GRILL_NOTES.md), PAGE CG-I9, PK-I9.

**L2.10 Submatrix updates: make them work as hoped.** They turn local updates into GEMMs. GPU: P2.13 done (see last section).
CPU: submatrix for rank-2 vertices (Kondo 12x12: standard 4.5, delayed 2.7, submatrix 3.8 s): P2.14 is finished (tag `archive/backup/p2-14-cpu-submatrix-local-2026-12-04`, `P2_14_REPORT.md`): submatrix beats delayed by at most 1-2 % for Kondo/tV (no site repeats in a block). Owner decision still open: a timed `N_delay` default (-1, tag `archive/p214-cpu-base`; clean SNG2 gain Kondo -5 %, tV -12 % per sweep) or keep 0 (`lowrank_update_mod.F90`). Open:
rank > N_P_LIM, block size per machine, block state on the device (G10, low value alone). Status: open. Sources:
[GN round 6 point 6](../archive/reports/readability/GRILL_NOTES.md), [IDEAS 2026-12-01](../archive/manager/IDEAS.md),
[RM P2.2](phase2/ROADMAP.md), PAGE P2.14, PK-SUB, G10.

**L2.11 Mixed precision per slot.** FP32/TF32 between stabilisations, FP64 for stabilisation and measurements. E1: no gain for
GEMMs on the H100 (FP64 runs on tensor cores), only memory-bound kernels and memory size. R&D on the Max 1550: FP32 wraps
(`ALFRD_MIXED=1`). Must pass docs/gpu-tolerance-rule.md; not for stabilisation without a study. Status: parked (PK-I4), R&D running.
Sources: [CG I4, E1](phase2/CG_ALF_PLAN.md), [RES P8](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md), [IDEAS 2026-12-01](../archive/manager/IDEAS.md), PAGE PK-I4.

**L2.12 Real arithmetic and a numbers module.** Real hopping + real HS coupling allow real G: ~2-4x fewer FLOPs, half the memory
for every $N^3$ kernel; DGEMM is as fast per flop as ZGEMM from $N \sim 1000$. Kinds chosen at compile time (start from `precdef` and
Florian Goth's work). With Mz = .F. the HS vertex factors are complex: real only with Mz = .T. Status: parked (PK-I2, PK-I3).
Sources: [CG I2, I3, E1](phase2/CG_ALF_PLAN.md), [IDEAS 2026-12-01](../archive/manager/IDEAS.md), [RM P2.9.4](phase2/ROADMAP.md).

**L2.13 Measurements as batched GEMMs.** Equal-time observables as GEMMs over all sites, skip unused outputs (5-17 % of the time);
also batched time-displaced measurements; fuse or batch the obs kernels over walkers (untested). Status: parked (PK-I8).
Sources: [CG I8](phase2/CG_ALF_PLAN.md), [IDEAS 2026-11-28](../archive/manager/IDEAS.md), PAGE CG-I8, PK-I8.

**L2.14 Ltau = 1: pipelined tau pass on a snapshot (LT1).** Run the tau pass of sweep k on a snapshot (fields + UDV stack) while
sweep k+1 updates the live copy; valid because measurements never feed back. Cost: one extra UDV stack per rank (~3.3 GB at
L = 40, beta = 40). Gain only where GPU or host idles (small L). Status: open. Sources: PAGE LT1.

**L2.15 Dense pi-flux hopping exponential in the magnetic Bloch basis.** `ALFRD_HOPFFT=1`: $e^{-\Delta\tau T} = F^\dagger D F$. Max 1550:
per application L = 56 13.6 -> 2.1 ms; per sweep 1.15-1.3x; bitwise identical configurations. Status: measured, not merged
(Ltau = 1, MPI, walkers untested). Sources: [LEV 20](LEVERAGES.md).

**L2.16 OpenMP over columns in `Op_exp` (start-up).** A large dense non-diagonal operator (Jakob's pin) took ~13 min at every
start at L = 56; now ~20 s, bit-identical. Also upstream. Status: measured, on an R&D branch, not on the lines yet. Sources:
[LEV 18](LEVERAGES.md), [KI QCF2](../KNOWN_ISSUES.md).

**L2.17 Device observables with the one-slice pin.** Device `SpinZ_localtau` and the time-dependent Symm half step remove
188.5 s/sweep of host observables at L = 28. Status: measured, not merged. Sources: [LEV 17](LEVERAGES.md),
[IDEAS 2026-12-01](../archive/manager/IDEAS.md).

**L2.18 Shared 5.50 s per-bin floor (P2.22).** Kondo and tV Ltau = 0 at L = 24 both show exactly 5.50 s bin spacing: a shared
fixed cost (host side, per-bin sync, I/O, MPI?). Profile one bin and remove it. Level may change once the cause is known.
Status: open. Sources: PAGE P2.22.

**L2.19 GEMM shapes that keep the 32x32 tile.** A30 L = 56: tensor-core GEMM at 32x16 tiles gives 3.2 TFLOP/s, 32x32 would give
5.6. At L = 24 about half of kernel time is latency-bound small kernels (geqr2 21 %, occupancy 6 %). Status: open (untested).
Sources: [IDEAS 2026-11-28](../archive/manager/IDEAS.md).

**L2.20 CUDA start-up ~70 s slower than gpu-port at L = 32.** Not investigated. Status: open. Sources: PAGE SP-CUDA-s.

**L2.21 AMD launch cost.** OpenMP kernel launches cost 100-200 µs (k_site_wrap, k_upd_*): HIP kernels instead. Per-factor
hopping 4.9x slower at Ndim <= 800: extend the HIP group-product kernel (one path done, LEV 10). Status: parked (owner
30 Nov: no AMD HPC). Sources: PAGE SP-AMD-k, SP-AMD-h, [LEV 10](LEVERAGES.md).

**L2.22 Per-vendor extras.** S2 (CUDA), SYCL batched update. Status: parked ("after the three backends"). Sources: PAGE PK-VX.

**L2.23 No FMA in the precision-critical host arithmetic on NVIDIA.** On the A30 the device/host precision ratio
(sp12-precision) is 3.2-4.17 with nvfortran FMA contraction and 1.05 with `-Mnofma` (limit 2.0). Candidate: no FMA in the
ratio/accept and wrap arithmetic on NVIDIA; cost to be measured. Status: input for the speed phase. Sources: KNOWN_ISSUES G12.

Entries L2.24 to L2.29 and L3.13 were added on 2026-12-25 from a standalone prototype for the pinned Hubbard model. Unless an
entry says otherwise, its numbers are for L = 44 (n = 1936 sites), beta = 22, complex FP64 and 8 walkers on one MI210. "Alone"
means the technique added on its own to a baseline of 46.95 s per sweep of 8 walkers. All techniques together gave 23.58 s and,
after further tuning, 21.8 s. The gains are not additive and are not predictions for ALF, whose baseline is different.

**L2.24 Blocks of updates decided on the device.** One kernel holds the current Green function on the sites of a block, visits the
proposals in order, applies each accepted one to the block at once, and returns the factors for one matrix update. It is the
same Markov chain as the sequential update. A block of 64 takes about 0.14 ms on the MI210 whatever the number of walkers, and
0.20 to 0.23 ms on a Max 1550 tile. The block size depends on width and matrix size; only 32 and 64 were compared (older code):
L = 24 with 32 walkers 30.1 sweeps/s for 64 against 27.0 for 32; one walker 4.5 against 5.6; L = 16 with 8 walkers 74.5 against
89.5; L = 32 favours 64. So choose it from both.
Valid for: decision inputs that are known on the device before the block starts, one site per vertex, a field with four values,
one stored spin.
Does not carry over: several sites per vertex (the block needs the union of the sites and a small matrix per vertex), continuous
fields (factors per proposal instead of a table), several flavours or complex weights (one block per flavour and the phase in
the same decision). A bare action that is host code needs the decisions on the host, with two transfers per block. There is no
on/off measurement of the block alone. M5 builds the slot (ADR 0018); M6 tunes it. See also L2.6 and L2.10.
Status: open. Source: standalone prototype, measured on MI210 / Max 1550.

**L2.25 Grouped updates with a low-rank flush at the measured rank.** The Green function stays fixed over several blocks (panels).
Each panel first brings its own rows and columns up to date, only accepted columns are kept, and one product applies them all.
Alone 1.13x (41.46 s). Flushing with the measured rank instead of a fixed one gives another 0.6 to 1.4 %. Best setting: 8 panels
of 64 with a rank cap of 0.4 times the number of proposals. With 2 x 8 walkers, 6, 10 and 12 panels take 37.3 to 37.7 s against
36.8 s; a cap of 0.31 costs 18 % at 1 x 8. Reason: below rank 64 a flush costs one pass over the matrix whatever its rank, and
above 128 it is arithmetic.
Valid for: acceptance 1/3 and n = 1936. A walker above the cap is finished separately, so the cap never changes the result.
Does not carry over: the setting. The best group depends on acceptance times sites, and the measured rank costs one host round
trip per group. Compare L3.5 (`N_delay`), where larger blocks did not help ALF's own CUDA build.
Status: open. Source: standalone prototype, measured on MI210 / Max 1550.

**L2.26 Blocked QR with compact WY.** Factor in narrow panels, collect the reflectors as $I - V T V^\dagger$ and apply them by matrix
products, both for the trailing update and to form Q. Forming Q this way made the sweep 1.135x faster (53.04 to 46.72 s; reported
7.7x for the isolated kernel, best width 128). The blocked factorisation alone gave another 1.15x (40.73 s). Panels have 8
columns, 16 for n <= 1024.
Valid for: large n. The columns are sorted once by scaled norm and the scales are kept apart; this is not true column pivoting.
Does not carry over: small matrices (at n = 37 the blocked form of Q is 3 to 4 times slower), and STAB3 and LOG builds, whose
pivoted QR is a different step. This is where the gain for ALF's equal-time Green function must come from. See also L2.1, L2.2.
Status: open. Source: standalone prototype, measured on MI210 / Max 1550.

**L2.27 QR solve in place of an LU solve.** Factor, apply $Q^\dagger$ to the right-hand side in the same loop, then one triangular solve.
MI210: alone 1.04x (44.95 s), on the merged solver 23.4 to 22.4 s, although it needs more arithmetic, because the pivoted LU
launches very many small kernels. The deviation of the Green function was about half. Max 1550: no gain at 8 walkers, about 2 to
12 % at 16.
Does not carry over: ALF's equal-time Green function. It already solves by QR in the default, STAB3 and LOG builds
(`cgr1_mod.F90`). The gain applies to the time-displaced inverse, the projector and STAB1/2 only. The default CPU results must
stay bitwise identical, so the CPU default keeps its LU where it has one.
Status: open. Source: standalone prototype, measured on MI210 / Max 1550.

**L2.28 Fewer waits and transfers.** The prototype decides a block without a host round trip, reads the largest pending rank once per
group of panels and submits up to 4 slices ahead, with no barrier between walker groups. It allocates nothing in the loop, because
the library workspace is sized before the start. ALF today makes three blocking host transfers per vertex and group in the group
route, and no device region runs without a wait (`26493240`).
Valid for: groups that own their state and scratch, and results that the host reads only after their producer has finished.
Does not carry over: a gain in percent, because the prototype never had ALF's transfer pattern. Models whose bare action or
flavour reconstruction is host code keep two transfers per block. See also L2.3, L2.5 and L1.5.
Status: open. Source: standalone prototype, measured on MI210 / Max 1550.

**L2.29 Separable (Kronecker) hopping.** If the hopping is a sum of a part along x and a part along y, its exponential is three passes
of dense L x L products instead of one n x n product. It is exact, not an extra Trotter step (2.2e-16 against the series). MI210:
alone 1.33x (35.40 s), the largest single gain. Max 1550: hand-written line kernels lose to the plain dense product (2.37 against
1.89 s) unless tuned; as library products the hopping wins (1.53 against 1.99 s at 8 walkers). With 16 work-items per hardware
thread the line kernels win again (1.11 against 1.21 s at 16 walkers).
Valid for: a separable, translation-invariant hopping that is the same in every slice. The route is chosen automatically from that
property and the size; a dense or checkerboard route stays behind it for disorder, twists per site and general graphs.
Does not carry over: small lattices. The whole fast path, not the hopping alone, breaks even near L = 16 (0.99x at L = 16, 1.11x
at 24, 1.43x at 32, 2.08x at 44, 8 walkers) and was slower at L = 8. The gain of the hopping by size was not measured on the MI210.
See also L2.15.
Status: open. Source: standalone prototype, measured on MI210 / Max 1550.

**Do not repeat without a new reason.** Tried in the prototype, at L = 44 unless stated:
- A deliberate phase offset between streams: 0.1 to 1.9 % slower. Streams in phase already overlap.
- One stream per walker, or a deeper queue of slices: slower (1,176 against 1,200 walker-sweeps/h), and no change.
- Groups of 4, 16 or 31 panels: 3.1, 2.5 and 10.9 % slower than 8.
- Own kernels for the panel update on accepted sites only: 24.67 against 23.58 s.
- One barrier per decision step in the block kernel: no gain.
- Hopping kernels that load ahead, and a host thread that draws numbers ahead: 0.3 and 0.2 %.
- Hopping in five passes over 44 x 44 tiles: 5 % slower.
- A triangular product for R V: the gain is eaten by an extra copy.
- Half storage of the Green function by its parity identity: hopping 2.16x slower, flush only 1.07x.
- Max 1550: 16-column QR panels, oneMKL panels, several processes per tile: all slower (but see L3.7 for ALF's own build).
- Max 1550: FP64 on the matrix engines: 6.7 against 13.5 TFLOP/s.
- Stack paging to the host, a changed power cap, HIP graphs: ruled out by an estimate, not run. L2.8 stays open for systems that
  do not fit into device memory.
- Tracing with rocprofv3 to find idle time: the readback of the rank stalls under the tracer.

**Caution: a rocBLAS triangular solve returns wrong results.** `ctrsm` and `ztrsm` with side left, conjugate transpose and a non-unit
diagonal return success, but the diagonal is not conjugated. This was seen on an MI210 with rocBLAS 5.5.0 (ROCm 7.14 pre-release)
for many orders from 33 to 384; other versions were not tested. It showed up only as a larger deviation of the Green function.
Workaround: form T by the plain solve and apply $T^\dagger$ as a product. Call sites in ALF at `26493240`: the time-displaced solves in
`gpu_tau_mod.F90` (lines 605 and 864), and the block reflector in `gpu_stab_group_mod.F90` (line 330), which a future HIP batch
variant would hit. At line 605 the diagonal is real, so no harm is expected there. Test the call at start-up before relying on it.

---

## L1 Algorithm research

**L1.1 Batching beyond W1 (goal W2).** Settled: the goal is B2 = same model and size, different couplings per walker
(Op_V/Op_T/fields per walker, reached through the walker); first implementation B1. Different sizes or models run as separate
PARALLEL_PARAMS MPI groups, each with its own acceleration profile and batch size (e.g. L = 32 x4 walkers + L = 76 x1). B3
dropped. N_walkers = 1 switches batching off. [Correction 2026-12-25: this no longer holds. One walker is a group of one and takes
the same route; width one is handled specially only inside a slot (ADR 0018).] Batch dimension options: flavours, vertex blocks, walkers; decide before the main
loop is frozen. Status: open. Sources: [GN Q34 (rounds 6-8)](../archive/reports/readability/GRILL_NOTES.md),
[RES P5, §4 Q4](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md).

**L1.13 Tempering inside a walker group.** Replicas with different couplings could share one walker group (W2), so the exchange happens inside the process instead of over MPI (owner, 2026-12-05). Exchange must be its own algorithm step. If the temperature differs, $L_{trot}$ differs: owner requirement: walkers with fewer time slices must never wait for walkers with more (otherwise the group runs at the speed of its longest walker and the short ones idle). Options: group only walkers with equal $L_{trot}$, or let each walker advance through its own slices asynchronously and synchronise only at the exchange. Status: open. Sources: [GN Q50](../archive/reports/readability/GRILL_NOTES.md).

**L1.2 Walker batching: evidence and state.** Walker finished (T12 B0+B1) but serial: 0.35 vs MPS 1.66 sweeps/s. [Correction
2026-12-25: groups of walkers now run together on the device, but only for plain sequential sweeps with the standard update and
one-site vertices, in serial builds at finite temperature. On the CPU most steps still loop over the walkers.] E1: batched
ZGEMM N = 576 44.5 -> 58 TFLOP/s. P2.16 tV prototype: yes, but only with 16-32 walkers per tile (Max 1550 5.8/4.6/2.8/1.7x at
L = 16/24/32/40; A30 10/6/3.5/2.2x; large L limited by flush GEMM traffic). Intel Hubbard L = 28: batching can touch <= ~15 %
(QR host-assisted). Next: G18b (into the ALF sweep), Langevin/HMC/MALA and tempering per walker. [Correction 2026-12-25:
the next step is M5: every slot takes a group of any width, for every update and model (ADR 0018, #407). Then L2.24 and L3.13.] Status: open (prototype
measured). Note: PAGE's "B2/B3" (stream per walker / batched wraps) is not FI's B2/B3. Sources: [CG I1, T12, E1](phase2/CG_ALF_PLAN.md),
[LEV 15](LEVERAGES.md), PAGE T12, P2.16, G18b, SP-T12-B2/B3, SP-T12-f, PK-P2.9.10, [RM P2.9.6](phase2/ROADMAP.md).

**L1.3 Throughput after warm-up.** Split a thermalised chain into many independent chains (needs walker batching); check
autocorrelation. Related: a public store of thermalised start configurations per model and L (talk with Fakher first).
Status: open / parked (PK-I10). Sources: [CG I10](phase2/CG_ALF_PLAN.md), [IDEAS 2026-11-27](../archive/manager/IDEAS.md), PAGE CG-I10, PK-I10.

**L1.4 Slot boundaries and fusion across slots.** Settled: slot = one algorithmic step (library for $O($N^3$)$, fused kernels for
$O($N^2$)$ glue). If fusing two slots pays off, the slot boundary was wrong: merge them into a coarser slot. Slot boundaries are a
measured result and get revisited. [Note 2026-12-25: M5 fixes the set of slots (ADR 0018); a later change needs a measurement.] Open: how do we know what is best? Status: open. Sources: [GN Q32](../archive/reports/readability/GRILL_NOTES.md), [RES P4, §4 Q1](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md).

**L1.5 Residency contract and bytes per sweep.** One owner of device memory; each variant declares its host copies; a CI check
that fails when bytes moved per sweep grow; run Intel tests with `OMP_TARGET_OFFLOAD=MANDATORY` (a missing `dispatch` drops
silently to the CPU). Status: open (design). Sources: [RES P1, P2, P9, §4 Q2](../archive/reports/readability/GPU_DESIGN_PRINCIPLES_RESEARCH.md),
[GN Q33](../archive/reports/readability/GRILL_NOTES.md).

**L1.6 Revisit the stabilisation scheme.** Owner: Householder QR vs CholeskyQR2 / CholeskyQR3 / others, one sub-folder per scheme
under `stabilisation/`. QR panels are 39 % of H100 kernel time (E2); stabilisation 25-55 % of CPU time. T1 survey: best GPU
candidates are pre-pivoted unpivoted QR, CholeskyQR2 after scale separation, adaptive Nwrap on top; also TSQR/CAQR; SVD too
costly. Status: open. Sources: [GN Q31](../archive/reports/readability/GRILL_NOTES.md),
[CG T1, E2](phase2/CG_ALF_PLAN.md#t1--stabilisation-literature-survey-2026-11-26-desk-survey-nothing-measured-yet), [RM P2.9.5](phase2/ROADMAP.md).

**L1.7 CholeskyQR2 / shifted CholeskyQR3.** Owner: "Work on the Cholesky again! We probably have to increase n_wrap."
H100 (T1): decompose -16 % (L = 24) / -26 % (L = 32) at the same Precision Green, but only 1-3 % of a sweep. Must come after scale
separation (it squares the condition number). R&D on the Max 1550: CholeskyQR2 (`ALFRD_CHOLQR=1`) and shifted CholeskyQR3 with an
own device Cholesky (oneMKL potrf is host-assisted). Status: measured, parked (PK-I11); R&D running. Sources:
[CG I11](phase2/CG_ALF_PLAN.md), [LEV 5](LEVERAGES.md), [IDEAS 2026-11-26, 2026-12-01](../archive/manager/IDEAS.md), [KI QCF3](../KNOWN_ISSUES.md), PAGE T1, PK-I11.

**L1.8 Randomized column-pivoted QR (RandLAPACK).** Pivots from a small random sketch, then an unpivoted blocked QR: QRCP quality at
about plain QR cost; may remove the G7 sensitivity. First a library check (license, interface, GPU; benchmarks arXiv:2507.00976),
then a CPU prototype vs ZGEQP3 and QR_PREPIVOT v1-v3. Must keep the Householder reflectors (det(U) tracking, S1) and not depend
on the RNG. Status: parked (PK-I14). Sources: [CG I14](phase2/CG_ALF_PLAN.md), [IDEAS 2026-11-27](../archive/manager/IDEAS.md), PAGE CG-I14, PK-I14.

**L1.9 Automatic Nwrap ("thermostat").** VAR_QMC gets a target Green precision; Nwrap adapts until it is met; Precision Green stays a
check; the info file shows the Nwrap reached per bin. The stack must not assume a fixed Nwrap; Nwrap may change at run time only if
that does not slow the code (Q42). R&D controller (two-point, hysteresis, `Nwrap_adapt`, off by default): L = 28 -15 % (defaults),
-29 % (relaxed, 3 hard events recovered); L = 40 61.8 vs 77.6 s. Status: measured, not merged (thresholds: owner; long thermalised
run open). Sources: [GN round 6, Q42](../archive/reports/readability/GRILL_NOTES.md), [CG I5](phase2/CG_ALF_PLAN.md),
[LEV 16](LEVERAGES.md), [IDEAS 2026-12-01](../archive/manager/IDEAS.md), PAGE CG-I5, PK-I5.

**L1.10 Time-first sweep.** Owner: run the local updates through imaginary time first; moving between slices is then a wrap, i.e.
GEMM work, which may suit the GPU (not the CPU). Prototype: FLOPs and time per sweep against space-first; compare autocorrelation
times. Status: parked (prototype needed). Sources: [CG I12](phase2/CG_ALF_PLAN.md), [IDEAS 2026-11-26](../archive/manager/IDEAS.md), PAGE PK-I12.

**L1.11 Optimised random path in space-time.** Visit (site, time) vertices in a random or optimised order; stabilisation points still
in order. Decided by autocorrelation time per wall-clock second. Status: parked. Sources: [CG I13](phase2/CG_ALF_PLAN.md),
[IDEAS 2026-11-26](../archive/manager/IDEAS.md), PAGE PK-I13.

**L1.12 Particle-hole map: attractive U, real fields, one flavour.** Maps Jakob's repulsive pi-flux Hubbard with pin exactly onto the
attractive model (N_FL = 1, N_SUN = 2, real HS coupling): ~2x (one flavour) times up to ~4x (real arithmetic), "up to ~8x". Owner rule:
no ALF-wide real conversion; production path only, other features refused at start-up; kinds chosen at compile time (`-DALF_REAL`).
Risks: Mz = .T.-type decoupling (judge by error per GPU second), maybe smaller Nwrap. Status: open (R&D branch). Sources:
[IDEAS 2026-12-01](../archive/manager/IDEAS.md).

---

## Done / measured already

- **Delayed and submatrix updates, native, `auto` picks the faster** (P2.2): CPU Mac, Hubbard 16x16 12.6 -> 9.8 s (1.3x), Kondo
  12x12 4.5 -> 2.7 s (1.7x). Done. [LEV 2](LEVERAGES.md), [RM P2.2](phase2/ROADMAP.md).
- **Determinant phase without LU (S1)**: H100 L = 32 -12.6 %; CPU 1-5 %; Max 1550 L = 24 -5 %; tracked = LU within 8.1e-15 on 62 cases.
  Done. [LEV 3](LEVERAGES.md), [CG E4](phase2/CG_ALF_PLAN.md#7-results), PAGE T5.
- **Fast `Op_V_is_symmetric`** (T3): hours at large N -> < 1 s. Done. [LEV 1](LEVERAGES.md), [KI P1](../KNOWN_ISSUES.md).
- **`Lowrank_cross_slice`** (T6): sound, but not faster on the CPU (on/off 1.015 at L = 16); not ported to the GPU. Rejected.
  [CG T6](phase2/CG_ALF_PLAN.md#7-results), PAGE DR-T6.
- **QR_PREPIVOT v2/v3 on the CPU**: study flags only, no speed gain. Done. [RM CPU queue 6](phase2/ROADMAP.md), PAGE 6.
- **Device observables with h0 /= 0**: Max 1550 L = 24 40.7 -> 20.2 s/sweep. Done. [LEV 8](LEVERAGES.md); E3 lesson: a host
  fallback costs ~10x silently ([CG E3](phase2/CG_ALF_PLAN.md#7-results)).
- **Fourier phase table + OpenMP in `Print_bin_Latt`**: 4x; A30 L = 56 `Pr_obs` 31 -> 2.41 s per bin. Done. [LEV 12](LEVERAGES.md).
  Overlapped `Pr_obs` in a host thread and opt-in ZGEMM for `Pr_obs`: dropped (2.4 s/bin, <= 4 %). PAGE DR-PRO1, DR-PRO2.
- **Device Fourier transform of tau observables** (P2.10): H100 L = 32 Ltau = 1 1.589 -> 1.442 s/sweep. Done. [LEV 13](LEVERAGES.md), PAGE P2.10.
- **Kondo/tV vertex update on the device, true rank-k delayed update** (P2.11): Kondo GPU/CPU node L = 24 0.42 -> 2.58. Done.
  [LEV 19](LEVERAGES.md), PAGE P2.11.
- **Native CUDA/SYCL vertex-block kernel** (P2.13): `k_vertices` 3.0-3.4x (A30), 2.5x (Max 1550); Kondo L = 24 2.57 -> 3.20. The OpenMP
  rewrite was slower and reverted; items 2-3 dropped. Done. [LEV 21](LEVERAGES.md), PAGE P2.13. Note 2026-12-25: the kernel holds
  its own copy of the acceptance decision, which M5 replaces by the shared rule (ADR 0018).
- **Device observables + tau pass for all models** (P2.18): Max L = 24 GPU/CPU node Kondo Ltau1 0.54 -> 4.18, tV Ltau1 0.39 -> 1.22,
  tV Ltau0 0.54 -> 0.89, Spin_Peierls 0.096 -> 0.15. In review (covers P2.11-F1, Kondo tau on the device). PAGE P2.18, P2.11-F1.
- **Spin_Peierls vertex-block gating** (G19a, `S0_slice_local`): 3.0x (L = 24), 4.4x (L = 16). Done. tV scatter change (G18a): -2..-4 %,
  reverted. tV Ltau0 GPU/CPU node now 0.30/0.90/2.78/3.65 at L = 16/24/32/40. PAGE G19, G18.
- **AMD backend and HIP kernels**: MI210 up to 4.1x (group product), 2.5-4.5x (P2.6 operators). Merged (row 9) / in review (rows 10-11). [LEV 9-11](LEVERAGES.md).
- **Intel batched switches** (`ALFSH_OBSCORR/BLKFUSE/BLKPF`): Max 1550 L = 24 4.55 -> 3.75 s/sweep; on by default. Done.
  [LEV 6](LEVERAGES.md), [IDEAS 2026-12-01](../archive/manager/IDEAS.md).
- **Padding the leading dimension** (CUDA): no gain; odd ld costs 10 %. Measured. [IDEAS 2026-11-28](../archive/manager/IDEAS.md).
- **Mixed submatrix/delayed block**: gain <= a few %, numerically delicate. Parked. [RM P2.2](phase2/ROADMAP.md), PAGE PK-MSD.
- **Metal backend for Apple GPUs**: dropped (no FP64). PAGE DR-MTL.
- **Local update through the slot `local_update`** (ticket #22, one shared Upgrade2, variants via procedure pointers):
  instructions retired, Start (Hubbard 6x6, NSweep 40, NBin 5, noMPI, 1 thread, median of 5): standard 0.992x, delayed
  (N_delay 4) 1.0165x of the integration tip (cycles 0.987x / 1.017x). The delayed cost is the per-vertex indirection
  (`Lowrank_*_slot` wrappers, eligibility test per call); accepted up to +2 % by the steering session 2026-12-05. Next step if
  wanted: one eligibility test per vertex instead of one per operation. Measured.
- **Timing rule**: never time text-output builds (per-bin text output costs minutes on GPFS); use HDF5. Measured.
  [IDEAS 2026-12-01](../archive/manager/IDEAS.md).
