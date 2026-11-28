# Profile on nividia (A30), 2026-11-28

Code: ALF-cmgpu-nvhpc26.11 (CUDA backend, `~/alf-gpu/bin`), not the OpenMP-offload code run on SuperMUC.
Data: `~/alf-gpu/runs/nsys_L56/` (nsys, L=56 beta=4, Ltau 0/1), `~/alf-gpu/runs/prof_cc/ncu_L24_b24`, `ncu_L56_b4` (ncu, 600 / 300 steady-state kernels).
ncu needed `NVreg_RestrictProfilingToAdminUsers=0` (set by the owner with sudo, then reboot).

## Findings
- L=56, nsys: about 82 % of GPU kernel time is `cutlass z884gemm` (FP64 tensor cores).
- Ltau=1: a 31 s GPU-idle gap every 85 s (about 36 % of wall time), absent at Ltau=0 -> host-side time-displaced measurement (inferred).
- ncu L=56 (sampled update phase): 88 % of the time in `z884gemm_32x16` kernels, about 3.2 TFlop/s, tensor pipe 46 % active, DRAM traffic negligible.
- ncu L=24 beta=24: `z884gemm_32x32` reaches about 5.6 TFlop/s (tensor pipe 91 % active); `32x16` kernels about 2.1 TFlop/s (38 %); non-GEMM kernels (QR, wrap, scale) about half of the kernel time.
- ncu locks the clocks to base by default, so its TFlop/s are below real rates. A cuBLAS zgemm micro-benchmark (no profiler) reaches 9.9 TFlop/s on the A30 (N=3136, K=512), so the real FP64 tensor peak is about 10 TFlop/s.

## Reading
Compute-bound, not memory-bound. Efficiency is limited by the skinny GEMM shapes (inner dimension N_delay=64, 32x16 tiles), which fits the measured N_delay optimum rising with L. FLOP count assumes 512 flop per DMMA instruction.
Caveats: sampled kernel windows, not whole sweeps; clocks under the 165 W cap not checked; Intel Max 1550 not profiled.

## Full sweep (nsys, L=56, beta=4, one 53.7 s sweep under the profiler)
GPU 96 % busy: GEMM 82 %, wrap 8 %, QR 3.7 %, measurement 2.2 %, LU/trsm/stab/low-rank/other about 4 %. 59k kernel launches cost 0.3 s of host time.

## Per-kernel occupancy and warps (ncu, L=24 beta=24, 400 kernels)
32x32 GEMM: 5.65 TFlop/s at base clock, tensor pipe 91 %; 32x16 GEMM: 1.9-2.7 TFlop/s, 33-53 %. geqr2_smem_domino 21 % of time at 5 % SM throughput (barrier stalls); wrap, corr, cgr_phase, prec: one block per SM, occupancy 6-37 %, long-scoreboard stalls. Warp efficiency low only in trsm 45 %, corr 66 %, wrap-left 74 %.
At L=56 the ncu windows caught only GEMM and low-rank kernels; wrap/QR/LU at L=56 were not sampled.

## Tested speed-up ideas (A30, no profiler, ~/alf-gpu/runs/prof_cc/{mb,nd,nc})
| Idea | Result |
|---|---|
| Pad leading dimension (zgemm micro-benchmark) | no gain: N=576, 1024, 3136 are already multiples of 64; odd ld costs about 10 % |
| Larger N_delay (cuBLAS alone: K=64 -> 256 gives +55 %, 6.1 -> 9.5 TFlop/s at N=3136) | real code does not gain: L=32 beta=32 64/128/256/512 -> 15.0/16.8/34/128 s per sweep; L=56 beta=4 64/128/256 -> 24.8/24.0/29.6 s |
| Several walkers per GPU, no MPS | 2 walkers 19.8 s vs 4.4 s alone at L=24 beta=24 (time slicing), unusable |
| Several walkers per GPU, MPS | L=24 beta=24: 4.40 / 5.7 / 8.6 s for 1 / 2 / 4 walkers = x1.0 / 1.54 / 2.05 throughput; L=32 beta=32: 15.0 / 21.2 / 37.7 s = x1.0 / 1.41 / 1.59 |
Same seeds in all processes, OMP_NUM_THREADS=1, 3-4 bins, median bin time. Needs code, not tested: fuse/batch the small kernels, GPU-side Ltau=1 measurement, GEMM shapes that keep the 32x32 tile.
The ideas are in manager_tools/IDEAS.md on fork Code-modularity (214e0d7e).
