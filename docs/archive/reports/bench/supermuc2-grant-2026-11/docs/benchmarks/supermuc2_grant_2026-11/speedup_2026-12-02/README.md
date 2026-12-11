> Archived copy (#200, 2026-12-11) of docs/benchmarks/supermuc2_grant_2026-11/speedup_2026-12-02/README.md from tag archive/bench/supermuc2-grant-2026-11, commit 1bad1dddb54f68186b96ef59c92d3b51b26cd882, commit date 2026-12-02. Read-only record; the code it describes is not in the tip unless stated.

# Kondo and t-V on a SuperMUC-NG Phase 2 GPU node with the sped-up code (2026-12-02)

Build: GPU line `Code-modularity-GPU` commit **ede8f1fa** (includes P2.11 device vertex blocks with delayed rank-k update and P2.13 native vertex-block kernel; the run log prints "GPU vertex blocks (P2.11): ACTIVE"). Built on the cluster with `build_intel.sh pp` (IntelLLVM PP GPU=intel HDF5), job 569779.
Harness, models and parameters as in `docs/benchmarks/sng2` of the GPU line (`jobs/`: `run_set.sh`, `mk.py`, `analyse.py`): Kondo = Bilayer_square, t-V = Square N_SUN=1, beta=4, Dtau=0.1, Nwrap=10, N_delay=64, Sequential_scheme=auto. Layout 4 walkers per tile, 3 host threads (32 walkers per node), NBin = 8 (t-V L=40 Ltau=1: 6). Jobs 569787-569791 (test partition, one node each), `results_gpu_ede8f1fa.csv`.
CPU node values and the earlier GPU build 9ed9918c are the measured values of 2026-12-01 (`cpu_reference_sng2_results.csv`, CPU code not changed).
Speedup = GPU node sweeps/h divided by CPU node sweeps/h; below 1 the GPU node is slower.

## Results (single runs, about 5 %)

| Model | Ltau | L | CPU node [sweeps/h] | old GPU 9ed9918c [sweeps/h] | new GPU ede8f1fa [sweeps/h] | speedup old | speedup new | new/old |
|---|---|---|---|---|---|---|---|---|
| Kondo | 0 | 12 | 270924 | 14938 | 102218 | 0.06 | 0.38 | 6.8 |
| Kondo | 0 | 16 | 42182 | 6526 | 42811 | 0.15 | 1.01 | 6.6 |
| Kondo | 0 | 20 | 13002 | 3617 | 23693 | 0.28 | 1.82 | 6.6 |
| Kondo | 0 | 24 | 4020 | 1673 | 12891 | 0.42 | 3.21 | 7.7 |
| Kondo | 0 | 28 | 1826 | 1018 | 7245 | 0.56 | 3.97 | 7.1 |
| Kondo | 1 | 12 | 135344 | 11401 | 32970 | 0.08 | 0.24 | 2.9 |
| Kondo | 1 | 16 | 19399 | 3903 | 7614 | 0.20 | 0.39 | 2.0 |
| Kondo | 1 | 20 | 5432 | 1745 | 2860 | 0.32 | 0.53 | 1.6 |
| Kondo | 1 | 24 | 1692 | 627 | 922 | 0.37 | 0.54 | 1.5 |
| Kondo | 1 | 28 | 738 | 310 | not measured | 0.42 | - | - |
| t-V | 0 | 16 | 126097 | 3242 | 29874 | 0.03 | 0.24 | 9.2 |
| t-V | 0 | 24 | 17302 | 1385 | 9337 | 0.08 | 0.54 | 6.7 |
| t-V | 0 | 32 | 2575 | 690 | 2086 | 0.27 | 0.81 | 3.0 |
| t-V | 0 | 40 | 926 | 392 | 1092 | 0.42 | 1.18 | 2.8 |
| t-V | 1 | 16 | 77794 | 2885 | 15654 | 0.04 | 0.20 | 5.4 |
| t-V | 1 | 24 | 9804 | 1166 | 3883 | 0.12 | 0.40 | 3.3 |
| t-V | 1 | 32 | 1365 | 380 | 580 | 0.28 | 0.42 | 1.5 |
| t-V | 1 | 40 | 498 | not measured | 258 | - | 0.52 | - |

## Reading
- Kondo, Ltau=0: the GPU node is now faster than the CPU node from L=16 (1.0x) to L=28 (4.0x); before 0.06-0.56x. Gain over the earlier build 6.6-7.7x.
- t-V, Ltau=0: 0.24x (L=16) to 1.18x (L=40), before 0.03-0.42x (gain 2.8-9.2x). The crossover is near L=36.
- Ltau=1 gains much less (Kondo 1.5-2.9x, t-V 1.5-5.4x over the earlier build): the time-displaced pass still costs 14x (Kondo L=24) and 3.5x (t-V L=24) an equal-time sweep on the GPU node, so the GPU node stays slower than the CPU node for Ltau=1 (0.24-0.54x Kondo, 0.20-0.52x t-V).
- Not measured: Kondo Ltau=1 at L=28 (the job hit its 58 min limit, no result); CPU runs for Kondo at L>=32 and t-V Ltau=1 GPU at L=40 in the old build.
- t-V L=40 Ltau=1 has 5 timed sweeps instead of 7.

## Incident
The first build submission passed `SRC`/`BLD` through the environment, but `build_intel.sh` has `#SBATCH --export=NONE`, so the job ran with its default paths and rebuilt `ANTRAG_2026-11-27/build_pp` (ALF GPU 410c7b04, the binary of the grant benchmarks) from `src_410c7b04` with the same script. Same commit and flags, but the binary changed (md5 d1469afd... -> c714d608...); the original binary is gone. Grant numbers were measured with the original binary. The build used for this report is in `SPEEDUP_2026-12-02/build_pp` (job 569779, `sbatch --export=ALL,SRC=...,BLD=...`).

## Ltau=1 of the Hubbard grant set with the old builds (2026-11-29, beta=4)
Same grant builds as the Ltau=0 series (naive Fourier transform in Pr_obs, tau observables on the host: "observables on the host, interim"), one node each, best layout of the Ltau=0 series, time per sweep from the bin write times (NBin 3-4):

| code | layout | L=16 s/sweep | L=24 | L=32 | node sweeps/h L=16 | L=24 | L=32 | speedup over CPU node L=16 | L=24 | L=32 |
|---|---|---|---|---|---|---|---|---|---|---|
| ALF CPU 410c7b04 | 112x1 | 5.8 | 54.9 | 410.3 | 69517 | 7344 | 983 | 1.0 | 1.0 | 1.0 |
| ALF GPU 410c7b04 | 4/tile, 2 thr (L16, L24), 3 thr (L32) | 2.29 | 8.9 | 22.5 | 50306 | 12944 | 5120 | 0.7 | 1.8 | 5.2 |
| ALF GPU Intel-opt. d1060305 | 4/tile, 1 thr (L16), 3 thr (L24, L32) | 0.57 | 2.76 | 14.4 | 202105 | 41739 | 8000 | 2.9 | 5.7 | 8.1 |
Jobs 567827-567836 (account pn93la, test; CPU L=32 in general), directory `ANTRAG_2026-11-27/runs_ltau1`. Parameters: `node_throughput/make_params.py` with `LTAU=1`. Two-three timed sweeps per run.
