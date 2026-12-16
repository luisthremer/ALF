# Inventory of the environment variables (ticket luisthremer/ALF#15, spec #2 story 47)

Every environment variable the program read on 2026-12-05 (`cm/dev/readability-integrate` 2b92018b), with its new home.
Targets (spec #2, "Settings split"): **P** parameters file (`&VAR_QMC`, what is simulated), **A** acceleration file
(how it is computed; GPU tuning switches enter as `experimental`, story 53), **D** debug namelist (debug build only,
ticket #17), **X** delete. Moves: #17 (debug namelist), #18 (the remaining switches into the acceleration file). After
the moves only `Libraries/accelerate/config/` reads the environment (CI check with #17/#18).

The classification follows the spec; the rows marked * were not in the spec's list and are classified here by its rule.

## Read at run time

| Variable | Read in | What it does | Target |
|---|---|---|---|
| `ALF_GPU_DISABLE` | `gpu_state_mod` | `1`: a GPU build runs the host path | A (choose the host backend) |
| `ALF_GPU_DEBUG` | `gpu_state_mod`, `alf_hipk_mod` | gate that allows the other `ALF_GPU_*` in a run | X (replaced by the debug build) |
| `ALF_GPU_SELFTEST` | `gpu_state_mod`, `gpu_wrap_mod`, `gpu_stab_mod`, `gpu_tau_mod` | device self-tests | D |
| `ALF_GPU_FAULT`, `ALF_GPU_FAULT_STAB`, `ALF_GPU_FAULT_TAU` | `gpu_*_mod` | fault injection (negative controls) | D |
| `ALF_GPU_NOUPDATE` | `gpu_update_mod` | host A/B switch: host update in a GPU run | D |
| `ALF_GPU_NOOBS` | `gpu_obs_mod` (own `get_environment_variable`) | host A/B switch: host observables in a GPU run | D |
| `ALF_GPU_TL`, `ALF_GPU_TR`, `ALF_GPU_VB` | `gpu_wrap_mod` | tile and block sizes of the device wraps | A, experimental |
| `ALF_GPU_HOPD` | `gpu_wrap_mod` | dense hopping product (worse precision, KNOWN_ISSUES G2) | A, experimental |
| `ALF_GPU_CGR_LU` | `gpu_state_mod`, `gpu_stab_mod` | device CGR phase source: `0` tracked, `1` LU, `2` both compared | `0`/`1`: A (one key shared with `ALF_CGR_LU`; LU experimental); `2`: D (phase cross-check) |
| `ALF_GPU_HOSTFT` | `gpu_obs_mod` | Fourier transform of the observables on the host | A |
| `ALF_GPU_VXB`, `ALF_GPU_VXB_M`, `ALF_GPU_VXB_NT`, `ALF_GPU_VXB_NAT` | `gpu_vxblock_mod` | vertex-block kernel: on/off, sites per block, threads, native kernel | A, experimental |
| `ALF_GPU_VXB_DBG` | `gpu_vxblock_mod` | vertex timing experiments (skip wraps, decision, accept) | D |
| `ALF_GPU_UPROF` | `gpu_uprof_mod` | update profiler | D |
| `ALF_LA_TEST_*` (prefix) * | `gpu_state_mod` (env reader) | only listed and refused as debug variables; no code acts on them (the test hook is the build macro `-DALF_LA_TEST_BADSTREAM`) | X |
| `ALFSH_ASYNCBLK`, `ALFSH_BLKFUSE`, `ALFSH_BLKPF` | `gpu_lowrank_mod` | SYCL block scheduling of the submatrix update (asynchronous path, fusion level, prefetch) | A |
| `ALFSH_OBSCORR` | `gpu_obs_mod` | SYCL correlation kernel | A |
| `ALFSB_COUNT` * | `linalg_sycl_blk.cpp` | prints the SYCL submission counters at exit | D (profiling) |
| `ALF_HIP_QR` | `linalg_hip_mod` | own HIP QR instead of hipSOLVER | A |
| `ALF_HIP_KERNELS` | `alf_hipk_mod` | `0`: OpenMP kernels instead of the HIP ones (wrong on gfortran-14 amdgcn, KNOWN_ISSUES R2) | D |
| `ALF_HIP_ASYNC` * | `alf_hip_kernels.hip.cpp` | `0`: synchronise after every HIP call (deferred synchronisation off) | A (a choice of implementation) |
| `ALF_CGR_LU` | `cgr1_mod` | host CGR phase source: `0` tracked, `1` LU, `2` both compared | `0`/`1`: A (shared key, see `ALF_GPU_CGR_LU`); `2`: D |
| `ALF_CGR_FAULT` | `cgr1_mod` | fault injection into the tracked phase | D |
| `ALF_UNSTABLE_THRESHOLD` | `control_mod` | abort threshold of the precision guard | P |
| `ALF_REPLAY` | `replay_mod` | record / replay the accept-reject decisions (seam S2) | D |
| `ALF_SHM_CHUNK_SIZE_GB` | `qmc_init_mod` | MPI shared-memory chunk size | A |
| `OMP_NUM_THREADS` * | `check_omp_num_threads_mod` | consistency check of the OpenMP runtime's own variable | stays an environment variable (it belongs to OpenMP, not to ALF); the read moves into `accelerate/config/` |

## The four switches the spec left open

| Name | What it is | Target |
|---|---|---|
| `ALF_GPU_NS` | read nowhere; only named in a comment of `gpu_state_mod` (an old switch) | X (the comment goes with #18) |
| `ALF_GPU_CC` | build variable of `configure.sh` and `Libraries/Modules/Makefile` (CUDA compute capability and version) | stays a build variable (grilling Q55) |
| `ALF_GPU_STAMP`, `ALF_GPU_STAMP_UPD` | `make` variables of `Prog/Makefile` (stamp file that rebuilds `Prog/` when `GPU=` changes), not environment variables of the program | no change (not settings) |

## Moved by ticket #17 (debug namelist, debug build only)

Target D, done: `ALF_REPLAY` -> `replay`, `ALF_GPU_SELFTEST` -> `gpu_selftest`, `ALF_GPU_FAULT`, `_STAB`, `_TAU` -> `gpu_fault`,
`gpu_fault_stab`, `gpu_fault_tau`, `ALF_GPU_NOUPDATE` / `_NOOBS` -> `gpu_noupdate` / `gpu_noobs`, `ALF_GPU_VXB_DBG` -> `gpu_vxb_dbg`,
`ALF_GPU_UPROF` -> `gpu_uprof`, `ALF_CGR_FAULT` -> `cgr_fault`, `ALF_HIP_KERNELS=0` -> `hip_omp_kernels`, the value `2` of `ALF_CGR_LU`
and `ALF_GPU_CGR_LU` -> `cgr_phase_check`. Setting one of these variables stops the run (`Debug_check_env`). Target X, done:
`ALF_GPU_DEBUG` (the debug build replaces it; the A-class tuning variables that are still read from the environment are now refused
by a production build instead of needing `ALF_GPU_DEBUG=1`; ticket #18 moves them). Left for #18: `ALFSB_COUNT` (D, profiling; read in
`linalg_sycl_blk.cpp`, C++ outside the Fortran config module), `ALF_LA_TEST_*` (X), the A and P rows.

## Moved by ticket #18 (acceleration file, parameters file, debug namelist)

Done for every row above. A rows are settings of the acceleration file (`gpu_disable`, `gpu_tl`, `gpu_tr`, `gpu_vb`, `gpu_hopd`,
`gpu_hostft`, `gpu_vxb`, `gpu_vxb_m`, `gpu_vxb_nt`, `gpu_vxb_nat`, `sycl_asyncblk`, `sycl_blkfuse`, `sycl_blkpf`, `sycl_obscorr`,
`hip_qr`, `hip_async`, `shm_chunk_gb`, slot `cgr_phase` for `ALF_CGR_LU` and `ALF_GPU_CGR_LU` 0/1); the tuning ones are experimental.
`ALF_UNSTABLE_THRESHOLD` -> `Unstable_threshold` (`&VAR_QMC`), `ALFSB_COUNT` -> `sycl_count` (debug namelist), `ALF_LA_TEST_*` and
`ALF_GPU_NS` deleted. The old names stop the run in every build. Only `Libraries/accelerate/config/` reads the environment
(`check_env_reads.py`); `OMP_NUM_THREADS` is read in `check_omp_num_threads_mod` as the one listed exception.

## Already moved (this ticket)

`Sequential_scheme` and `N_delay` (formerly `&VAR_QMC`) are in the acceleration file, without a compatibility layer.

Not listed: variables read only by `configure.sh` and the Makefiles to find compilers and libraries (`MKLROOT`,
`ROCM_PATH`, `ALF_AMD_ARCH`, `ALF_FC`, `ALF_FLAGS_*`, ...): they choose the build, not the run.
