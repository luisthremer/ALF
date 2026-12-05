# Accelerate interface (ticket #19, branch cm/dev/readability-19) - notes for the slot tickets #20-#28

## What exists
- `Libraries/accelerate/accelerate_mod.F90`: the interface module. `Accel_init()` = dispatcher (idempotent; called first in
  `Setup_accel`), `Accel_backend()` = 'host' | 'cuda' | 'sycl_onemkl' | 'hip'. Slots of algorithm steps go here (#20 on).
- One backend per build: `backends/<tech>/accel_backend_<tech>_mod.F90`, all define module `accel_backend_mod`
  (`Backend_install`, `BACKEND_NAME`); `Libraries/Modules/Makefile` picks one via `ACCEL_BACKEND` (none/host -> host).
  No `#if` in the dispatcher.
- `linalg_mod` is vendor-free: `la_device_t` (components gemm, gemm_cr, trsm, getrf, getri, geqrf, unmqr, qrpp, sync,
  finalize; abstract interfaces `la_dev_<name>_if`), `la_set_device(t)`. A la_* asks its device variant first (.true. =
  done on the device), else the unchanged host call. `la_not_finite`, `la_qrpp_order` are public (CUDA qrpp uses them).
- C interfaces moved out of Prog/gpu: `backends/sycl_onemkl/alfsb_mod.F90` (alfsb_*), `backends/shared/alf_vxb_mod.F90`.
- Analysis links with `ALF_LIB_ANA` (configure.sh): no GPU SDK. GPU=intel: `-qmkl` + offload flags would pull all
  libmkl_sycl_*, so ANA takes mkl_intel_lp64/intel_thread/core explicitly. Checked with ldd on A30, SuperMUC, MI210.
- CI check `check_library_layers.py`: rule 4, no ALF_GPU/ALF_LA_* switch in linalg/; ALLOW set is empty.

## Pitfalls
- nvfortran 26.11: a derived-type component named like an `external` routine of the module (zgemm) -> NVFORTRAN-S-0038
  "Symbol zgemm has not been explicitly declared". Hence the component names without `z`.
- gfortran 16: a function reference through a procedure-pointer COMPONENT with an assumed-size actual argument is rejected
  ("upper bound in the last dimension must appear"). linalg_mod copies the table into module-level procedure pointers.
- Any program that calls la_* on device data without `Setup_accel` must call `Accel_init()` itself (GPU tests 55, 56, 57
  do); otherwise the host BLAS runs on stale host copies.
- Device byte-identity before/after: run the replay harness with both builds on the same machine and compare every file of
  warm/record/replay/null (script `device_cmp.py` in scratchpad t19; copies on SuperMUC and nividia under ~/t19_12c2aa3a_dbg).
  Only the line "GPU mirror setup time" differs run to run (timing). Since #17 the replay needs a DEBUG build
  (`configure.sh ... DEBUG`) and `gpu_replay.py --debug-build`; without it the harness prints "skipped" and exits 0.
- `ssh amd` (MI210, gfortran 14 offload, ROCm 7.14) exists and builds GPU=amd: `configure.sh AMDGPU noMPI GPU=amd`.
