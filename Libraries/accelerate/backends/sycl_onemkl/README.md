# sycl_onemkl

`GPU=intel`.

- `accel_backend_sycl_onemkl_mod.F90`: the SYCL/oneMKL backend: installs the device variants of the `la_*` routines (adapters to `linalg_onemkl_mod`).
- `linalg_onemkl_mod.F90`: oneMKL implementations of the `la_*` routines (OpenMP offload interface).
- `alfsb_mod.F90`: Fortran interfaces of the `libalfsb.so` kernels (`alfsb_*`), used by `gpu_lowrank_mod` and `gpu_measure_mod`.
- `linalg_sycl_shim.cpp`: SYCL queue and oneMKL calls behind a C interface.
- `linalg_sycl_blk.cpp`: SYCL kernels and GEMM of the asynchronous block path (in `libalfsb.so`).
- `alf_vxb_sycl.cpp`: SYCL vertex-block kernel (in `libalfsb.so`).
