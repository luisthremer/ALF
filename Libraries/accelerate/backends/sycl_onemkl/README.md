# sycl_onemkl

`GPU=intel`.

- `linalg_onemkl_mod.F90`: oneMKL implementations of the `la_*` routines (OpenMP offload interface).
- `linalg_sycl_shim.cpp`: SYCL queue and oneMKL calls behind a C interface.
- `linalg_sycl_blk.cpp`: SYCL kernels and GEMM of the asynchronous block path (in `libalfsb.so`).
- `alf_vxb_sycl.cpp`: SYCL vertex-block kernel (in `libalfsb.so`).
