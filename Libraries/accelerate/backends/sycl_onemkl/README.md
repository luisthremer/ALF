# sycl_onemkl

`GPU=intel`.

- `accel_backend_sycl_onemkl_mod.F90`: the SYCL/oneMKL backend: installs the device variants of the `la_*` routines (adapters to `linalg_onemkl_mod`), its label, limits and settings, and fills the kernel table from `sycl_kernels_mod` (`Backend_start`).
- `linalg_onemkl_mod.F90`: oneMKL implementations of the `la_*` routines (OpenMP offload interface).
- `sycl_kernels_mod.F90`: the backend's kernels of the kernel table: correlations (`sb_corr`), the asynchronous block path of the submatrix update (`sb_blk_*`, provisional, moved as is), the vertex-kernel queue (`sb_vxb_init`); settings `sycl_*`.
- `alfsb_mod.F90`: Fortran interfaces of the `libalfsb.so` kernels (`alfsb_*`), used by `sycl_kernels_mod`.
- `linalg_sycl_shim.cpp`: SYCL queue and oneMKL calls behind a C interface.
- `linalg_sycl_blk.cpp`: SYCL kernels and GEMM of the asynchronous block path (in `libalfsb.so`).
- `alf_vxb_sycl.cpp`: SYCL vertex-block kernel (in `libalfsb.so`).
