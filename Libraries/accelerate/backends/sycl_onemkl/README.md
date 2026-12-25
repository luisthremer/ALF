# sycl_onemkl

`GPU=intel`, ifx: the vendor-free code of `openmp_offload` with one replacement, the matrix product of oneMKL for large products.

- `accel_backend_sycl_onemkl_mod.F90`: installs the table of `linalg_offload_mod` and the product.
