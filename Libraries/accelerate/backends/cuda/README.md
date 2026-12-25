# cuda

`GPU=nvidia`, nvfortran: the vendor-free code of `openmp_offload` with one replacement, the matrix product of cuBLAS for large products.

- `accel_backend_cuda_mod.F90`: installs the table of `linalg_offload_mod` and the product.
