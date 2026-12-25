# hip

`GPU=amd`, amdflang (MACHINE AMDFLANG): the vendor-free code of `openmp_offload` with one replacement, the matrix product of rocBLAS for large products.

- `accel_backend_hip_mod.F90`: installs the table of `linalg_offload_mod` and the product.
