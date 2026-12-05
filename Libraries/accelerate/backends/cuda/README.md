# cuda

- `linalg_cuda_mod.F90`: cuBLAS/cuSOLVER implementations of the `la_*` routines (`GPU=nvidia`).
- `alf_vxb_cuda.cu`: CUDA vertex-block kernel (built with `nvcc`).
- `alf_vxb_none.c`: stub that reports the native kernel as not built, for builds without `nvcc`.
