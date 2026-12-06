# cuda

- `accel_backend_cuda_mod.F90`: the CUDA backend: installs the device variants of the `la_*` routines (adapters to `linalg_cuda_mod`), its label and limits, and the kernel-table entry `vxb_stream` (the stream of the vertex kernel).
- `linalg_cuda_mod.F90`: cuBLAS/cuSOLVER implementations of the `la_*` routines (`GPU=nvidia`).
- `alf_vxb_cuda.cu`: CUDA vertex-block kernel (built with `nvcc`).
- `alf_vxb_none.c`: stub that reports the native kernel as not built, for builds without `nvcc`.
