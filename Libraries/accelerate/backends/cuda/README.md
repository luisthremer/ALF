# cuda

- `accel_backend_cuda_mod.F90`: the CUDA backend: installs the device variants of the `la_*` routines (adapters to `linalg_cuda_mod`) and its label.
- `linalg_cuda_mod.F90`: cuBLAS/cuSOLVER implementations of the `la_*` routines (`GPU=nvidia`).
