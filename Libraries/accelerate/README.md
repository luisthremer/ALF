# accelerate

Vendor code for acceleration. Today it holds only the existing vendor files, grouped by technology under `backends/`
(ADR 0002: folders are named after technologies, never after vendors or machines). Nothing in `common/` or `linalg/` uses it
(CI check), except the listed `ALF_LA_*` selection in `linalg/linalg_mod.F90`. Slots and dispatcher come with later tickets.

| Folder | Content |
|---|---|
| `config/` | the acceleration settings: declarations, acceleration file, start-up checks, GPU INFO box (ADR 0004) |
| `backends/host/` | host reference: native vertex-block kernel on the CPU, the CPU MKL helper |
| `backends/shared/` | the one fused vertex kernel body, used by host, cuda and sycl_onemkl |
| `backends/cuda/` | cuBLAS/cuSOLVER `la_*` backend, CUDA vertex kernel |
| `backends/hip/` | hipBLAS/hipSOLVER `la_*` backend, HIP kernels and QR |
| `backends/sycl_onemkl/` | oneMKL `la_*` backend, SYCL vertex kernel and blocks |

OpenMP offload code lives in `Prog/gpu_*_mod.F90` today and moves here with the accelerate tickets.
