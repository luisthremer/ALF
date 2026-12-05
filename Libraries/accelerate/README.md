# accelerate

How the hardware is reached (ADR 0001, 0002): the interface module, the dispatcher, the acceleration settings and one
backend folder per technology (folders are named after technologies, never after vendors or machines). Nothing in
`common/` or `linalg/` uses it (CI check `testsuite/Build.tests/check_library_layers.py`).

| File or folder | Content |
|---|---|
| `accelerate_mod.F90` | the interface module the simulation uses: `Accel_init` (the dispatcher: installs the variants of the build's backend, called by `Setup_accel`), `Accel_backend` (technology of the build) |
| `config/` | the acceleration settings: declarations, acceleration file, start-up checks, GPU INFO box (ADR 0004) |
| `backends/host/` | host reference (`GPU=none`, `GPU=host`): installs nothing; native vertex-block kernel on the CPU, the CPU MKL helper |
| `backends/shared/` | the one fused vertex kernel body and its Fortran interface, used by host, cuda and sycl_onemkl |
| `backends/cuda/` | cuBLAS/cuSOLVER `la_*` variants, CUDA vertex kernel (`GPU=nvidia`) |
| `backends/hip/` | hipBLAS/hipSOLVER `la_*` variants, HIP kernels and QR (`GPU=amd`) |
| `backends/sycl_onemkl/` | oneMKL `la_*` variants, SYCL vertex kernel and blocks (`GPU=intel`) |

## Backends and dispatch

One build compiles one technology set (`configure.sh GPU=...`). Each backend has one file
`accel_backend_<technology>_mod.F90` that provides the module `accel_backend_mod` (`Backend_install`, `BACKEND_NAME`);
`Libraries/Modules/Makefile` compiles the one of the build. `Accel_init` calls its `Backend_install`, which installs the
backend's device variants of the `la_*` building blocks in the device table of `linalg_mod` (`la_set_device`). A
`la_*` routine asks its device variant first; the variant returns `.true.` when it ran on the device (operands mapped
there), else `linalg_mod` makes the host call. A new device variant of a `la_*` routine: an adapter function in the
backend's `accel_backend_<technology>_mod.F90` with the interface `la_dev_<name>_if` of `linalg_mod`, set in its
`Backend_install`. A backend's own settings (HIP: `hip_qr`, `hip_async`) are declared in its `Backend_install` too, so
`Accel_init` comes before `Accel_check` and no `#if` on the technology is needed in `Prog/`.

The slots of the algorithm steps (propagate a time slice, update, stabilise, time-displaced step, measure) get their
variants here with the slot tickets (#20 onwards); which variant runs is an acceleration setting. Until then the
OpenMP offload code of the algorithm stays in `Prog/gpu/` and is called the old way.
