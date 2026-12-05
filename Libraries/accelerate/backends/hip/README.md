# hip

All files belong to `GPU=amd` (experimental, KNOWN_ISSUES R2).

- `accel_backend_hip_mod.F90`: the HIP backend: declares the HIP settings (`hip_qr`, `hip_async`) and installs the device variants of the `la_*` routines (adapters to `linalg_hip_mod`).
- `linalg_hip_mod.F90`: hipBLAS/hipSOLVER implementations of the `la_*` routines.
- `alf_la_hip_shim.cpp`: C++ shim to hipBLAS/hipSOLVER.
- `alf_hipk_mod.F90`: Fortran interface of the HIP kernels.
- `alf_hip_kernels.hip.cpp`: HIP kernels that replace hot OpenMP kernels.
- `alf_hip_qr.hip.cpp`: own QR on the device.
- `alf_vxb_hip.hip.cpp`: HIP vertex-block kernel (wraps `../shared/alf_vxb_body.h`, ticket #23; compile-checked on the MI210).
