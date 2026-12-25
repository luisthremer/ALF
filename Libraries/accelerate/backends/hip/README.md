# hip

All files belong to `GPU=amd` (experimental, KNOWN_ISSUES R2).

- `accel_backend_hip_mod.F90`: the HIP backend: declares the HIP settings (`hip_qr`, `hip_async`), its limits and moved environment variables, and installs the device variants of the `la_*` routines (adapters to `linalg_hip_mod`).
- `linalg_hip_mod.F90`: hipBLAS/hipSOLVER implementations of the `la_*` routines.
- `alf_la_hip_shim.cpp`: C++ shim to hipBLAS/hipSOLVER.
- `alf_hipk_mod.F90`: Fortran interface of the HIP kernels (`hk_*`).
- `alf_hip_kernels.hip.cpp`: copy, identity, column norms and column permutation for `linalg_hip_mod`, and the deferred synchronisation.
- `alf_hip_qr.hip.cpp`: own QR on the device.
