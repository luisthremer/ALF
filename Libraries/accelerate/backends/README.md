# accelerate/backends

One folder per technology: `openmp_offload` (vendor-free), `cuda`, `hip`, `sycl_onemkl` (vendor code), `host` (CPU implementations of the
accelerate interface and the MKL helper `fakeintel.c`) and `shared` (code used by several backends).
Vendor files live only here. Each technology folder has one `accel_backend_<technology>_mod.F90` (module
`accel_backend_mod`, the backend's `Backend_install`); a build compiles exactly one of them (see `../README.md`).
Each folder has its own README.
