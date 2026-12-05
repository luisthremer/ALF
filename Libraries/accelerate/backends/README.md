# accelerate/backends

One folder per technology: `cuda`, `hip`, `sycl_onemkl` (vendor code), `host` (CPU implementations of the
accelerate interface and the MKL helper `fakeintel.c`) and `shared` (headers included by several backends).
Vendor files live only here. Each folder has its own README.
