# openmp_offload

No vendor library, no vendor compiler and no C++: OpenMP offload directives in Fortran only.

- `accel_backend_openmp_offload_mod.F90`: the backend of `GPU=offload`: installs the device table of `linalg_offload_mod`, its
  label and its limits (several walkers and Philox are refused: not run with this backend). The kernel table has no
  numerical kernel, so every device kernel is the generic OpenMP body. Resident groups stop at set-up (no memory query);
  vertex blocks run as per-vertex updates (no OpenMP form; the link stub is `../cuda/alf_vxb_none.c`). Every refusal names
  issue #495. A run whose target regions would run on the host (no device, driver not loaded, `OMP_TARGET_OFFLOAD=DISABLED`)
  stops at the start; `gpu_disable = .true.` asks for a host run.
- `linalg_offload_mod.F90`: the `la_*` routines of the device table, single and grouped: matrix product, triangular solve, QR
  (panels with a compact WY update), application of Q, pre-pivot order by counting, LU and inverse. Compiled in `GPU=host` too,
  where only its unit test uses it.
