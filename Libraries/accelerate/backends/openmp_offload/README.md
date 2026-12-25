# openmp_offload

No vendor library, no vendor compiler and no C++: OpenMP offload directives in Fortran only.

- `accel_backend_openmp_offload_mod.F90`: the backend of `GPU=offload`: installs the device table of `linalg_offload_mod`, its
  label. Several groups may use it at the same time (a work space per host thread).
- `linalg_offload_mod.F90`: the `la_*` routines of the device table, single and grouped: matrix product, triangular solve, QR
  (panels with a compact WY update), application of Q, pre-pivot order by counting, LU and inverse. Compiled in `GPU=host` too,
  where only its unit test uses it.
