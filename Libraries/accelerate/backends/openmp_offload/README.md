# openmp_offload

No vendor library, no vendor compiler and no C++: OpenMP offload directives in Fortran only.

- `accel_backend_openmp_offload_mod.F90`: the backend of `GPU=offload`: installs the device table of `linalg_offload_mod`, its
  label and its limits (several walkers and Philox are refused: not run with this backend). The kernel table stays empty, so
  every device kernel is the generic OpenMP body. It has no memory query either: resident groups stop at set-up. The native
  vertex-block kernel is the stub `../cuda/alf_vxb_none.c`.
- `linalg_offload_mod.F90`: the `la_*` routines of the device table, single and grouped: matrix product, triangular solve, QR
  (panels with a compact WY update), application of Q, pre-pivot order by counting, LU and inverse. Compiled in `GPU=host` too,
  where only its unit test uses it.
