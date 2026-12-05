# linalg

Linear algebra without vendor code. Uses `common/`; never imports an `accelerate/` module and has no GPU preprocessor
switch (CI check), so it and the analysis programs build and link without any GPU SDK.

- `linalg_mod.F90`: the `la_*` interface (typed wrappers of BLAS/LAPACK) with its host implementation, and the device
  table (`la_device_t`, `la_set_device`) in which the accelerate layer installs the device variants of a GPU build
  (`Accel_init`); without an installed table every call is the host call.
- `matrix_mod.F90`: the matrix type.
- `mymats_mod.F90`: small linear-algebra wrappers (inverse, determinant, diagonalisation, UDV).
- `qrref/`: the reference QR, Fortran 77 sources of `libqrref.a` (built by `../libqrref/Makefile`).
