# linalg

Linear algebra without vendor code of its own. Uses `common/`; never imports an `accelerate/` module (CI check),
with one listed exception.

- `linalg_mod.F90`: the `la_*` interface (typed wrappers of BLAS/LAPACK) with its host implementation. Exception: it selects
  the vendor implementations of `accelerate/backends/` by `ALF_LA_*` preprocessor blocks until the accelerate interface
  replaces that selection (listed in `testsuite/Build.tests/check_library_layers.py`).
- `matrix_mod.F90`: the matrix type.
- `mymats_mod.F90`: small linear-algebra wrappers (inverse, determinant, diagonalisation, UDV).
- `qrref/`: the reference QR, Fortran 77 sources of `libqrref.a` (built by `../libqrref/Makefile`).
