# linalg

Linear algebra without vendor code. Uses `common/`; never imports an `accelerate/` module and has no GPU preprocessor
switch (CI check), so it and the analysis programs build and link without any GPU SDK.

- `linalg_mod.F90`: the `la_*` interface (typed wrappers of BLAS/LAPACK) with its host implementation, and the device
  table (`la_device_t`, `la_set_device`) in which the accelerate layer installs the device variants of a GPU build
  (`Accel_init`); without an installed table every call is the host call.
- `matrix_mod.F90`: the matrix type.
- `mymats_mod.F90`: small linear-algebra wrappers (inverse, determinant, diagonalisation, UDV).
- `qrref/`: the reference QR, Fortran 77 sources of `libqrref.a` (built by `../libqrref/Makefile`).

## Grouped numerical calls

The `la_z*_batch` entry points (product, triangular solve, QR, application of Q, LU, inverse, LU solve) accept contiguous complex matrix storage with
three dimensions, column-major leading dimensions and 64-bit strides in elements.
Supply one contiguous mapping covering each operand. A group can start at an
interior matrix, provided the section extends through its last used element. Each
reflector and pivot array has two dimensions. Pivots are packed n per matrix.

`la_batch_workspace` gives the reservation of a backend in bytes; call
`la_batch_reserve` before using lists of addresses. The backend owns these lists and status
storage until `la_device_finalize`. The caller owns all matrix, pivot and Householder storage, checks the returned method on every call and
synchronises before reading the results on the host. A negative method indicates
invalid input or an unavailable backend. Zero indicates no work. Only
`LA_BATCH_GROUP` identifies grouped device work. The host implementation calls the
scalar wrappers in order.

LU and inversion return a completed host status for each member. Check each before
using the factors. QR has the GEQRF convention. The status reports argument errors.
The consumer checks the numerical scales before division, applies the reflectors
and accounts for any column permutation. The existing scalar entry points keep their
own workspace, query and deferred status conventions.
