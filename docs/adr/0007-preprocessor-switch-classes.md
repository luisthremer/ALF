# Preprocessor switches are confined by class

`#if` blocks hide the algorithm (`main.F90` alone has 33). We decided on three classes: platform switches (MPI, HDF5,
GPU technology) appear only in adapter modules in `Libraries/`; program variants (TEMPERING, PARALLEL_PARAMS) only in
the one module they belong to; numerical variants (STAB1/2/3, STABLOG, QR_PREPIVOT) stay where they are for now,
because touching them risks bitwise identity. `main.F90` and new code contain no `#if`.
