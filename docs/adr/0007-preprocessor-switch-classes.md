# Preprocessor switches are confined by class

`#if` blocks hide the algorithm (`main.F90` alone has 33). We decided on three classes: platform switches (MPI, HDF5,
GPU technology) appear only in adapter modules in `Libraries/`; program variants (TEMPERING, PARALLEL_PARAMS) only in
the one module they belong to; numerical variants (STAB1/2/3, STABLOG, QR_PREPIVOT) stay where they are for now,
because touching them risks bitwise identity. `main.F90` and new code contain no `#if`.

Addendum (ticket #35): a fourth class, capability macros. When one compiler refuses an OpenMP construct the others
accept, the construct is written once with a macro named for the capability, not for a vendor, defined once in
`Libraries/accelerate/omp_capabilities.inc` and set by the build configuration (`configure.sh`). Today:
`OMP_DEV_ALLOC` = `present,alloc` where the compiler accepts the `present` map-type modifier (`ALF_OMP_PRESENT_MAP`, set
for `GPU=intel`), else `alloc` (nvfortran 26.11 rejects it). `Prog/` uses the macro in the directive and has no `#if`
for it.
