# Modules

The `Makefile` of the Fortran library: it writes `modules_90.a`, `libalfsb.so` (SYCL builds) and `libfakeintel.so` to
`build/lib/`, the objects to `build/obj/lib/` and all `.mod` files to `build/mod/lib/` (`ALF_INC` and `ALF_LIB` of
`configure.sh` point there); nothing of the build stays in this folder.

The analysis-only modules (error analysis, maxent, Fourier, histograms, log mesh) moved to `Analysis/` (ticket #7).
