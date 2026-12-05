# Modules

The place the build writes to: `Makefile`, `modules_90.a`, all `.mod` files, `libalfsb.so` (SYCL builds), `libfakeintel.so`.
ALF_INC/ALF_LIB, the test suite, `Analysis/` and the job scripts point here, so this folder stays.

Sources still here: `entanglement_mod.F90` (replica entanglement measurement; moves with the observables).
The analysis-only modules (error analysis, maxent, Fourier, histograms, log mesh) moved to `Analysis/` (ticket #7).
