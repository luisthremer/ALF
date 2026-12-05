# Modules

The place the build writes to: `Makefile`, `modules_90.a`, all `.mod` files, `libalfsb.so` (SYCL builds), `libfakeintel.so`.
ALF_INC/ALF_LIB, the test suite, `Analysis/` and the job scripts point here, so this folder stays.

Sources still here (analysis-only, they move with ticket #7 to the analysis tree): `errors_mod.F90` (error analysis),
`fourier_mod.F90`, `histograms_mod.F90`, `histograms_v2_mod.F90`, `log_mesh_mod.F90`, `maxent_mod.F90`, `maxent_stoch_mod.F90`.
Also here: `entanglement_mod.F90` (replica entanglement measurement; moves with the observables).
