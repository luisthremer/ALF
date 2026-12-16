# Analysis

Post-processing programs and their modules (ticket #7 of spec #2). Depends only on `Libraries/{common,io,lattice,linalg}`
(CI check `testsuite/Build.tests/check_library_layers.py`; listed exceptions: `check_omp_num_threads_mod`, and the lattice
module `Predefined_Latt_mod.F90` of `Prog/model/`, which the `Makefile` compiles itself). No GPU code is needed: the
programs build with a non-GPU configure line.

Sources sit in sub-folders; the `Makefile` finds them through `VPATH`. Objects go to `build/obj/analysis/`, `.mod` files to
`build/mod/analysis/` (nothing of the build is written here except the program links). The programs
(`ana.out`, `cov_*.out`, `Max_SAC.out`, ...) are linked into `build/bin/`; each `Analysis/<name>.out` is a symbolic link to it, so job
scripts, tests, pyALF and the documentation are unchanged.

| Folder | Files |
|---|---|
| `jackknife/` | `ana.F90`, `ana_hdf5.F90`, `ana_mod.F90` (analysis programs and their module), `cov_eq.F90`, `cov_mut.F90`, `cov_scal.F90`, `cov_tau.F90`, `convert_latt.F90`, `convert_local.F90`, `convert_scal.F90` (plain text to HDF5), `errors_mod.F90` (error analysis) |
| `maxent/` | `Max_SAC.F90` (program), `maxent_wrapper_mod.F90`, `maxent_mod.F90`, `maxent_stoch_mod.F90` (analytic continuation); `fourier_mod.F90`, `histograms_mod.F90`, `histograms_v2_mod.F90`, `log_mesh_mod.F90` (no user, KNOWN_ISSUES AN1) |
| `scripts/` | `convert_bins.py`, `convert_batch.sh`, `fix-latt.py` |
| `Old_Stuff/` | unchanged |
