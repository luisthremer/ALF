# sycl_onemkl

`GPU=intel`.

The strided matrix calls and the resident memory check use the same device as the OpenMP interop queue.
The resident decomposition applies Q to each identity with the width-one device UNMQR.
The QR factorisation stays batched. Green reconstruction and the doubled tau solve use the compact group reflector.
For the resident component tests set `ZES_ENABLE_SYSMAN=1` before launch so the selected device can report free memory.
CTest sets it for these tests. An unavailable query stops setup.

Several walkers (`N_walkers > 1`, #402): resident groups, and individual walkers with the same plain sequential sweeps
at finite temperature, in the serial build with plain files and the default stabilisation. The backend declares the
limits `walkers_builds` (MPI, HDF5, STAB1/2/3, LOG builds) and `walkers_plain` (without resident groups: projector,
`Propose_S0`, global and global-tau moves, the schemes `delayed`, `submatrix`, `auto`, continuous fields, operators on
more than one site). Run on the Intel Max 1550 with `DEBUG` and `REPLAY` builds only: four walkers, groups of 1, 2
and 4, Hubbard (Mz and SU(2)) on 4x4 and 8x8 sites. No other model, no import with several walkers, no production
build and no other Intel card was run.

Philox (`rng = "philox"`, #421): one walker per process draws on its host stream, in serial and MPI builds with plain
files and the default stabilisation. The backend declares the limit `philox_builds` for every other build (tempering,
parallel parameter sets, HDF5, STAB1/2/3, LOG).

Do not build `GPU=intel` with `Devel`: on the Intel Max 1550 the ifx run-time checks give wrong results on the device,
with either generator (jobs 580743 and 580863). What ran on that card with `ALF_INTEL_AOT=pvc` (job 580863, serial,
`DEBUG` and production build): Hubbard Mz and SU(2) with sequential sweeps on a 4-site ladder and a 4x4 square lattice,
and Langevin on the ladder, device against the host variant (agreement 5e-14). The other update kinds, Spin_Peierls,
restarts, an import of a configuration, a changed `Nwrap`, MPI builds, other models and field types are not refused
and have no passing run on the card. No other Intel card was run.

- `accel_backend_sycl_onemkl_mod.F90`: the SYCL/oneMKL backend: installs the device variants of the `la_*` routines (adapters to `linalg_onemkl_mod`), its label, limits and settings, and fills the kernel table from `sycl_kernels_mod` (`Backend_start`).
- `linalg_onemkl_mod.F90`: oneMKL implementations of the `la_*` routines, including device scratch, pivots and per-member status for grouped calls.
- `sycl_kernels_mod.F90`: the backend's kernels of the kernel table: correlations (`sb_corr`), the asynchronous block path of the submatrix update (`sb_blk_*`, provisional, moved as is), the vertex-kernel queue (`sb_vxb_init`); settings `sycl_*`.
- `alfsb_mod.F90`: Fortran interfaces of the `libalfsb.so` kernels (`alfsb_*`), used by `sycl_kernels_mod`.
- `linalg_sycl_shim.cpp`: SYCL queue, free-memory query and oneMKL calls behind a C interface. Strided calls complete before the next OpenMP region.
- `linalg_sycl_blk.cpp`: SYCL kernels and GEMM of the asynchronous block path (in `libalfsb.so`).
- `alf_vxb_sycl.cpp`: SYCL vertex-block kernel (in `libalfsb.so`).
