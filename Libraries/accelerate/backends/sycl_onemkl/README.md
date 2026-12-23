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
with either generator (jobs 580743 and 580863). What ran on that card with `ALF_INTEL_AOT=pvc`, device against the
host variant within the GPU tolerance rule, serial and with 2 ranks: the whole-run cases that `restart-philox-device`
registers for this backend (Hubbard Mz: sequential sweeps, projector, `Propose_S0`, global and global-tau moves, delayed
and submatrix, Langevin, HMC and the MALA kinds, fresh start and restart; Hubbard SU(2) and Spin_Peierls: plain
sequential sweeps only, no other update kind; an import and a changed `Nwrap` with Hubbard Mz sequential sweeps only).
- Production build, job 580879: 32 serial and 31 MPI cases, 3 and 4 import and `Nwrap` cases, 25 device and host pairs
  in each layout.
- `DEBUG` build, job 580878: the same 32 and 31 whole-run cases (no import case, and no changed `Nwrap` with 2 ranks),
  also with the host decisions replayed on the device (no decision changed), the kernel checks and six fault controls. Of the 671 tests of the complete serial ctest set 2 failed (1 skipped):
  a registration (`walker-replay-contract` ran two walkers with global moves, which this backend refuses) and a time
  limit (`gpu-state-e2e`, cut at 1200 s with every finished case correct). Both are corrected: the first test now
  requires that refusal here, the second has 2400 s on this backend.
- Job 580863 before that: Hubbard Mz and SU(2) on a 4-site ladder and a 4x4 square lattice and Langevin on the ladder,
  serial, `DEBUG` and production build (agreement 5e-14).

Not refused and not run on the card: models other than Hubbard and Spin_Peierls, `Sequential_scheme = "auto"`, an
import or a changed `Nwrap` with anything but Hubbard Mz sequential sweeps, more than 2 ranks, a `REPLAY` build with
one walker, a build without `ALF_INTEL_AOT=pvc`, other Intel cards.

- `accel_backend_sycl_onemkl_mod.F90`: the SYCL/oneMKL backend: installs the device variants of the `la_*` routines (adapters to `linalg_onemkl_mod`), its label, limits and settings, and fills the kernel table from `sycl_kernels_mod` (`Backend_start`).
- `linalg_onemkl_mod.F90`: oneMKL implementations of the `la_*` routines, including device scratch, pivots and per-member status for grouped calls.
- `sycl_kernels_mod.F90`: the backend's kernels of the kernel table: correlations (`sb_corr`), the asynchronous block path of the submatrix update (`sb_blk_*`, provisional, moved as is), the vertex-kernel queue (`sb_vxb_init`); settings `sycl_*`.
- `alfsb_mod.F90`: Fortran interfaces of the `libalfsb.so` kernels (`alfsb_*`), used by `sycl_kernels_mod`.
- `linalg_sycl_shim.cpp`: SYCL queue, free-memory query and oneMKL calls behind a C interface. Strided calls complete before the next OpenMP region.
- `linalg_sycl_blk.cpp`: SYCL kernels and GEMM of the asynchronous block path (in `libalfsb.so`).
- `alf_vxb_sycl.cpp`: SYCL vertex-block kernel (in `libalfsb.so`).
