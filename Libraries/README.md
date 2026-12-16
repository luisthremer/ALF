# Libraries

Library sources of ALF, grouped by role (ticket #6 of spec #2; decisions: `docs/adr/0002`, `0003`, `0006`).
Dependency direction: `common` <- `linalg` <- `accelerate` <- simulation (`Prog/`); `Analysis/` <- `linalg` (the analysis uses only `common`, `io`, `lattice`, `linalg`; two listed exceptions, see the CI check).
`testsuite/Build.tests/check_library_layers.py` (ctest `library-layers`, CI job `report_use_only`) checks it.

| Folder | Role |
|---|---|
| `common/` | runtime errors, precision kinds, random wrapper, constants |
| `parallel/` | MPI wrapper, shared memory, OpenMP thread check |
| `io/` | HDF5, file helpers, date and time |
| `HDF5/` | `install_hdf5.sh`: downloads and builds the HDF5 library for `configure.sh ... HDF5`, one sub-folder per compiler (not tracked) |
| `lattice/` | lattice generation and its C interface |
| `linalg/` | `la_*` interface with host implementation, matrix type, small linear-algebra wrappers, reference QR |
| `accelerate/` | the interface module `accelerate_mod` and dispatchers (`Accel_init`, `Accel_dispatch`); `slots/`: one module per algorithm step the hardware is reached through; `device_memory_mod`: the owner of the device memory and its counted synchronisation points; `config/`: acceleration settings, the acceleration file, the debug namelist and their start-up checks; `backends/<technology>/`: the backends, the only place for vendor files |
| `Modules/` | the `Makefile` of `modules_90.a`, `libalfsb.so`, `libfakeintel.so` (written to `build/lib/`; objects to `build/obj/lib/`, `.mod` files to `build/mod/lib/`) |
| `libqrref/` | the `Makefile` of `libqrref.a` (sources are in `linalg/qrref/`; written to `build/lib/`) |

The build finds a source in any sub-folder (file names are unique). Objects, `.mod` files and archives go to `build/`,
nothing into `Libraries/`. Not here: `Mat_subroutines_mod.F90` (operator matrix routines) is in `Prog/model/`.
