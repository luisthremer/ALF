# accelerate/config

How a run is computed (ADR 0004): the acceleration settings, their declarations and the start-up checks.

| File | Content |
|---|---|
| `accel_config_mod.F90` | declarations (`Accel_declare_slot/_variant/_int`), the acceleration-file reader (`Accel_read_file`, `Accel_load`), the start-up checks (`Accel_check`), the values (`Accel_get_str/_int`), the GPU INFO box (`Accel_write_info`) |
| `debug_config_mod.F90` | the debug namelist (`Debug_read_file`, `Debug_load`, `Debug_get/_is`), `Debug_build`, the red banner and info box (`Debug_banner`, `Debug_write_info`), the check for environment switches that moved there (`Debug_check_env`) |
| `config_text_mod.F90` | text helpers shared by the two readers (lower case, comment stripping, unquoting) |

## The acceleration file

Named in `parameters` by `Accel_file` in `&VAR_QMC` (relative to the folder of that parameters file; `""` = built-in
defaults, shown as "untuned"). Namelist style, one `name = value` per line:

```
&ACCEL
Sequential_scheme = "submatrix"   ! the slot "local update": standard, delayed, submatrix, auto
N_delay           = 64            ! used by delayed, submatrix, auto: >= 1 fixed, 0 automatic, -1 timed
/
```

The default `rng = "auto"` in `&ACCEL` selects Fortran for fresh runs and restores the saved
generator on continuation. Use `rng = "fortran"` or `rng = "philox"` to select explicitly. A
conflict with a saved generator stops the run. Check `info` for the effective generator, versions,
restart mode and reason. A continuation needs no `seeds` file, but keeping it preserves any draws
during model setup. Use the same Fortran runtime for native random state. A legacy checkpoint
cannot identify the runtime that wrote it.

Philox requires a supported model and update scheme and writes a restart set. Whole runs with
Philox on a real GPU are tested on the Intel Max 1550 only (four walkers in groups of one, two
and four, Hubbard, finite temperature, serial, text files); other cards are untested. Update the
restart script in **every existing run directory**. See the [restart instructions and Philox limits](../../../CHANGELOG.md) for supported
combinations and how to start new statistics from saved fields. The import switch belongs in
`&VAR_QMC`. There is no format setting. See [ADR 0014](../../../docs/adr/0014-random-stream-continuity.md).

Ready-made files per machine (machine files) sit next to the job scripts in `Scripts_and_Parameters_files/`
(`Accel_<machine>`: `Accel_SuperMUC-NG-Phase2` (Max 1550: QR without the vendor routine, vertex chain of tV and Kondo on a host core), `Accel_A30`, `Accel_Helma`). Each setting in them cites its measurement; the speed settings that were slower on a machine stay off there, and `gpu_meas_symm_fact` is a commented line in both GPU files (ticket #58). The test `accel-startup` reads every machine file and checks that each of its settings is listed with source (file) in the GPU INFO box. The run stops at start-up on an unknown name, a value of the wrong type or out of range, a
setting the chosen variant does not use, a name set twice, and an experimental variant without
`allow_experimental = .true.`. Tests: `testsuite/Accel.tests/` (ctest `accel-startup`, `accel-config-*`).

## The debug namelist

Fault injection, self-tests, traces and profiling (ADR 0004, ticket #17). Named in `parameters` by `Debug_file` in `&VAR_QMC`
(same rules as `Accel_file`), read only by a **debug build** (`source configure.sh ... DEBUG`, macro `ALF_DEBUG`, `make clean`
when switching). A debug build prints a red `DEBUG BUILD` banner in the terminal and a box in the info file listing the
settings; any other build stops on a `Debug_file` ("this is not a debug build"), so a debug namelist is never ignored. Format:

```
&DEBUG
gpu_fault = "upd"      ! names: see `key_name` in debug_config_mod.F90 and Scripts_and_Parameters_files/Debug_default
replay    = "record"
/
```
The environment variables that these settings replaced (`ALF_REPLAY`, `ALF_GPU_FAULT*`, `ALF_GPU_SELFTEST`, `ALF_CGR_FAULT`,
`ALF_CGR_LU=2`, ...) stop the run in every build with a pointer to the new name; `ALF_GPU_DEBUG` is removed (the debug build
replaces it). A debug switch is read with `Debug_get/Debug_is('<name>', ...)`; to add one, add its name to the tables of
`debug_config_mod.F90` (and a line to `Debug_default`). Tests: `accel_startup.py` (cases `debug-*`, `env-*`), the debug-only
tests of the GPU, CGR-phase and replay harnesses (CI job `debug_build`).

## Adding a setting

Declare it next to the variant's code (see `Lowrank_declare_settings` in
`Prog/montecarlo/update/local/lowrank_update_mod.F90`), call that routine from `Setup_accel`
(`Prog/init/qmc_setup_mod.F90`), and read it with `Accel_get_*('<name>')`. CI fails if a declared setting is read by no
`Accel_get_*` (`testsuite/Build.tests/check_accel_settings.py`). A new variant that is not yet tested against the host
is declared `ACCEL_EXPERIMENTAL`.

## Settings that were environment variables (ticket #18)

The GPU tuning switches are settings of the acceleration file. Experimental (they need `allow_experimental = .true.`): `gpu_tl`,
`gpu_tr`, `gpu_vb`, `gpu_hopd`, `gpu_vxb`, `gpu_vxb_m`, `gpu_vxb_nt`, `gpu_vxb_nat` (0: no native kernel, so no vertex blocks), and the variant `lu` of the slot `cgr_phase`
(`tracked` is the default, host and device). Not experimental: `gpu_disable` (run the host path), `gpu_hostft`, `gpu_meas_symm_fact` (Symm half step of the device measurement by the
group kernels instead of two dense products; faster only at large N, ticket #57), `sycl_asyncblk`,
`sycl_blkfuse`, `sycl_blkpf`, `sycl_obscorr`, `hip_qr`, `hip_async`, `shm_chunk_gb`, `gpu_vxb_host` (below).

`gpu_fuse_n` (ticket #154, integer, default 32, experimental; 0 = off): for `Ndim <= gpu_fuse_n` the device path runs chains
of small kernels as one target region each, because a kernel start costs more than the work of a small matrix: the slices
of a stabilisation interval (`gpu_wrapur_slices` / `gpu_wrapul_slices`), all hopping groups of a product, the hopping of
`propagate_slice`, the operator wrap and forces of a Langevin slice, the steps of `dev_decompose` and of CGR between the
library calls, the reset and copy of a UDV slot. Same element operations in the same order (one thread per column / row,
or one serial region); with gfortran GPU=host the output files are byte-identical to the per-kernel path. A chain is fused
only where no backend kernel of the kernel table replaces one of its kernels. Not measured on a GPU yet.

`gpu_vxb_host` (ticket #56, text, default empty = off): a list of Hamiltonian names (`ham_name`, separated by commas or
blanks, any case), for example `gpu_vxb_host = "tV, Kondo"`. For a model it names, and only where the device vertex blocks
are active (N_FL = 1, `Sequential_scheme = "auto"`), the vertex chain of each block runs on one host core instead of the
device kernel (same body, `alf_vxb_hostexec.cpp`); the flush GEMMs stay on the device. Like `gpu_hostft` it is an optional
host switch: the DEVICE COVERAGE box lists it as host-assisted with the setting's value, and `coverage_strict` does not stop
the run. The info file says when the list does not name the model or the vertex blocks are not active. Per model, because
it pays off only where measured: Max 1550 tV and Kondo faster, A30 slower (numbers in PR #73). The host object is built
portable; `VXH_ARCH=-march=native` at build time makes the chain faster on the build host's CPU (see `Libraries/Modules/Makefile`).
`ALF_UNSTABLE_THRESHOLD` is `Unstable_threshold` in `&VAR_QMC` (default 10), `ALFSB_COUNT` is `queue_count` of the debug namelist
(was `sycl_count`; `ALF_HIP_KERNELS=0` is `generic_kernels = .true.`, ticket #35).
Every old variable stops the run with the name of its new place (`Debug_check_env`). The "GPU INFO" box of `ALF.out` lists each
setting with its source (file or untuned default) and "experimental".

## Environment variables

This folder is the only place that may read environment variables (design principle 21). CI check:
`testsuite/Build.tests/check_env_reads.py` (ctest `env-reads`) fails on an environment read outside this folder; the one documented
exception is `OMP_NUM_THREADS` in `check_omp_num_threads_mod` (Analysis cannot use `accelerate`). Variables of `configure.sh` and the
Makefiles choose the build and are not scanned.
