# accelerate

How the hardware is reached (ADR 0001, 0002): the interface module, the dispatcher, the acceleration settings and one
backend folder per technology (folders are named after technologies, never after vendors or machines). Nothing in
`common/` or `linalg/` uses it (CI check `testsuite/Build.tests/check_library_layers.py`).

| File or folder | Content |
|---|---|
| `accelerate_mod.F90` | the interface module the simulation uses: `Accel_init` (installs the variants of the build's backend, called by `Setup_accel`), `Accel_backend` (technology of the build), the slots (re-exported), `Accel_declare_slots`, `Accel_dispatch` (the dispatcher of the slots) |
| `accel_kernels_mod.F90` | the kernel table: one abstract interface per replaceable device kernel, the installed table (`kn_<name>`, protected procedure pointers), `Kernels_install` / `Kernels_get` |
| `omp_capabilities.inc` | capability macros of the OpenMP compilers (`OMP_DEV_ALLOC`, `OMP_TARGET_TL`: one thread per target region in GPU=host builds, KNOWN_ISSUES QCF1), set by `configure.sh` (ADR 0007) |
| `group_ctx_mod.F90` | the group context (`group_ctx_t`): width and first walker of a walker group, the one array of its Green functions, the phases and field views of a slot call |
| `resident_layout_mod.F90` | Checked array shapes and byte budget for all resident walkers and concurrent scratch |
| `device_memory_mod.F90` | the owner of the device memory: every device array of the device path, its mapping (`Dev_map_*` / `Dev_unmap_*`) and the synchronisation points (`Sync_to_device` / `Sync_to_host`, counted; GPU INFO box "host/device copies") |
| `slots/` | the slots of the algorithm steps: one module per slot (`slot_<step>_mod.F90`: interface, procedure pointer, variant list), the shared variant list `accel_slot_mod.F90` |
| `config/` | the acceleration settings: declarations, acceleration file, start-up checks, GPU INFO box (ADR 0004) |
| `backends/host/` | host reference (`GPU=none`, `GPU=host`): installs nothing; native vertex-block kernel on the CPU, the CPU MKL helper |
| `backends/shared/` | the one fused vertex kernel body and its Fortran interface, used by host, cuda, hip and sycl_onemkl |
| `backends/openmp_offload/` | vendor-free `la_*` variants in OpenMP offload directives (`GPU=offload`); no kernel of its own |
| `backends/cuda/` | cuBLAS/cuSOLVER `la_*` variants, CUDA vertex kernel and its stream (`GPU=nvidia`) |
| `backends/hip/` | hipBLAS/hipSOLVER `la_*` variants, HIP kernels of the kernel table, OpenMP forms `tcorr`/`lu_rhs`, QR (`GPU=amd`) |
| `backends/sycl_onemkl/` | oneMKL `la_*` variants, SYCL vertex kernel, block path and correlation kernel of the kernel table (`GPU=intel`) |

## Backends and dispatch

One build compiles one technology set (`configure.sh GPU=...`). Each backend has one file
`accel_backend_<technology>_mod.F90` that provides the module `accel_backend_mod` (`Backend_install`, `BACKEND_NAME`);
`Libraries/Modules/Makefile` compiles the one of the build. `Accel_init` calls its `Backend_install`, which installs the
backend's device variants of the `la_*` building blocks in the device table of `linalg_mod` (`la_set_device`). A
`la_*` routine asks its device variant first; the variant returns `.true.` when it ran on the device (operands mapped
there), else `linalg_mod` makes the host call. A new device variant of a `la_*` routine: an adapter function in the
backend's `accel_backend_<technology>_mod.F90` with the interface `la_dev_<name>_if` of `linalg_mod`, set in its
`Backend_install`. A backend's own settings (HIP: `hip_qr`, `hip_async`) are declared in its `Backend_install` too, so
`Accel_init` comes before `Accel_check` and no `#if` on the technology is needed in `Prog/`. In a GPU build `Accel_init` also
installs the test `Accel_mapped` in `linalg_mod`: a routine of the table without an installed variant then stops on mapped
operands instead of using the host copy.

## Kernels: how a backend adds one

A device variant in `Prog/` calls a replaceable kernel as `if (associated(kn_<name>)) then; call kn_<name>(...); return;
endif` followed by its generic OpenMP body. To give a backend its own form: (1) if the kernel is new, add its abstract
interface `kn_<name>_if`, the component `<name>` of `accel_kernels_t` and the pointer `kn_<name>` in
`accel_kernels_mod.F90` (explicit-shape or assumed-size dummies, no array temporaries at the call), and the hook in the
device variant; (2) write the kernel in the backend folder; (3) in the backend's `Backend_start`, `k = Kernels_get()`,
`k%<name> => <routine>`, `call Kernels_install(k)`. `Backend_start` runs from `Accel_start` (first step of
`Accel_dispatch`) and is skipped with the debug key `generic_kernels = .true.`; an entry the build cannot run without
(a compiler work-around) is set in `Backend_install` instead. The test `testsuite/GPU.tests/56-kernel-table.F90` runs each
installed kernel against the generic body on the device; add the new kernel there. The `blk_*` entries (block path of
the submatrix update) are provisional, moved as is. A backend states its limits with
`Accel_declare_limit` and its name with `Accel_set_backend_label`; `Prog/` asks `Accel_limit` and `Accel_backend_tag`.

## Slots

The algorithm reaches the hardware through one slot per algorithm step (ADR 0001). A slot is a procedure pointer with
an abstract interface in `slots/slot_<step>_mod.F90`, re-exported by `accelerate_mod`; the algorithm calls it (one
indirect call). Each variant offers itself with `<Slot>_add(name, proc, status, on_device)` from the declare routine of
the module that holds its code (called by `Setup_accel`); `Accel_declare_slots` declares every slot and its variants,
`Accel_check` checks the acceleration file, `Accel_dispatch` fills every slot with the chosen variant (default: the
build's device variant, else host). Slots today:

| Slot (acceleration file key) | Step | Variants |
|---|---|---|
| `propagate_slice` | G through the hopping of one time slice (WRAPGRUP, WRAPGRDO, Langevin force pass) | `host` (`Prog/montecarlo/propagation/Hop_mod.F90`), `openmp_offload` (`Prog/montecarlo/propagation/gpu_wrap_mod.F90`, GPU builds) |
| `measure` | equal-time (`Measure_eq`) and time-displaced (`Measure_tau`) measurements of a walker group: Symm, reconstruction, the model's `Obser`/`ObserT` (sweeps, TAU_M, TAU_P, Langevin force pass) | `host` (`Prog/observables/measure_mod.F90`) |
| `stab_scheme` (the scheme; its variant: default of the scheme) | stabilise at a stabilisation slice (sweeps); slot and dispatcher in `Prog/montecarlo/stabilisation/stabilisation_mod.F90`, because its arguments are Prog types | scheme `householder_qr`, variant `host` (`Prog/montecarlo/stabilisation/householder_qr/householder_qr_mod.F90`) |
| `langevin_forces` | forces pass (`Forces_pass`) and storage reset (`Forces_reset`) of the Langevin, HMC and global MALA steps; slot in `Prog/montecarlo/update/continuous/slot_forces_mod.F90` (Prog types) | `host` (`Prog/montecarlo/update/continuous/Langevin_HMC_mod.F90`), `openmp_offload` (`Prog/montecarlo/update/continuous/gpu_langevin_mod.F90`, GPU builds) |
| `walker_sync` | the synchronisation points around a host-only step (tempering exchange, global moves): `Walker_to_host`, `Walker_to_device`; slot in `Prog/montecarlo/slot_walker_sync_mod.F90` (Prog types) | `host` (no copies, same module), `openmp_offload` (`Prog/montecarlo/update/continuous/gpu_langevin_mod.F90`, GPU builds) |
| `local_update` (key `Sequential_scheme`) | the local update of one vertex: wrap, ratio, accept, flush (WRAPGRUP, WRAPGRDO, global tau moves; the decision is `Upgrade2`) | `standard` (`Prog/montecarlo/update/local/upgrade_mod.F90`), `delayed`, `submatrix`, `auto` (`Prog/montecarlo/update/local/lowrank_update_mod.F90`); in a GPU build the device variants of the same names (`Prog/montecarlo/update/local/gpu_update_mod.F90`) are the default and the host ones are `standard_host`, `delayed_host`, ... |

Variants that read model data (hopping tables, operators) stay next to that data in `Prog/` until the model data reaches
them through the walker group; the other steps (update, stabilise, time-displaced step, measure) get their slots with
tickets #21-#28. How to add a slot or variant: `docs/ai/readability/notes/slots.md`.

## Device memory

`Device_workspace` holds a walker's host QR scratch, determinant flags and `G_mirror_t`. The latter
binds a stable host array to the one width-one mapping and tracks validity by flavour. Use
`gpu_g_host` at a host reader after the pending update flush. Complete the mapping and park the
current result before loading the next walker. See [the ownership and copy rules](../../docs/ai/codemap/accelerate.md#width-one-walker-ownership).

The resident group uses a separate lifetime for the same arrays. Before the first sweep,
`Dev_resident_map` checks the total against 80% of free device bytes after context creation.
`Dev_model_bytes` counts the actual flattened model and field types. Reserve any additional
shared tables and backend work once and additional simultaneous scratch per lane. All groups
keep their fields, G, phases, factors and bin accumulators. No automatic reduction in width
or stack streaming is allowed. Grouped production dispatch stays gated during development.

For parameter group `p`, logical ID `id` has physical range `i = 1 + id - first_id` for the
life of the mapping. Its full-flavour planes start at `1+(i-1)*nfl`, its UDV planes at
`1+(i-1)*nfe` and its field columns at `1+(i-1)*ltrot`. Observable slots use the same
owner-major order. A forward or reverse pass locks a complete group before writing.
`Dev_resident_end` waits for target tasks and the backend queue before release or host reads.
A change of width at restart rebuilds the mapping from the logical IDs.

The Fortran stream belongs to the walker. Two real entries per owner remain reserved.
For Philox, `with_philox` adds 160 bytes per active lane. The first wrap
of each plain resident vertex stages two uniforms for type 1 or three for type 2.
One synchronous target generates the group's raw words and midpoint uniforms from
the exact owner cursors. Each lane uploads 64 bytes and downloads 32 bytes per vertex.
The raw verification probe downloads another 64 bytes per lane. The host still owns
the cursor, field proposal, integer choice, Gaussian conversion, tickets and replay.
No window crosses a vertex in this variant. A window or unretired decision prevents
snapshot, restore and reuse. The resident operator restrictions still apply. See the [generator settings](config/README.md)
for restart requirements. Whole runs with Philox on a real GPU are tested on the Intel Max 1550 only: four
walkers in groups of one, two and four, Hubbard, finite temperature, serial, text files (M4). Other cards are
untested, and the [known issues](../../docs/KNOWN_ISSUES.md) list what is outside the tested range.

Every array the device path keeps on the device is declared in `device_memory_mod.F90` and mapped and unmapped only
there (`Dev_map_<group>` / `Dev_unmap_<group>`, one pair per group of arrays; the module that fills the host array
allocates it and calls the map routine). Kernels of the device variants in `Prog/` use the arrays by use association and never map or copy.
Every host <-> device copy is a call of a synchronisation point, `Sync_to_device(name, n, x)` / `Sync_to_host(name, n, x)`
(`_r` real, `_i` integer): the name says why the copy happens, the counter adds the bytes, and the info file prints
bytes per sweep and per point. Why through a routine (KNOWN_ISSUES G14): with nvfortran 26.11 a `target update` of an
array use-associated from another module did not reach the device; the routine updates its explicit-shape dummy,
which the OpenMP runtime finds by address. A backend may map its own private workspaces (column norms, info slots), but
copies them through the synchronisation points too; a copy the backend makes itself (an init map, a copy on its own
queue) is booked with `Sync_count(name, dir, nbytes)`. CI check `testsuite/Build.tests/check_device_memory.py`: no
`target update` outside the owner, no `target enter/exit data` and no map of an array section in `Prog/`, no data
directive naming an owner array in a file that uses it. Replay test: the bytes per sweep of each case must not grow
beyond `testsuite/GPU.tests/sync_bytes.json`; the case `stale-field` skips one point (debug switch `sync_skip`) and the
stale device copy must be rejected on a device.
