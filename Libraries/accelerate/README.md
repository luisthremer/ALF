# accelerate

How the hardware is reached (ADR 0001, 0002): the interface module, the dispatcher, the acceleration settings and one
backend folder per technology (folders are named after technologies, never after vendors or machines). Nothing in
`common/` or `linalg/` uses it (CI check `testsuite/Build.tests/check_library_layers.py`).

| File or folder | Content |
|---|---|
| `accelerate_mod.F90` | the interface module the simulation uses: `Accel_init` (installs the variants of the build's backend, called by `Setup_accel`), `Accel_backend` (technology of the build), the slots (re-exported), `Accel_declare_slots`, `Accel_dispatch` (the dispatcher of the slots) |
| `omp_capabilities.inc` | capability macros of the OpenMP compilers (`OMP_DEV_ALLOC`, `OMP_TARGET_TL`: one thread per target region in GPU=host builds, KNOWN_ISSUES QCF1), set by `configure.sh` (ADR 0007) |
| `group_ctx_mod.F90` | the group context (`group_ctx_t`): width and first walker of a walker group, the one array of its Green functions, the phases and field views of a slot call |
| `device_memory_mod.F90` | host <-> device copies of the arrays a backend maps itself |
| `slots/` | the slots of the algorithm steps: one module per slot (`slot_<step>_mod.F90`: interface, procedure pointer, variant list), the shared variant list `accel_slot_mod.F90` |
| `config/` | the acceleration settings: declarations, acceleration file, start-up checks, GPU INFO box (ADR 0004) |
| `backends/host/` | host reference (`GPU=none`, `GPU=host`): installs nothing; the CPU MKL helper |
| `backends/shared/` | the rules of a local update for C++ (tests only) |
| `backends/openmp_offload/` | vendor-free `la_*` variants in OpenMP offload directives (`GPU=offload`) |
| `backends/cuda/` | the `openmp_offload` table with the matrix product of cuBLAS (`GPU=nvidia`) |
| `backends/hip/` | the `openmp_offload` table with the matrix product of rocBLAS (`GPU=amd`) |
| `backends/sycl_onemkl/` | the `openmp_offload` table with the matrix product of oneMKL (`GPU=intel`) |

## Backends and dispatch

One build compiles one technology set (`configure.sh GPU=...`). Each backend has one file
`accel_backend_<technology>_mod.F90` that provides the module `accel_backend_mod` (`Backend_install`, `BACKEND_NAME`);
`Libraries/Modules/Makefile` compiles the one of the build. `Accel_init` calls its `Backend_install`, which installs the
backend's device variants of the `la_*` building blocks in the device table of `linalg_mod` (`la_set_device`). A
`la_*` routine asks its device variant first; the variant returns `.true.` when it ran on the device (operands mapped
there), else `linalg_mod` makes the host call. A new device variant of a `la_*` routine: an adapter function in the
backend's `accel_backend_<technology>_mod.F90` with the interface `la_dev_<name>_if` of `linalg_mod`, set in its
`Backend_install`. A backend's own settings would be declared there too, so `Accel_init` comes before `Accel_check` and no
`#if` on the technology is needed in `Prog/`. In an offload build `Accel_init` also
installs the test `Accel_mapped` in `linalg_mod`: a routine of the table without an installed variant then stops on mapped
operands instead of using the host copy.

## Kernels

Every device kernel of the sweep is one generic OpenMP target region in `Prog/montecarlo/device/`. A backend replaces only the
`la_*` routines. `Accel_start` stops an offload build whose target regions would run on the host. A backend states a limit
with `Accel_declare_limit` and its name with `Accel_set_backend_label`; `Prog/` asks `Accel_limit` and `Accel_backend_tag`.

## Slots

The algorithm reaches the hardware through one slot per algorithm step (ADR 0001). A slot is a procedure pointer with
an abstract interface in `slots/slot_<step>_mod.F90`, re-exported by `accelerate_mod`; the algorithm calls it (one
indirect call). Each variant offers itself with `<Slot>_add(name, proc, status, on_device)` from the declare routine of
the module that holds its code (called by `Setup_accel`); `Accel_declare_slots` declares every slot and its variants,
`Accel_check` checks the acceleration file, `Accel_dispatch` fills the slots of `accelerate_mod` with the chosen variant
(default: the build's device variant, else host); the Prog-type slots are picked by their own `*_pick`. Slots today:

| Slot (acceleration file key) | Step | Host variant |
|---|---|---|
| `propagate_slice` | G through the hopping of one time slice | `Prog/montecarlo/propagation/Hop_mod.F90` |
| `Sequential_scheme` (local update) | wrap, ratio, accept, flush of one vertex; the decision is `Upgrade2` | `Prog/montecarlo/update/local/upgrade_mod.F90` (`standard`), `lowrank_update_mod.F90` (`delayed`, `submatrix`, `auto`) |
| `measure` | equal-time and time-displaced measurements | `Prog/observables/measure_mod.F90` |
| `stab_scheme` | stabilisation; slot in `Prog/montecarlo/stabilisation/stabilisation_mod.F90` | `householder_qr/householder_qr_mod.F90` |
| `langevin_forces` | forces pass and storage reset; slot in `Prog/montecarlo/update/continuous/slot_forces_mod.F90` | `Langevin_HMC_mod.F90` |
| `time_displaced` | steps of TAU_M; slot in `Prog/montecarlo/time_displaced/time_displaced_mod.F90` | `tau_m_mod.F90` |

Every call takes a walker group of any width. A GPU build offers one other variant per slot, the device engine
(`Prog/montecarlo/device/`), and no host variant beside it.

How to add a slot or variant: `docs/ai/readability/notes/slots.md`.

## Device memory

A walker group owns its device arrays (`dev_group_t` in `Prog/montecarlo/device/dev_group_mod.F90`); its Green functions are the
one mapped array `group%ctx%G`. Two groups share only the read-only tables of the model. A backend maps its own work space.
