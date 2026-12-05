# accelerate

How the hardware is reached (ADR 0001, 0002): the interface module, the dispatcher, the acceleration settings and one
backend folder per technology (folders are named after technologies, never after vendors or machines). Nothing in
`common/` or `linalg/` uses it (CI check `testsuite/Build.tests/check_library_layers.py`).

| File or folder | Content |
|---|---|
| `accelerate_mod.F90` | the interface module the simulation uses: `Accel_init` (installs the variants of the build's backend, called by `Setup_accel`), `Accel_backend` (technology of the build), the slots (re-exported), `Accel_declare_slots`, `Accel_dispatch` (the dispatcher of the slots) |
| `slots/` | the slots of the algorithm steps: one module per slot (`slot_<step>_mod.F90`: interface, procedure pointer, variant list), the shared variant list `accel_slot_mod.F90` |
| `config/` | the acceleration settings: declarations, acceleration file, start-up checks, GPU INFO box (ADR 0004) |
| `backends/host/` | host reference (`GPU=none`, `GPU=host`): installs nothing; native vertex-block kernel on the CPU, the CPU MKL helper |
| `backends/shared/` | the one fused vertex kernel body and its Fortran interface, used by host, cuda and sycl_onemkl |
| `backends/cuda/` | cuBLAS/cuSOLVER `la_*` variants, CUDA vertex kernel (`GPU=nvidia`) |
| `backends/hip/` | hipBLAS/hipSOLVER `la_*` variants, HIP kernels and QR (`GPU=amd`) |
| `backends/sycl_onemkl/` | oneMKL `la_*` variants, SYCL vertex kernel and blocks (`GPU=intel`) |

## Backends and dispatch

One build compiles one technology set (`configure.sh GPU=...`). Each backend has one file
`accel_backend_<technology>_mod.F90` that provides the module `accel_backend_mod` (`Backend_install`, `BACKEND_NAME`);
`Libraries/Modules/Makefile` compiles the one of the build. `Accel_init` calls its `Backend_install`, which installs the
backend's device variants of the `la_*` building blocks in the device table of `linalg_mod` (`la_set_device`). A
`la_*` routine asks its device variant first; the variant returns `.true.` when it ran on the device (operands mapped
there), else `linalg_mod` makes the host call. A new device variant of a `la_*` routine: an adapter function in the
backend's `accel_backend_<technology>_mod.F90` with the interface `la_dev_<name>_if` of `linalg_mod`, set in its
`Backend_install`. A backend's own settings (HIP: `hip_qr`, `hip_async`) are declared in its `Backend_install` too, so
`Accel_init` comes before `Accel_check` and no `#if` on the technology is needed in `Prog/`.

## Slots

The algorithm reaches the hardware through one slot per algorithm step (ADR 0001). A slot is a procedure pointer with
an abstract interface in `slots/slot_<step>_mod.F90`, re-exported by `accelerate_mod`; the algorithm calls it (one
indirect call). Each variant offers itself with `<Slot>_add(name, proc, status, on_device)` from the declare routine of
the module that holds its code (called by `Setup_accel`); `Accel_declare_slots` declares every slot and its variants,
`Accel_check` checks the acceleration file, `Accel_dispatch` fills every slot with the chosen variant (default: the
build's device variant, else host). Slots today:

| Slot (acceleration file key) | Step | Variants |
|---|---|---|
| `propagate_slice` | G through the hopping of one time slice (WRAPGRUP, WRAPGRDO, Langevin force pass) | `host` (`Prog/montecarlo/propagation/Hop_mod.F90`), `openmp_offload` (`Prog/gpu/gpu_wrap_mod.F90`, GPU builds) |
| `measure` | equal-time (`Measure_eq`) and time-displaced (`Measure_tau`) measurements of a walker group: Symm, reconstruction, the model's `Obser`/`ObserT` (sweeps, TAU_M, TAU_P, Langevin force pass) | `host` (`Prog/observables/measure_mod.F90`) |
| `stab_scheme` (the scheme; its variant: default of the scheme) | stabilise at a stabilisation slice (sweeps); slot and dispatcher in `Prog/montecarlo/stabilisation/stabilisation_mod.F90`, because its arguments are Prog types | scheme `householder_qr`, variant `host` (`Prog/montecarlo/stabilisation/householder_qr/householder_qr_mod.F90`) |
| `local_update` (key `Sequential_scheme`) | the local update of one vertex: wrap, ratio, accept, flush (WRAPGRUP, WRAPGRDO, global tau moves; the decision is `Upgrade2`) | `standard` (`Prog/montecarlo/update/local/upgrade_mod.F90`), `delayed`, `submatrix`, `auto` (`Prog/montecarlo/update/local/lowrank_update_mod.F90`) |

Variants that read model data (hopping tables, operators) stay next to that data in `Prog/` until the model data reaches
them through the walker group; the other steps (update, stabilise, time-displaced step, measure) get their slots with
tickets #21-#28. How to add a slot or variant: `docs/ai/readability/notes/slots.md`.
