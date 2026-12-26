# ALF code map: accelerate layer, slots, device engine

Scope: how the algorithm reaches the hardware. Design: `GLOSSARY.md`, ADRs 0001 (slots), 0002 (backends by technology),
0003 (linalg below accelerate), 0004 (settings), 0007 (preprocessor switch classes), 0009 (correctness rule), 0018 (one
sweep). Each folder has a README with one line per file; this file gives the picture and the rules. There is no `Prog/gpu`
folder.

Walker groups: every algorithm step takes a walker group of any width (`walker_group_size` in the acceleration file,
default: all walkers of the process; it must divide `N_walkers`); one walker is a group of one. `qmc_group_mod`
(`walker_group_t`) joins the walkers to their context (`group_ctx_t`), whose array `group%ctx%G(n,n,nfl,nw)` is the one
home of their Green functions. The shell is the same in a CPU and a GPU build; in a GPU build the array is mapped to the
device and the slots point to the device engine. In a GPU build the groups of a process can advance at the same time, one
host thread per group (`group_schedule_mod`, setting `independent_groups`); the info file says why if they advance in turn.

## 1. The pieces

```
Prog/ (the algorithm, written once)          Libraries/accelerate/
  calls a slot (one indirect call)  ------>    slots/   interface + variant list of a slot
  offers its variants (<Slot>_add)             accelerate_mod   Accel_init, Accel_declare_slots, Accel_dispatch
  device engine: Prog/montecarlo/device/       group_ctx_mod    the group context
   (ALF_GPU builds)                            device_memory_mod   map and copy of device arrays
                                               config/  acceleration file, debug namelist, start-up checks
                                               backends/<technology>/   la_* device variants
```

Start-up order (`Setup_accel`, `Prog/init/qmc_setup_mod.F90`): `Accel_init` installs the backend (`Backend_install`: the
device variants of the `la_*` routines in the device table of `linalg_mod`); the variants offer themselves, in a GPU build
`Device_declare` (the engine), in a CPU build the `*_declare_settings` routines of the host code; the slots are declared;
`Accel_check` checks the acceleration file; `Accel_dispatch` calls `Accel_start` (an offload build whose target regions
would run on the host stops) and fills every slot with the chosen variant.

## 2. Slots (one row per slot; acceleration file key in the first column)

A CPU build offers the host variants, a GPU build only the variants of the device engine (named `openmp_offload`).

| Slot | Module | Host variant | Device variant |
|---|---|---|---|
| `propagate_slice` | `Libraries/accelerate/slots/slot_propagate_mod.F90` | `propagation/Hop_mod.F90` (also experimental `noop`) | `device/dev_update_mod.F90`, `dev_hop_mod.F90` |
| `measure` | `Libraries/accelerate/slots/slot_measure_mod.F90` | `observables/measure_mod.F90` | `device/dev_measure_mod.F90` |
| `local_update` (key `Sequential_scheme`) | `Libraries/accelerate/slots/slot_local_update_mod.F90` | `standard`: `update/local/upgrade_mod.F90`; `delayed`, `submatrix`, `auto`: `update/local/lowrank_update_mod.F90` | `device/dev_update_mod.F90`, `dev_tile_mod.F90`; the four names stand for one block update |
| `stab_scheme` | `montecarlo/stabilisation/stabilisation_mod.F90` | `stabilisation/householder_qr/householder_qr_mod.F90` | `device/dev_engine_mod.F90` (`Engine_stabilise`), `dev_stack_mod.F90` |
| `time_displaced` | `montecarlo/time_displaced/time_displaced_mod.F90` | `time_displaced/tau_m_mod.F90` | `device/dev_tau_mod.F90` |
| `langevin_forces` | `montecarlo/update/continuous/slot_forces_mod.F90` | `update/continuous/Langevin_HMC_mod.F90`, `sweep/stack_rebuild_mod.F90` | `device/dev_update_mod.F90` |

Paths without a prefix are under `Prog/` (`device/` = `Prog/montecarlo/device/`). Slots whose arguments are Prog types
live in `Prog/`, the others in `Libraries/accelerate/slots/`. `cgr_phase` is a setting of the stabilisation, not a slot.
The local-update slot also has the optional block operation (`Local_block`), by which the engine decides a whole run of
vertices in one call. How to add a slot or variant: `docs/ai/readability/notes/slots.md`; for a trial variant
`docs/ai/EXPERIMENT_PROTOCOL.md`.

## 3. The program variant for ALF_GPU: `Prog/montecarlo/device_path_mod.F90`

The one module of `Prog/` outside the engine that tests `ALF_GPU` (ADR 0007): `Device_declare` (the engine's variants),
`Device_start` and `Device_finish` (state of the walker groups on the device), `Device_bin` (observables summed on the
device, once per bin) and the timers of the shell trace. Without `ALF_GPU` they do nothing. `main.F90` reaches it through
`qmc_hooks_mod.F90` (`Engine_begin`, `Engine_end`, `Flush_diagnostics`). CI: `check_vendor_names.py` lists the modules
allowed to test `ALF_GPU` (`DEVICE_MODULES`).

The engine (`Prog/montecarlo/device/`, one line per file in its README) is generic OpenMP target code without a vendor
library and names no model. Each group has its own `dev_group_t`; the tables of the model (`dev_model`) are shared and
read only. What a model measures is the recorded plan of its `Predefined_Obs` helper calls (`dev_obs_plan_mod`); a model
that reads G outside the helpers is evaluated on the host with G copied once per measured slice (host-assisted in the
DEVICE COVERAGE box). The decisions of a block are made on the device if the model declares `S0_slice_local` and the
flavours that are not computed follow from computed ones, else on the host from the tile of the block.

## 4. Device memory and synchronisation

A walker group owns its device arrays (`dev_group_t`); its Green functions are the mapped array `group%ctx%G`. Mapping and
copies go through `Libraries/accelerate/device_memory_mod.F90` (`Dev_map_*`, `Dev_put_*`, `Dev_get_*`, `Sync_to_*`).
Never `!$omp target update` or `target enter/exit data` in `Prog/` (KNOWN_ISSUES G14). The host reads device results at
fixed places of the engine: the matrices of a host decision or measurement, the determinant phases and checks of a
stabilisation, and the observable sums at the end of a bin. A device array of a group is reached through the logical ID of
its lanes (`Dev_find`). Notes: `docs/ai/readability/notes/device-memory.md`.

## 5. Backends (`Libraries/accelerate/backends/<technology>/`)

| Folder | `configure.sh` | Content |
|---|---|---|
| `host/` | `GPU=none`, `GPU=host` | installs nothing; MKL helper (`fakeintel.c`) |
| `openmp_offload/` | `GPU=offload` | `la_*` in OpenMP offload directives (`linalg_offload_mod.F90`, also the base of the three vendor backends); compiled in `GPU=host` for its unit test `linalg-offload` |
| `cuda/` | `GPU=nvidia` | the table of `openmp_offload` with the matrix product of cuBLAS for large products |
| `hip/` | `GPU=amd` | the same with rocBLAS |
| `sycl_onemkl/` | `GPU=intel` | the same with oneMKL |
| `shared/` | tests only | the rules of a local update for C++ (`vertex_rules.h`) |

Each technology folder has `accel_backend_<technology>_mod.F90` (module `accel_backend_mod`, `Backend_install`,
`BACKEND_NAME`); a build compiles one. `Backend_install` installs the device table and names the backend
(`Accel_set_backend_label`). A backend can declare what it cannot run (`Accel_declare_limit`, asked with `Accel_limit`);
none does. Vendor names appear only here (CI `check_vendor_names.py`). Its ALLOW list keeps three compiler work-arounds of
host code (nvfortran protected arrays in `Hamiltonian_main_mod.F90`, ifort 19 assignment in `udv_state_mod.F90`), each
with reason and compiler version. Technology folders are named after the technology, never after a vendor or machine
(ADR 0002).

## 6. Settings and debug switches

`Libraries/accelerate/config/`: acceleration file (`Accel_file` in `&VAR_QMC`, `accel_config_mod.F90`), debug namelist
(`Debug_file`, `debug_config_mod.F90`, debug build only), the only reader of environment variables. Machine files
`Scripts_and_Parameters_files/Accel_<machine>`. Debug-only modules in `Prog/debug/`: `replay_mod.F90` (record/replay of
accept/reject decisions, the device replay gate S2), `Trace_updates_mod.F90`. Notes: `settings.md`, `debug.md`,
`replay.md` in `docs/ai/readability/notes/`.

## 7. Checks that guard this layer (all in `testsuite/Build.tests/`, run in CI job `report_use_only` unless noted)

`check_library_layers.py` (direction, vendor files only in backends), `check_accel_settings.py` (declared setting is read),
`check_env_reads.py`, `check_device_memory.py`, `check_gpu_model_free.py` (no model name in GPU code), `check_vendor_names.py`
(no vendor name, technology switch or `ALF_GPU` outside the allowed places; shrink-only ALLOW). ctest-only: `main-calls-only`,
`platform-blocks`, `variant-blocks`. `strict_s1.py`: CI job `strict_s1`, the strict-flag bitwise comparison with the parent
commit (ADR 0009); on a merge commit it can print `DIFF info` when slot additions add lines to the info file, which is not a
change of numbers. Device gates (S2 replay on SuperMUC, A30, MI210 compile): `docs/ai/readability/DEVICE_GATE_REPLAY.md`.
