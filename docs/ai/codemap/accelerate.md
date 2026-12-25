# ALF code map: accelerate layer, slots, device path (state after ticket #35, 2026-12-06)

Scope: how the algorithm reaches the hardware. Design: `GLOSSARY.md`, ADRs 0001 (slots), 0002 (backends by technology),
0003 (linalg below accelerate), 0004 (settings), 0007 (preprocessor switch classes), 0009 (correctness rule). Each folder has a
README with one line per file; this file gives the picture and the rules. There is no `Prog/gpu` folder any more:
the device variants sit next to the code they replace.

Walker groups (#31, done): every algorithm step takes a walker group (`walker_group_size` in the acceleration file,
default 1). The slot interfaces of `Libraries/accelerate/slots/` already carry a trailing walker dimension `nw`; the
Prog-type slots for stabilisation, time-displaced measurements and walker synchronisation also offer resident operations. The walker loop of
each step sits in one place (`slice_update_mod`, `slice_stabilise_mod`, `slice_measure_mod`, `tau_walk_mod`, `qmc_driver_mod`, `qmc_hooks_mod`) and calls the slot with one walker at a
time (nw = 1) unless a step supports batching. One slot call per group (#327): a variant that serves a group in one call says so where it is offered
(`takes_group = .true.` in `Propagate_slice_add`, `Local_update_add` or `Measure_add`). The wrap step of a group of several walkers (`Wrap_slice` in `slice_update_mod`) then
makes one call per slot and group (`Wrapgr_group`), if `Sweep_group_plan` allows it (both variants take a group, plain
vertex loop, vertices diagonal with a discrete field). Otherwise it keeps the loop. Each owner has its own replay
cursor, so replay can use the same host groups. The info file says which
(`walker_group_size > 1` only) and counts the slices done in one call. A group of one always runs the code of a single
walker. A run with `propagate_slice = noop` keeps the wrap loop. Equal-time measurement separately takes a
group when `measure` and `walker_sync` agree on group storage. For grouped host calls in a
`GPU=host` build set `gpu_disable = .true.`, `propagate_slice = "host"`, `Sequential_scheme = "standard_host"`,
`measure = "host"` and `walker_sync = "host"` in the acceleration file. Disabling the device alone leaves the
single-walker wrappers selected. Active device groups require the experimental resident schedule in section 4. Device kernels of one technology sit in
`Libraries/accelerate/backends/` and reach the device variants through the kernel table (#35, section 5).

## 1. The pieces

```
Prog/ (the algorithm, written once)          Libraries/accelerate/
  calls a slot (one indirect call)  ------>    slots/   interface + variant list of each slot
  offers its variants (<Slot>_add)             accelerate_mod   Accel_init, Accel_declare_slots, Accel_dispatch
  device variants: gpu_*_mod,                  device_memory_mod   every device array, Dev_map_*, Sync_to_*
   *_device_mod  (ALF_GPU builds)              config/  acceleration file, debug namelist, start-up checks
                                               backends/<technology>/   vendor code, la_* device variants
```

Start-up order (`QMC_init` -> `Setup_accel`, `Prog/init/qmc_setup_mod.F90`): the modules that hold variants call their
`*_declare_settings`/`*_add` routines; `Accel_init` installs the backend (`Backend_install`: device variants of the
`la_*` routines in the device table of `linalg_mod`, backend settings); `Accel_check` checks the acceleration file;
`Accel_dispatch` first calls `Accel_start` (the backend fills the kernel table, `Backend_start`; skipped with the debug
key `generic_kernels = .true.`), then fills every slot with the chosen variant (default: the device variant of the build,
else host).

## 2. Slots (one row per slot; acceleration file key in the first column)

Steps call slots with one walker at a time or pass the entire group to a variant that supports it
(#327, section 1). The local update and measurement slots take call-scoped `field_view_t` values
in the same order as G. A view refers to the fields, RNG, report and update work of one owner.
Measurements find their destination by logical ID. Never retain a view beyond its call or scatter.
The vertex-block variant passes the proposed value and field type directly to `Field_Phi` and
`Field_Gama`. Its shared buffers are bound to the serial device queue until completion.
Slots in `Libraries/accelerate/slots/` take the
group as a trailing array dimension (`nw`); a variant that serves one walker stops a call with `nw > 1` itself (RA1).
The Prog-type slots keep their individual entry points. The resident schedule checks the group entry points before use.

| Slot | Module | Host variant | Device variant (GPU builds) |
|---|---|---|---|
| `propagate_slice` | `Libraries/accelerate/slots/slot_propagate_mod.F90` | `Hop_mod` (`propagation/`) | `openmp_offload`: `propagation/gpu_wrap_mod.F90` |
| `measure` | `.../slots/slot_measure_mod.F90` | `observables/measure_mod.F90` | `observables/gpu_measure_mod.F90` (evaluates the model's plan of `Predefined_Obs` helper calls) |
| `local_update` (key `Sequential_scheme`) | `.../slots/slot_local_update_mod.F90` | `standard`: `update/local/upgrade_mod.F90`; `delayed`, `submatrix`, `auto`: `update/local/lowrank_update_mod.F90`; in a GPU build these are named `standard_host`, ... | `update/local/gpu_update_mod.F90`, `gpu_lowrank_mod.F90`, `gpu_vxblock_mod.F90` (vertex blocks, optional op `Local_pass`) |
| `stab_scheme` | `montecarlo/stabilisation/stabilisation_mod.F90` (Prog types) | `householder_qr/householder_qr_mod.F90` | `householder_qr/householder_qr_device_mod.F90`, `gpu_stab_mod.F90` |
| `time_displaced` | `montecarlo/time_displaced/time_displaced_mod.F90` (Prog types) | `tau_m_mod.F90` | `time_displaced/gpu_tau_mod.F90` |
| `langevin_forces` | `montecarlo/update/continuous/slot_forces_mod.F90` | `Langevin_HMC_mod.F90` | `update/continuous/gpu_langevin_mod.F90` |
| `walker_sync` | `montecarlo/slot_walker_sync_mod.F90` | no copies (same module) | `gpu_langevin_mod.F90` |

Paths without a prefix are under `Prog/`. The device variants are written once for every GPU build: they contain no
technology switch; where a backend has its own form of a kernel, the variant calls it through the kernel table
(`if (associated(kn_<name>)) ...`, `Libraries/accelerate/accel_kernels_mod.F90`) and otherwise runs its generic OpenMP
body. A compiler capability is a macro of `Libraries/accelerate/omp_capabilities.inc` (`OMP_DEV_ALLOC`, ADR 0007).
Ops of `walker_sync`: `Walker_to_host`, `Walker_to_device`, the host sweep
points (`host_sweep`) and the points of the sweep before a host reader of G (`sync_g`, points `SYNC_G_*`). Slots whose
arguments are Prog types live in `Prog/`, the others in `Libraries/accelerate/slots/`. `cgr_phase` is a setting of the
stabilisation, not a slot. How to add a slot or variant: `docs/ai/readability/notes/slots.md`; for a trial variant
`docs/ai/EXPERIMENT_PROTOCOL.md`.

## 3. The program variant for ALF_GPU: `Prog/montecarlo/device_path_mod.F90`

The one module of `Prog/` that tests `ALF_GPU` for the algorithm's benefit (ADR 0007; the other device modules are
whole-file device code). It offers the device variants of the slots, sets up and releases the device state
(`Device_declare_*`, `Device_setup`, `Device_setup_stack`, `Device_finalize_walkers`), moves walkers in and out
(`Device_walker_store`, `Device_walker_load`) and flushes the device observables (`Device_obs_flush`). Without a device path it does nothing. `qmc_hooks_mod.F90` keeps the one-line wrappers `main.F90`
calls (`Device_setup`, `_upload`, `_load`, `_store`, `_host_sweep`, `_obs_flush`; `Tempering_*`). `gpu_state_mod.F90` is the device mirror of the model and walker data (declared and mapped
by `device_memory_mod`). What a backend cannot do is a limit it declares (`Accel_declare_limit`: `device_required`,
`walkers`, `stab3`, `global_tau`, `dimer_corr`, `philox`, `philox_builds`, `philox_individual`, `walkers_builds`, `walkers_plain`); the device modules ask `Accel_limit(<feature>)`, never the technology.
CI: `check_vendor_names.py` lists the modules allowed to test `ALF_GPU` (`DEVICE_MODULES`).

## 4. Device memory and synchronisation

`Libraries/accelerate/device_memory_mod.F90` owns every device array (`Dev_map_<group>` / `Dev_unmap_<group>`); every copy
is `Sync_to_device` / `Sync_to_host` with a name that says why; bytes per sweep and point are printed in the info file.
Never `target update` or `target enter/exit data` in `Prog/` (KNOWN_ISSUES G14). Notes: `docs/ai/readability/notes/device-memory.md`.

### Resident walker groups

For the experimental finite-temperature sweep, use a serial device build with the default UDV
layout. Set `N_walkers` in the simulation parameters and choose a width larger than one that
divides this count. Four walkers can run in two groups of two with this acceleration file.

```fortran
&ACCEL
  allow_experimental = .true.
  gpu_resident = .true.
  walker_group_size = 2
  Sequential_scheme = "standard"
  coverage_strict = .true.
/
```

`gpu_resident` defaults to false. Leave it off at width one for individual device work.
`gpu_execution_mod` checks the selected variants and the actual operator and observable plans before
the first sweep. Use static checkerboard hopping or a single full dense operator with identity site
order, sequential discrete diagonal rank-one updates, and observables implemented by the grouped
helpers. With no interaction vertices the group still propagates and measures, with zero local updates.
Both `Ltau=0` and `Ltau=1` use the same per-owner bin destinations. Projector, non-default
stabilisation, low-rank and mixed updates, vertex-block execution, `gpu_hopd`, the individual slot
timers and unsupported device backends are outside this route. A failed check ends the run.
`GPU=host` exercises the schedule on the initial OpenMP device with host linear algebra.

`Resident_plan` accounts for the shared tables, persistent state and observables for **all** owners,
plus work for the active width and backend scratch. `Dev_resident_map` checks 80% of free device
memory after context creation. On the initial device the budget is an arithmetic bound.
`Execution_upload` publishes each owner's Green function, fields, phase and stack once. The
physical position is `1 + logical_id - first_id` within one parameter group. The first flavour
of position `i` is `1 + (i-1)*N_FL`, and the stack uses `N_FL_eff` in the same formula.
The prepared draw storage belongs to that position. The legacy stream, proposals, acceptance
and replay decisions stay with the host walker. A decision updates the host field and the
corresponding device lane. Checkpoints consume the current fields and random stream.
The old host Green matrices and factors stay invalid during a resident sweep.

`Dev_resident_begin` validates the range and its generation. `Walker_sync_group` checks the
locked members before a reader. `Dev_resident_end` waits for target tasks and the backend queue.
Only then can another group reuse scratch. Flush the raw bin once before pooling in logical ID
order. Teardown releases the observable tables and the complete set of mapped ranges.

Read the plan and the final rows together. `GPU work` counts slice products, local ratios or
vertex-block passes, stabilisation steps, equal-time samples, time-displaced passes and samples.
A grouped call counts once. `width` gives the number of walkers it covers and `offload_width`
is zero for initial-device execution or inactive work. The separate assistance column uses
the coverage declarations. Host pivot ordering, scalar accumulation, decision work and bin
output appear in the coverage or copy tables. The copy table separates setup from sweeps
and counts explicit transfers by reason. `GPU mapped reductions` gives the logical payload
in each direction of the individual observable and precision scalar reductions after setup.
These OpenMP maps are separate from the explicit transfers. A compiler can initialise
a reduction on the device or pass values with the kernel arguments. Use a trace to
measure actual traffic, including launch arguments and the runtime's own copies.
Require a clean exit and one `FIN TIME` in addition to the teardown report.

Run the [resident checks](build.md#checking-resident-walker-groups) for the intended build.
For larger lattices compare a short trajectory with the host variant and its half-wrap control.
Equal checkpoints alone cannot establish numerical agreement. In particular, see
[G7 and G9](../../KNOWN_ISSUES.md#resident-precision) for a cold-start Hubbard example with
matching decisions and out-of-tolerance proposal weights and observables.

### Width-one walker ownership

`walker%device%g` is the explicit `G_mirror_t` for one walker's host `GR`. `G_d` is mapped once.
Host and device validity are recorded separately for each flavour. `Walker_sync_g` selects the wrap
operand before the vertex loop. A write invalidates the other copy. A host reader uses `gpu_g_host`
after the real update flush. Its `fetch` checks pending work first and counts each stale computed
flavour it downloads. A successful synchronous mapped download completes prior G accesses on this
path. If there is no download, an outstanding reader still requires an explicit wait. A skipped
download never publishes a valid result. Solver status checks remain at stabilisation and tau end.

`Device_setup_stack` prepares host QR and determinant work for each walker. The device UDV stacks,
scratch matrices and staging matrices are shared while exactly one walker holds the mapping. Their addresses stay fixed. For multiple walkers, `gpu_walker_store` first checks the
completed host sweep or tau pass and the empty low-rank state. It completes G work and copies
the values to that walker's `wk_c` and `wk_r` slots before parking the mirror. The per-flavour
validity, including determinant validity, stays with the walker. `gpu_walker_load` consumes the
slot's generation once before restoring its values. Retirement invalidates each remaining
reservation after the last reader. Unmapping with a live reservation is an error.

The explicit workspace carries the temporary MALA host sweep selection. Runtime variant choices,
the model tables and the recorded device measurement plan remain common to the run. The two
measurement variants reserve and release the supplied `Measure_workspace` around every call.
Only the Symm host variant uses its prepared matrices, one for equal time or four for a tau pass.
The symmetrised G00 cache on the device is valid only between consecutive measurements of
the same pass without an intervening stabilisation.

### Observable recording and bin completion

The measurement plan is recorded with a zeroed disposable set. The plan resolves each borrowed target
to its channel within the corresponding family and drops the pointer before releasing the set.
During a width-one call, immediate model contributions and counts go to that walker's host set.
Deferred correlations, backgrounds and local values occupy disjoint ranges of `acc`, `acc0`, `tacc`,
`tacc0` and `ob_vacc`. These ranges survive walker switches. Each active pool is checked before
allocation. `gpu_measure_pool_bytes` counts one copy including padding. Allow for both host and device
copies plus the shared plan, recording scratch and transform buffers.

At bin end, `gpu_measure_flush` synchronises the mapped pools, adds each range to its owner once
and returns zeroed buffers to the device. Only then may the model combine the raw contributions
for output. No change to device group width or backend eligibility follows from this storage layout.

## 5. Backends (`Libraries/accelerate/backends/<technology>/`)

| Folder | `configure.sh` | Content |
|---|---|---|
| Folder | `configure.sh` | Content | Kernel table |
|---|---|---|---|
| `host/` | `GPU=none`, `GPU=host` | installs nothing; CPU vertex-block kernel (`alf_vxb_host.cpp`), MKL helper (`fakeintel.c`) | empty |
| `shared/` | all | vertex kernel body `alf_vxb_body.h` and its Fortran interface `alf_vxb_mod.F90` | - |
| `openmp_offload/` | `GPU=offload` | `la_*` in OpenMP offload directives (`linalg_offload_mod.F90`: grouped cores, a single call is a group of one; QR behind `qr_factor_core` and `qr_apply_core`); compiled in `GPU=host` too, for its unit test `linalg-offload` | empty |
| `cuda/` | `GPU=nvidia` | cuBLAS/cuSOLVER `la_*` (`linalg_cuda_mod.F90`), vertex kernel | `vxb_stream` |
| `hip/` | `GPU=amd` | hipBLAS/hipSOLVER `la_*`, HIP kernels (`alf_hipk_mod.F90`), OpenMP forms (`hip_omp_kernels_mod.F90`), QR (compile and unit tests only in CI) | 34 HIP kernels; `tcorr`, `lu_rhs` |
| `sycl_onemkl/` | `GPU=intel` | oneMKL `la_*`, SYCL kernels (`sycl_kernels_mod.F90`, `alfsb_mod.F90`), vertex kernel | `corr`, `blk_*` (provisional), `vxb_init` |

Each has `accel_backend_<technology>_mod.F90` (module `accel_backend_mod`, `Backend_install`, `Backend_start`); a build
compiles one. `Backend_install` installs the `la_*` variants, the backend's settings, label (`Accel_set_backend_label`),
limits and moved environment variables (`Debug_declare_env`); `Backend_start` fills the kernel table (how to add a kernel:
`Libraries/accelerate/README.md`). Vendor names appear only here (CI `check_vendor_names.py`). Its ALLOW list keeps three
compiler work-arounds of host code (nvfortran protected arrays in `Hamiltonian_main_mod.F90`, ifort 19 assignment in
`udv_state_mod.F90`), each with reason and compiler version; `check_gpu_model_free.py` keeps KONDO/TV in
`gpu_vxblock_mod.F90` for the speed phase. Technology folders are named after the technology, never
after a vendor or machine (ADR 0002).

## 6. Settings and debug switches

`Libraries/accelerate/config/`: acceleration file (`Accel_file` in `&VAR_QMC`, `accel_config_mod.F90`), debug namelist
(`Debug_file`, `debug_config_mod.F90`, debug build only), the only reader of environment variables. Machine files
`Scripts_and_Parameters_files/Accel_<machine>`. Debug-only modules in `Prog/debug/`: `replay_mod.F90` (record/replay of
accept/reject decisions, the device replay gate S2), `Trace_updates_mod.F90`, `gpu_uprof_mod.F90`. Notes: `settings.md`,
`debug.md`, `replay.md` in `docs/ai/readability/notes/`.

## 7. Checks that guard this layer (all in `testsuite/Build.tests/`, run in CI job `report_use_only` unless noted)

`check_library_layers.py` (direction, vendor files only in backends), `check_accel_settings.py` (declared setting is read),
`check_env_reads.py`, `check_device_memory.py`, `check_gpu_model_free.py` (no model name in GPU code), `check_vendor_names.py`
(no vendor name, technology switch or `ALF_GPU` outside the allowed places; shrink-only ALLOW). ctest-only: `main-calls-only`,
`platform-blocks`, `variant-blocks`. `strict_s1.py`: CI job `strict_s1`, the strict-flag bitwise comparison with the parent
commit (ADR 0009); on a merge commit it can print `DIFF info` when slot additions add lines to the info file, which is not a
change of numbers. Device gates (S2 replay on SuperMUC, A30, MI210 compile): `docs/ai/readability/DEVICE_GATE_REPLAY.md`.
