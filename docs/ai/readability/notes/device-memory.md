# Device memory owner (ticket #21) - notes for #23 #25 #26 #28 #29 and later slot tickets

Branch `cm/dev/readability-21`. Code: `Libraries/accelerate/device_memory_mod.F90`.

## Rules (CI check `testsuite/Build.tests/check_device_memory.py`, job report_use_only)
- Every array the device path keeps on the device is declared in `device_memory_mod` and mapped there only:
  add the declaration + a `Dev_map_<group>` / `Dev_unmap_<group>` pair. The module that fills the host array
  allocates it, fills it, then calls the map routine (the map routine uploads with a counted Sync point).
- Every host <-> device copy: `call Sync_to_device('<why>', n, x)` / `Sync_to_host(...)`; `_r` for real(8), `_i` for
  default integer arrays. x is passed by sequence association: give the first element of a contiguous part
  (`G_d(1,1,nf)`, n = Ndim*Ndim), or the whole array with n = size(x). No generic name on purpose (a generic interface
  refuses element actuals); a wrong type is a compile error (gfortran: "Type mismatch in argument 'x'").
- No `!$omp target update` outside the owner (Prog/ and Libraries/), no `target enter/exit data` in Prog/, no
  `map(to|from|tofrom: arr(...))` of an array section on a kernel in Prog/ (scalars may be mapped). Backends may map
  their private workspaces but copy through Sync points too. Tests may map their own local arrays, never owner arrays.
- Why (KNOWN_ISSUES G14 on p2-18, T21-1 here): nvfortran 26.11 drops a `target update` of an array use-associated
  from another module when no target region of the updating module names it. The Sync routines update their
  explicit-shape dummy, found by address: no dependence on where the array is declared.
- Name the point after its reason ("G, before the measurement"); the same name in several places is one counter.

## Counting
- Phase set-up until the first `Sync_sweep()` (hook Device_load), then sweeps. Info file box
  "GPU INFO: host/device copies": `Bytes per sweep : N` (sweep bytes / sweeps) and one line per point.
- On GPU=host the copies are no-ops (OpenMP host fallback) but counted: CI sees the same numbers as a device would
  for the common code (backends add their own points).
- Replay test (`gpu_replay.py`): every "ok" case compares its bytes per sweep with `testsuite/GPU.tests/sync_bytes.json`
  for the build's backend (HOST from CI; ONEMKL/CUDA recorded by the #21 device gates). More bytes = FAILED. A new copy
  that is needed: run `gpu_replay.py ... --update-bytes` and commit the json with the reason in the message.
- Debug switch `sync_skip = "<point name>"` (debug namelist; harness env name ALF_SYNC_SKIP): the point skips its copy
  (still counted, box says how many). Case `stale-field` skips "field, after an accepted update": a device must
  reject it, GPU=host must stay inside the rule. Use it as the negative control of a new device path.
- Unit test `59-device-memory` (ctest device-memory-unit): counters, round trip of an owner array, sync_skip.
