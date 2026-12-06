# ALF code map — index

Written from a full read of the code at `Code-modularity` `af22b976` (2026-11-25); the layout, slot, accelerate and device
parts were brought up to date for the readability project (spec luisthremer/ALF#2) by ticket #33, state of
`cm/dev/readability-integrate` after #30 (2026-12-06). Line numbers (`file:N`) in the engine and model files are for the old
commit; search for the routine name instead. Every folder under `Prog/` and `Libraries/` has a README with one line per file:
that is the first place to look for where a file is.

| Part | File | Covers |
|---|---|---|
| QMC engine | [`codemap/engine.md`](codemap/engine.md) | `main`, `qmc_walker/sweep/driver/setup_mod`, `Wrapgr_mod`, `upgrade_mod`, wraps, CGR, UDV, `tau_m/tau_p`, global moves, Langevin/HMC/MALA, `control_mod`; call graph of one run; who owns which data; where a local-update scheme plugs in |
| Accelerate layer, slots, device path | [`codemap/accelerate.md`](codemap/accelerate.md) | the slots and their variants (host and device), `Libraries/accelerate` (`accelerate_mod`, `slots/`, `device_memory_mod`, `config/`, `backends/<technology>/`), `device_path_mod`, `walker_sync`, settings and debug switches, the CI checks that guard the layer |
| Models and libraries | [`codemap/model.md`](codemap/model.md) | `Hamiltonian_main` (protected state, `ham_base` bindings), the Hamiltonian submodules and their build glue, `Operator`, `Fields`, hopping types, `Predefined_*`, observables, `QMC_runtime_var`, `Libraries/Modules` (`comm_mod`, `linalg_mod`, …); how to add a model or a run-time parameter |
| Build, tests, CI | [`codemap/build.md`](codemap/build.md) | `configure.sh` switches, make targets, ctest, the "bitwise identical" procedure, every CI job, the coding conventions with their commit evidence, commit style |

## The run in ten lines

```
main.F90
 ├─ QMC_init (qmc_init_mod): MPI, groups, info file; Setup_model / Setup_walker_fields / Setup_update_schemes (qmc_setup_mod)
 ├─ Walker_alloc, Walker_init_stack, Walker_init_GR     (qmc_walker_mod) G and UDV stacks at slice 0
 └─ loop bins → loop sweeps
     ├─ Sweep_up   (qmc_sweep_mod): for ntau = 0..Ltrot-1
     │    WRAPGRUP (Wrapgr_mod): hopping wrap, then per vertex n: Local_wrap, propose,
     │             Upgrade2 (slot local_update: standard/delayed/submatrix; device variants in GPU builds), Local_wrap; then global-τ moves
     │    (every algorithm step above is a call through a slot: codemap/accelerate.md; GPU builds: device_path_mod)
     │    at stabilisation slices: Stabilise (stabilisation_mod: slot of the stab_scheme; householder_qr host variant
     │             = WRAPUR + storage swap + CGR), then the precision guard and the phase
     │    equal-time measurements (ham%Obser)
     ├─ Sweep_down (qmc_sweep_mod): ntau = Ltrot..1, WRAPGRDO, WRAPUL, time-displaced (TAU_M/Tau_p)
     └─ Langevin / HMC / MALA (qmc_driver_mod), global moves and tempering (Global_mod)
```

## Not covered here

- `Analysis/` (`jackknife/`, `maxent/`, `scripts/`; binaries `ana.out` etc. stay in `Analysis/`; see `Analysis/README.md`) — read its sources when needed.
- `Prog/Hamiltonians/Not_supported/` — not built.
- Vendor kernel sources (CUDA, HIP, SYCL) — listed per backend in `Libraries/accelerate/backends/*/README.md`; their call interfaces are in [`codemap/accelerate.md`](codemap/accelerate.md).

## How to refresh

When a phase changes many modules: let four readers (engine / accelerate / models+libraries / build+CI) each
read their part in full and rewrite their file; keep the same section headings; update the state line
at the top of each file and in this index.
