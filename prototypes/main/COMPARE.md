# Main program: prototype A vs prototype B (ticket luisthremer/ALF#8)

Throwaway prototypes for ADR 0008; this branch is not merged. Both keep the bin, sweep and walker loops in
`main.F90`, with one or two comments per section, and have no `#if` in `main.F90`. To try one, copy its `.F90`
files into `Prog/` and add the extra modules to `SRCS` in `Prog/Makefile`, before `main.F90`.

| | Today `Prog/main.F90` | A: every call inline | B: one call per physics step |
|---|---|---|---|
| Files | main | `A/main.F90`, `A/qmc_init_mod.F90`, `A/qmc_hooks_mod.F90` | `B/main.F90`, `B/qmc_init_mod.F90`, `B/qmc_step_mod.F90` |
| `main.F90` lines (total / code without comments or blank lines) | 501 / 298 | 130 / 85 | 70 / 33 |
| `#if` blocks in `main.F90` | 33 | 0 | 0 |
| Stays inline in main | everything | Initial walker set-up (`Walker_alloc`, `Walker_init_stack`, `Walker_init_GR`) and the second `Control_init`; `Init_obs`/`Pr_obs`; `Walker_activate`/`Walker_deactivate`; the `If (Global_moves)` around `Global_Updates`; the Langevin/HMC/MALA choice; `If (Sequential)` around `Sweep_up` and `Sweep_down`; the configuration-output loop; the CPU_MAX truncation | Only the loops and one call per step: `Bin_open`, `Walker_enter`, `Tempering_exchange`, `Global_update`, `Continuous_update`, `Sequential_sweep`, `Walker_leave`, `Bin_close`, `Write_configurations`, `Time_is_up` |
| Moves to the init module (`QMC_init`, `QMC_finalize`) | n/a | MPI init/finalize, RUNNING lock, tempering checks, group communicators, shared memory, entanglement replicas, info files, parameters, model, fields, HDF5 file, observables, walker layout, update schemes, `Write_info_parameters`; all the clean-up | the same as A, plus the initial walker set-up and the second `Control_init` |
| Second module | n/a | `qmc_hooks_mod`: 11 one-line wrappers (`Tempering_*`, `Device_*`), each empty unless TEMPERING or ALF_GPU is built | `qmc_step_mod`: 10 step routines, each holding its switch condition, its tempering and GPU brackets and its calls |
| Where today's 33 `#if` went | n/a | 19 in `qmc_init_mod` (MPI 9, TEMPERING/PP 6, HDF5 2, GPU 2), 13 in `qmc_hooks_mod` (TEMPERING 4, GPU 9) | 21 in `qmc_init_mod`, 15 in `qmc_step_mod` |
| Where they go in the final form (ADR 0007) | | MPI into `comm_mod` (init, finalize, abort, split); TEMPERING/PP into `Global_mod`; HDF5 into the io adapter; GPU into the GPU adapter. A's `qmc_hooks_mod` dissolves into those modules. | the same; but `qmc_step_mod` remains as a module of its own, because it holds the step logic |
| What a reader of main sees | | every routine the algorithm calls and every switch (`Global_moves`, `Update_scheme`, `Sequential`); also 9 `Device_*` hook calls that do nothing on the CPU | the order of the physics steps; to see what a step calls and when it is skipped, open `qmc_step_mod` |
| Builds against today's code (gfortran 16, macOS) | yes | noMPI yes; Tempering (MPI) yes; noMPI GPU=host yes | noMPI yes; Tempering (MPI) yes; noMPI GPU=host yes |
| Short run `Scripts_and_Parameters_files/Start` (Nbin 3, Nsweep 5, noMPI) | reference | all output files byte-identical to the reference; `info` differs only in time, CPU time and the git hash (`-dirty`) | the same as A |
| Not run | | MPI/Tempering runs, GPU=host runs, STAB3/LOG builds, ctest | the same |
| Risks | | The `Device_*` calls are GPU plumbing in the algorithm's view: once the GPU follows the host algorithm (slots, ADR 0001) they should disappear, and until then they are noise. `file_info` is exported from the init module only for `Device_setup`. | Hides the switch conditions: `Global_update` returns early when the update is off. This is close to the `Run_bin` design that ADR 0008 rejected, one level down. `qmc_step_mod` becomes a second place for algorithm logic and goes against "main: calls only, no logic" from the other side. |
| Both | | `__LINE__` in the moved `Terminate_on_error` calls changes (only error text). `chunk_size_gb` is now set to 0 without MPI (it was undefined before but only printed with MPI, so the output is unchanged). `Control_init` is still called twice, as today. | |

**Recommendation:** Take A. The reader opens `main.F90` to see the algorithm (ADR 0008), and A shows every routine that runs and every switch in 85 code lines; it gets shorter as the slot work removes the `Device_*` hooks (B's `Walker_enter`/`Walker_leave` pair could be kept to fold the walker swap).
