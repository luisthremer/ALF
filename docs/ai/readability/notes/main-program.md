# Main program (#8 -> #9)
Owner chose version A on 2026-12-05 (recorded on luisthremer/ALF#8). Prototype: local branch
`cm/dev/readability-8-prototype` (commit 9eb2be92), files `prototypes/main/A/` (main.F90, qmc_init_mod.F90,
qmc_hooks_mod.F90) and `prototypes/main/COMPARE.md` (side notes: line numbers in the error messages change,
chunk_size_gb now set to 0 without MPI, Control_init still called twice). Read them with
`git show cm/dev/readability-8-prototype:prototypes/main/A/main.F90`.

## Built (#9, branch cm/dev/readability-9)
- `Prog/init/qmc_init_mod.F90`: `QMC_init(walkers, NBin_eff)`, `QMC_finalize(walkers, NBin_eff)`; module state
  `file_info` (protected, read by `Device_setup`), `file_git_info`, `chunk_size_gb`, `igroup`. All MPI/TEMPERING/PP/HDF5
  `#if` of the old main live here now.
- `Prog/montecarlo/qmc_hooks_mod.F90`: `Tempering_*` and `Device_*` one-line wrappers; a slot ticket that removes a
  GPU bracket deletes the matching `Device_*` wrapper and its call in main.F90.
- ctest `main-calls-only` (testsuite/Build.tests/main_calls_only.py) fails if main.F90 gets an `#if`, MPI or a set-up
  call back. Build.tests had no `enable_testing()` before (KNOWN_ISSUES BT1): its tests never ran until #9.
- Local S1 on the Mac: MPICH runs work with `mpiexec -iface lo0 -host localhost` (no firewall dialog); Tempering/PP
  S1 = `Scripts_and_Parameters_files/Start_Tempering` with 4 ranks. Copying code to melmac (scp) was refused by the
  permission classifier in the #9 session.
