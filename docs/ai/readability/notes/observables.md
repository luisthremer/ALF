# Predefined observables split (ticket #12, branch cm/dev/readability-12) - notes for #13

- New folder `Prog/model/predefined_obs/`: modules `Predefined_Obs_{Green,SpinSUN,SpinMz,Den,Int,Entanglement,Dimer}`
  (files `..._mod.F90`). `Prog/model/Predefined_Obs_mod.F90` is now only `Use X, only: ...` lists (CI forbids bare
  USE in Prog/ outside Hamiltonians). Routine bodies are byte-identical copies (comment blocks too); only `__FILE__`
  in error messages differs. `Cotunneling_dimer_obs.F90` was git-moved to `Predefined_Obs_Dimer_mod.F90` (include gone).
- `Prog/Makefile` SRCS lists the 7 new files (names without folder, VPATH finds them); gen_deps orders them.
- For #13: the eight lattice routines are eq/tau x Green, SpinSUN, SpinMz, Den (4 files). Each one starts with the same
  prologue (List dim check, Obs filename check, sign counting, double loop over List). Their module headers all
  have the same `use` block (runtime_error_mod, Observables:Obser_Latt, Lattices_v3:Lattice,Unit_cell, error_unit);
  a helper module (e.g. `Predefined_Obs_common`) just adds one `Use ..., only:` to those four files and one SRCS entry.
  Dimer eq/tau routines are functions of (I,M) and do not share the prologue.
- `Predefined_Obs` also re-exports what the old module imported (Terminate_on_error, ERROR_GENERIC, ERROR_MISSING_OBS, Operator, Obser_Vec, Obser_Latt, Lattice, Unit_cell, the six Calc_* of entanglement_mod, output_unit, error_unit); ctest `66-predefined-obs-reexport` is a fake model checking this. Keep that list when #13 touches the module.
- Story 14 (entanglement next to the MPI wrapper) is not part of #12: `entanglement_mod` is still in Libraries.
