# Prog/model

The physical model and the data types it is made of.

- `Hamiltonian_main_mod.F90`: Model state (Ndim, N_FL, Op_V, Op_T, wave functions) and the Hamiltonian interface. The Hamiltonians themselves are in Prog/Hamiltonians/.
- `Operator_mod.F90`: The operator type and its multiplications, exponentials and phases.
- `OpTTypes_mod.F90`: Types for the hopping operators (static and time dependent).
- `DynamicMatrixArray_mod.F90`: Growable array of polymorphic matrix elements.
- `ContainerElementBase_mod.F90`: Base type of the elements stored in a DynamicMatrixArray.
- `OpT_time_dependent.F90`: Hopping operator that depends on time.
- `Fields_mod.F90`: Walker field input validation and restart I/O. Re-exports Fields from Libraries/common/field_state_mod.F90.
- `WaveFunction_mod.F90`: Trial wave function type.
- `matTypes_mod.F90`: Matrix types (not compiled).
- `Predefined_Hop_mod.F90`: Predefined hopping matrices.
- `Predefined_Int_mod.F90`: Predefined interaction vertices.
- `Predefined_Latt_mod.F90`: Predefined lattices.
- `Predefined_Obs_mod.F90`: Predefined observables; only re-exports the modules in `predefined_obs/` (models keep `Use Predefined_Obs`).
- `predefined_obs/`: one module per physical observable (Green, SpinSUN, SpinMz, Den, Int, Entanglement, Dimer), see its README.
- `Predefined_Trial_mod.F90`: Predefined trial wave functions.
- `flavour_symmetry_mod.F90`: flavours that follow exactly from another one, found from the operators of the model.
- `model_turn_mod.F90`: turns for the procedures of a model when several walker groups advance at the same time.
- `Mat_subroutines_mod.F90`: Operator matrix routines (`ZSLGEMM`, ...), moved here from `Libraries/Modules/`.
