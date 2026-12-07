# Prog/Hamiltonians

The models (cannot move: the build scripts name this folder).

- `LRC_mod.F90`: Long-range Coulomb helper.
- `Heat_current_mod.F90`: Heat current operator and its Wick decomposition (`Heat_current_eq`, `Heat_current_tau`; used by the Hubbard model with `Heat_current = .T.`; `docs/ai/HEAT_CURRENT.md`); device forms through `Predefined_Obs_device` (equal time: Wick terms; time displaced: kernel `k_heat` of `gpu_measure_mod`); tests `70-heat-current`, `GPU.tests/71-heat-kernel`.
- `Hamiltonian_##NAME##_smod.F90`: Template for a new model.
- `Hamiltonian_Hubbard_smod.F90`: Hubbard model.
- `Hamiltonian_Hubbard_Plain_Vanilla_smod.F90`: Hubbard model, plain version.
- `Hamiltonian_Kondo_smod.F90`: Kondo lattice model.
- `Hamiltonian_LRC_smod.F90`: Hubbard model with long-range Coulomb interaction.
- `Hamiltonian_Spin_Peierls_smod.F90`: Spin-Peierls model.
- `Hamiltonian_tV_smod.F90`: t-V model.
- `Hamiltonian_Z2_Matter_smod.F90`: Z2 gauge theory with matter.
- `Bid_N2_0.F90, Bid_N2.F90, Bid_N3.F90, Bid_N4.F90`: Not compiled: formula fragments, not used by the build.
- `Not_supported/`: Models that no longer build.
