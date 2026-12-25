!  Copyright (C) 2016 - 2023 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.

!--------------------------------------------------------------------

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> This module provides the set of predefined observables. It only re-exports the modules in
!> predefined_obs/, one per physical observable, so that models keep using `Use Predefined_Obs`.
!>
!
!--------------------------------------------------------------------

    Module Predefined_Obs

      Use Predefined_Obs_common, only: Obs_weights, Obs_count_sign
      Use Predefined_Obs_Green, only: Predefined_Obs_eq_Green_measure, &
           & Predefined_Obs_tau_Green_measure
      Use Predefined_Obs_SpinSUN, only: Predefined_Obs_eq_SpinSUN_measure, &
           & Predefined_Obs_tau_SpinSUN_measure
      Use Predefined_Obs_SpinMz, only: Predefined_Obs_eq_SpinMz_measure, &
           & Predefined_Obs_tau_SpinMz_measure
      Use Predefined_Obs_Den, only: Predefined_Obs_eq_Den_measure, &
           & Predefined_Obs_tau_Den_measure
      Use Predefined_Obs_Int, only: Predefined_Obs_V_Int
      Use Predefined_Obs_Entanglement, only: Predefined_Obs_scal_Renyi_Ent, &
           & Predefined_Obs_scal_Mutual_Inf, &
           & Predefined_Obs_scal_Renyi_Ent_indep, &
           & Predefined_Obs_scal_Renyi_Ent_gen_fl, &
           & Predefined_Obs_scal_Renyi_Ent_gen_all, &
           & Predefined_Obs_scal_Mutual_Inf_indep, &
           & Predefined_Obs_scal_Mutual_Inf_gen_fl, &
           & Predefined_Obs_scal_Mutual_Inf_gen_all
      Use Predefined_Obs_Dimer, only: Predefined_Obs_dimer_kin0_eq, &
           & Predefined_Obs_dimer_kin_eq, &
           & Predefined_Obs_dimer0_eq, &
           & Predefined_Obs_dimer_eq, &
           & Predefined_Obs_dimer_tau, &
           & Predefined_Obs_Cotunneling
      Use Predefined_Obs_Dimer_lattice, only: Predefined_Obs_eq_Dimer_measure, &
           & Predefined_Obs_tau_Dimer_measure, &
           & Predefined_Obs_tau_Cotunneling_measure
      Use Predefined_Obs_Scal, only: Predefined_Obs_GRC, Predefined_Obs_density, Predefined_Obs_onsite_pair, &
           & Predefined_Obs_onsite_ph, Predefined_Obs_spin_exchange, Predefined_Obs_density_interaction, &
           & Predefined_Obs_OpV_energy, Predefined_Obs_bond_sum, Predefined_Obs_local_diff
      Use Predefined_Obs_SpinDen, only: Predefined_Obs_eq_SpinDen_measure, Predefined_Obs_tau_SpinDen_measure
      Use Predefined_Obs_Parity, only: Predefined_Obs_parity_sum, Predefined_Obs_eq_parity_measure, &
           & Predefined_Obs_eq_Green_sign_measure
      Use Predefined_Obs_Recon, only: Predefined_Obs_reconstruct, Predefined_Obs_reconstruct_tau
      Use Predefined_Obs_device, only: Predefined_Obs_set_helpers_only

      ! Names that models used to get through `Use Predefined_Obs` (the former module imported them). Kept so that
      ! external models keep compiling.
      Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, ERROR_MISSING_OBS
      Use Operator_mod, only: Operator
      Use Observables, only: Obser_Vec, Obser_Latt
      Use Lattices_v3, only: Lattice, Unit_cell
      Use entanglement_mod, only: Calc_Mutual_Inf_indep, Calc_Mutual_Inf_gen_fl, Calc_Mutual_Inf_gen_all, &
           &                      Calc_Renyi_Ent_indep,  Calc_Renyi_Ent_gen_fl,  Calc_Renyi_Ent_gen_all
      Use iso_fortran_env, only: output_unit, error_unit

      Implicit none

    End Module Predefined_Obs
