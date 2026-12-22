!  Copyright (C) 2026 The ALF project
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

!> @brief Field layouts of the seven Hamiltonians writing ALF-model/1.
!> @details That identity stores inputs and an operator digest but no type vector.
!> Infer the source types before interpreting its values. A discrete configuration
!> containing only signs would also pass the value checks for continuous fields.
Module restart_fields_mod
  Use identity_text_mod, only: Identity_value
  Implicit none
  Private
  Public :: Saved_fields_match

Contains

  !> @brief Compare the source field kinds in operator order with the current setup.
  !> @details The caller has already checked lattice, time and field extents.
  Logical Function Saved_fields_match(saved,ndim,types)
    Character(*), intent(in) :: saved
    Integer, intent(in) :: ndim,types(:)
    Integer :: sites

    Saved_fields_match = .false.
    If (ndim<=0) return
    Select case (Identity_value(saved,'ham'))
    Case ('Hubbard')
       Select case (Identity_value(saved,'p:var_hubbard.continuous'))
       Case ('l:T')
          Saved_fields_match = all(types==3)
       Case ('l:F')
          Saved_fields_match = all(types==2)
       Case default
          return
       End select
    Case ('Hubbard_Plain_Vanilla','Kondo','tV')
       Saved_fields_match = all(types==2)
    Case ('LRC')
       Saved_fields_match = all(types==3)
    Case ('Spin_Peierls')
       If (size(types)<ndim) return
       Saved_fields_match = all(types(:ndim)==2) .and. all(types(ndim+1:)==4)
    Case ('Z2_Matter')
       ! Setup_Ising_action on the square lattice puts the optional on-site
       ! block first. Each bond family adds 2*Ndim fields, matter one extra.
       If (ndim<2) return
       sites = mod(size(types)/ndim,2)*ndim
       Saved_fields_match = all(types(:sites)==2) .and. all(types(sites+1:)==1)
    Case default
       ! No layout rule for an external model. Its unchanged operator digest
       ! covers every vertex type, including for changes confined to VAR_QMC.
       Saved_fields_match = .false.
    End select
  End Function Saved_fields_match
End Module restart_fields_mod
