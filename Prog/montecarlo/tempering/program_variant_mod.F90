!  Copyright (C) 2016 - 2022 The ALF project
!
!  This file is part of the ALF project.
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


!--------------------------------------------------------------------
!> @brief
!> The program variants parallel tempering (TEMPERING) and parallel parameters (PARALLEL_PARAMS) as constants.
!>
!> @details
!> With tempering the MPI processes form parameter sets; set g works in the folder Temp_<g>/. This module and
!> tempering_mod are the only places with the TEMPERING and PARALLEL_PARAMS switches (ticket #11, ADR 0007):
!> everything else asks `tempering_enabled`, `parallel_params_enabled` and `Tempering_folder`. It has no
!> dependencies, so any module (also the Hamiltonians) may use it.
!--------------------------------------------------------------------
module program_variant_mod
  Implicit none
  private
  public :: tempering_enabled, parallel_params_enabled, Tempering_folder

#if defined(TEMPERING)
  Logical, parameter :: tempering_enabled = .true.
#else
  Logical, parameter :: tempering_enabled = .false.
#endif
#if defined(PARALLEL_PARAMS)
  Logical, parameter :: parallel_params_enabled = .true.
#else
  Logical, parameter :: parallel_params_enabled = .false.
#endif

contains

  !> @brief Folder of parameter set igroup with its slash (Temp_<igroup>/ with tempering, empty otherwise).
  Function Tempering_folder(igroup) result(folder)
    Integer, intent(in) :: igroup
    Character (len=:), allocatable :: folder
    Character (len=32) :: tmp
    if (tempering_enabled) then
       write(tmp,'(A,I0,A)') "Temp_",igroup,"/"
       folder = trim(tmp)
    else
       folder = ""
    endif
  end Function Tempering_folder

end module program_variant_mod
