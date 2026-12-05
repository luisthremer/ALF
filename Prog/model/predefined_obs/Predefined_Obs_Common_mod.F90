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
!> @author
!> ALF-project
!>
!> @brief
!> Prologue shared by the lattice observables (equal time and time displaced Green, SpinSUN, SpinMz, Den).
!>
!> @details
!> Checks of the List and of the observable file names, and counting of the measurement and of the average sign.
!> The double loop over List stays in each routine: a loop over an index list of the used entries changed the
!> rounding of SpinMz_eq (-O3 -ffast-math, arm64), so seam S1 was not bitwise.
!>
!
!--------------------------------------------------------------------

    Module Predefined_Obs_common

      use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
      Use Observables, only: Obser_Latt
      use iso_fortran_env, only: error_unit

      Implicit none

      private
      public :: Obs_check_list, Obs_check_file, Obs_file_error, Obs_count_sign

    contains
!-------------------------------------------------------------------
!> @brief
!> Stops if List does not have one row per Green function row and two columns.
!>
!> @param [IN] routine  name of the calling routine, for the message
!> @param [IN] List     List(:,1) site (0 = unused), List(:,2) orbital
!> @param [IN] ndim     first dimension of the Green function
!--------------------------------------------------------------------
      Subroutine Obs_check_list( routine, List, ndim )
        Character (len=*), Intent(in) :: routine
        Integer,           Intent(in) :: List(:,:), ndim

        If ( Size(List,1) .ne. ndim .or. Size(List,2) .ne. 2 )   then
           Write(error_unit,*) 'List in ', routine, ' has wrong dim.'
           CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
        endif
      End Subroutine Obs_check_list

!-------------------------------------------------------------------
!> @brief
!> Stops if the observable does not write the expected file.
!--------------------------------------------------------------------
      Subroutine Obs_check_file( routine, Obs, filename )
        Character (len=*), Intent(in) :: routine, filename
        Type (Obser_Latt), Intent(in) :: Obs

        If ( Obs%File_Latt .ne. filename )   then
           Call Obs_file_error( routine )
        endif
      End Subroutine Obs_check_file

!-------------------------------------------------------------------
!> @brief
!> Wrong-filename message and stop. Used by Obs_check_file and by routines with more than one observable.
!--------------------------------------------------------------------
      Subroutine Obs_file_error( routine )
        Character (len=*), Intent(in) :: routine

        Write(error_unit,*) routine, ': Wrong filename'
        CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      End Subroutine Obs_file_error

!-------------------------------------------------------------------
!> @brief
!> Counts the measurement and adds the sign. With NT present, only NT = 0 counts (time displaced routines).
!--------------------------------------------------------------------
      Subroutine Obs_count_sign( Obs, ZS, NT )
        Type (Obser_Latt),         Intent(inout) :: Obs
        Complex (Kind=Kind(0.d0)), Intent(in)    :: ZS
        Integer, Intent(in), optional            :: NT

        If ( present(NT) ) then
           If ( NT /= 0 ) return
        endif
        Obs%N        = Obs%N + 1
        Obs%Ave_sign = Obs%Ave_sign + real(ZS,kind(0.d0))
      End Subroutine Obs_count_sign

    End Module Predefined_Obs_common
