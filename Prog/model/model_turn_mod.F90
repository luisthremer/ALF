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

!--------------------------------------------------------------------
!--------------------------------------------------------------------
!> @brief Turns for the procedures of a model when several walker groups advance at the same time.
!> @details A model that does not declare host_parallel_safe may keep state between calls. The shell calls it between
!> Model_enter and Model_leave: one group at a time then. Without concurrent groups, or with a model that declares it is
!> safe, both do nothing. The numerics of the sweep are never inside such a pair.
!--------------------------------------------------------------------
Module model_turn_mod
  !$ Use omp_lib, only: omp_nest_lock_kind, omp_init_nest_lock, omp_set_nest_lock, omp_unset_nest_lock
  Implicit none
  Private
  Public :: Model_turns, Model_enter, Model_leave

  Logical, save :: turns = .false.
  !$ Integer (omp_nest_lock_kind), save :: turn

Contains

  !> @brief Switches the turns on, once, before the groups start.
  Subroutine Model_turns(on)
    Logical, intent(in) :: on
    turns = .false.
    !$ If (on) Call omp_init_nest_lock(turn)
    !$ turns = on
  End Subroutine Model_turns

  Subroutine Model_enter()
    !$ If (turns) Call omp_set_nest_lock(turn)
  End Subroutine Model_enter

  Subroutine Model_leave()
    !$ If (turns) Call omp_unset_nest_lock(turn)
  End Subroutine Model_leave

End Module model_turn_mod
