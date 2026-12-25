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

Module group_ctx_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> The group context: the state of one walker group that the slots of the sweep work on.
  !>
  !> @details
  !> A walker group is N >= 1 walkers that every step of the algorithm advances together (docs/adr/0018). Its context is
  !> the one home of the Green functions of the group: G(n,n,nfl,nw), where the plane G(:,:,:,w) belongs to lane w.
  !> walker%GR points to that plane, so a slot that takes the group and a routine that takes one walker work on the same
  !> memory. Two contexts never share memory.
  !>
  !> This module knows no walker type. walker_group_t (qmc_group_mod) joins the context to its walkers and is the only
  !> writer of id, first, lanes and active.
  !>
  !> - phase(nw) is the argument of a slot call: the phases of the walkers are loaded when the call begins and stored when
  !>   it ends. Between two calls walker%Phase is the valid value.
  !> - lanes(nw) are the views of the walkers' fields, streams, counters and reports, bound once when the group is made.
  !> - place says where the G of the slots lives. Only PLACE_HOST exists: the device routes still hand their own arrays to
  !>   the slots.
  !--------------------------------------------------------------------

  Use iso_fortran_env, only: error_unit, int64
  Use field_state_mod, only: field_view_t
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC

  Implicit none
  private

  Integer, parameter, public :: PLACE_HOST = 1

  Type, public :: group_ctx_t
     Integer :: id = 0       !< number of the group in this process, from 1
     Integer :: nw = 0       !< number of walkers
     Integer :: first = 0    !< index of the walker of lane 1 among the walkers of the process
     Integer :: n = 0        !< dimension of a Green function
     Integer :: nfl = 0      !< number of flavours
     Integer :: place = PLACE_HOST
     Logical :: active = .false.   !< a slot call is in progress
     Complex (Kind=Kind(0.d0)), pointer, contiguous :: G(:,:,:,:) => null()
     Complex (Kind=Kind(0.d0)), allocatable :: phase(:)
     Type (field_view_t), allocatable :: lanes(:)
   contains
     procedure :: alloc => ctx_alloc
     procedure :: dealloc => ctx_dealloc
  End Type group_ctx_t

  public :: Group_error

  contains

    !> @brief Allocates the arrays of a group of nw walkers with nfl Green functions of dimension n each.
    !> @details G is not initialised, as the Green function of a single walker (Walker_alloc).
    Subroutine ctx_alloc(this, n, nfl, nw)
      Class (group_ctx_t), intent(inout) :: this
      Integer, intent(in) :: n, nfl, nw
      Integer :: status
      Character (len=256) :: message

      If (associated(this%G)) Call Group_error("Group context already allocated")
      If (min(n,nfl,nw) < 1) Call Group_error("Invalid group shape")
      If (int(n,int64) > huge(0_int64)/n/nfl/nw/16) Call Group_error("Group matrix extent overflow")
      Allocate (this%G(n,n,nfl,nw), this%phase(nw), this%lanes(nw), stat=status, errmsg=message)
      If (status /= 0) Call Group_error(message)
      this%n = n
      this%nfl = nfl
      this%nw = nw
    End Subroutine ctx_alloc

    !> @brief Releases the arrays. No pointer to G may be used afterwards.
    Subroutine ctx_dealloc(this)
      Class (group_ctx_t), intent(inout) :: this

      If (this%active) Call Group_error("Group workspace in use")
      If (associated(this%G)) Deallocate (this%G)
      If (allocated(this%phase)) Deallocate (this%phase)
      If (allocated(this%lanes)) Deallocate (this%lanes)
      this%nw = 0
    End Subroutine ctx_dealloc

    !> @brief Stops the run with a message about a walker group.
    Subroutine Group_error(message)
      Character (len=*), intent(in) :: message
      Write (error_unit,'(A)') trim(message)
      Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    End Subroutine Group_error

End Module group_ctx_mod
