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
!> @author
!> ALF-project
!
!> @brief
!> Fields and random number state of the walkers of the walker group that an algorithm step works on.
!>
!> @details
!> The field configuration and the random number state of a walker live in the walker while it is not active
!> (qmc_walker_mod: components f and rng); the model, Fields_mod and the random number generator know one active
!> walker only (nsigma%f, the state of the generator). A step that hands a whole group to a slot in one call
!> (nw > 1) lends the group's fields and states to this module for the time of the step (Group_begin, Group_lend;
!> move_alloc, no copy) and takes them back at its end (Group_return, Group_end). In between, the vertex loop and the
!> host variants reach the data of walker w through the routines here:
!>   Group_field(w, n, nt)            the field value of walker w (no swap)
!>   Group_fields_select / _release   the fields of walker w are nsigma%f (move_alloc; for code that reads or writes
!>                                    nsigma: the ratio, the accept, ham%S0, ham%Obser)
!>   Group_select / _release          fields and random number state (random_seed put / get; around the draws of
!>                                    walker w, so that every walker keeps its own stream in its own order)
!> One walker at a time is selected. Nothing lent (Group_size() = 0) is the single active walker of a group of one:
!> then w must be 1 and the routines do nothing (Group_field reads nsigma%f).
!> This module sits below upgrade_mod and measure_mod; qmc_walker_mod (which uses lowrank_update_mod) cannot be used
!> there.
!--------------------------------------------------------------------
module group_fields_mod
  Use Hamiltonian_main, only: nsigma
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Implicit none
  private
  public :: Group_begin, Group_lend, Group_return, Group_end, Group_size, Group_field, &
       &    Group_fields_select, Group_fields_release, Group_select, Group_release, Group_need

  type :: chain_t
     Complex (Kind=Kind(0.d0)), allocatable :: f(:,:)   ! the fields of the walker while they are lent and not selected
     Integer,                   allocatable :: rng(:)   ! its random number generator state
  end type chain_t

  type(chain_t), allocatable, save :: lent(:)
  Integer, save :: n_lent = 0           ! walkers lent by the step (0: none)
  Integer, save :: selected = 0         ! walker whose fields are in nsigma%f (0: none)
  Logical, save :: with_rng = .false.   ! the selected walker's random number state is in the generator

contains

  !> @brief Start of a step that hands a group of \p nw walkers to a slot in one call.
  Subroutine Group_begin(nw)
    Integer, intent(in) :: nw
    If (n_lent /= 0 .or. nw < 2) Call stop_here('Group_begin: a group is already lent, or nw < 2')
    If (allocated(lent)) then
       If (size(lent) /= nw) deallocate(lent)
    Endif
    If (.not. allocated(lent)) allocate(lent(nw))
    n_lent = nw
    selected = 0
    with_rng = .false.
  end Subroutine Group_begin

  !> @brief Takes over the fields \p f and the random number state \p rng of walker \p w (the walker is not active).
  Subroutine Group_lend(w, f, rng)
    Integer, intent(in) :: w
    Complex (Kind=Kind(0.d0)), allocatable, intent(inout) :: f(:,:)
    Integer,                   allocatable, intent(inout) :: rng(:)
    If (w < 1 .or. w > n_lent) Call stop_here('Group_lend: walker index outside the group')
    If (.not. allocated(f) .or. .not. allocated(rng)) Call stop_here('Group_lend: the walker is active or has no state')
    Call move_alloc(f, lent(w)%f)
    Call move_alloc(rng, lent(w)%rng)
  end Subroutine Group_lend

  !> @brief Gives the fields and the random number state of walker \p w back to the walker.
  Subroutine Group_return(w, f, rng)
    Integer, intent(in) :: w
    Complex (Kind=Kind(0.d0)), allocatable, intent(inout) :: f(:,:)
    Integer,                   allocatable, intent(inout) :: rng(:)
    If (w < 1 .or. w > n_lent .or. selected /= 0) Call stop_here('Group_return: walker index, or a walker is still selected')
    Call move_alloc(lent(w)%f, f)
    Call move_alloc(lent(w)%rng, rng)
  end Subroutine Group_return

  !> @brief End of the step (after Group_return of every walker).
  Subroutine Group_end()
    If (selected /= 0) Call stop_here('Group_end: a walker is still selected')
    n_lent = 0
  end Subroutine Group_end

  !> @brief Number of walkers lent by the running step; 0: none (the single active walker).
  Integer function Group_size()
    Group_size = n_lent
  end function Group_size

  !> @brief Stops the run unless a slot call with \p nw > 1 walkers finds exactly this group lent (a variant that
  !> takes a group calls it first).
  Subroutine Group_need(nw)
    Integer, intent(in) :: nw
    If (nw /= 1 .and. nw /= n_lent) Call stop_here('a slot call with a walker group, but the group''s fields are not lent')
  end Subroutine Group_need

  !> @brief The field of vertex \p n at slice \p nt of walker \p w.
  Complex (Kind=Kind(0.d0)) function Group_field(w, n, nt)
    Integer, intent(in) :: w, n, nt
    If (n_lent == 0 .or. w == selected) then
       If (n_lent == 0 .and. w /= 1) Call stop_here('Group_field: no group lent')
       Group_field = nsigma%f(n, nt)
    else
       Group_field = lent(w)%f(n, nt)
    endif
  end function Group_field

  !> @brief Makes the fields of walker \p w the active ones (nsigma%f); no random number state.
  Subroutine Group_fields_select(w)
    Integer, intent(in) :: w
    If (n_lent == 0) then
       If (w /= 1) Call stop_here('Group_fields_select: no group lent')
       return
    endif
    If (selected /= 0 .or. w < 1 .or. w > n_lent) Call stop_here('Group_fields_select: a walker is selected already, or index')
    Call move_alloc(lent(w)%f, nsigma%f)
    selected = w
  end Subroutine Group_fields_select

  !> @brief Counterpart of Group_fields_select.
  Subroutine Group_fields_release(w)
    Integer, intent(in) :: w
    If (n_lent == 0) return
    If (selected /= w .or. with_rng) Call stop_here('Group_fields_release: not the selected walker')
    Call move_alloc(nsigma%f, lent(w)%f)
    selected = 0
  end Subroutine Group_fields_release

  !> @brief Makes walker \p w the active one for a proposal: its fields are nsigma%f and its random number state is the
  !> state of the generator (RANDOM_SEED directly, as Walker_activate).
  Subroutine Group_select(w)
    Integer, intent(in) :: w
    If (n_lent == 0) then
       If (w /= 1) Call stop_here('Group_select: no group lent')
       return
    endif
    Call Group_fields_select(w)
    Call random_seed(put=lent(w)%rng)
    with_rng = .true.
  end Subroutine Group_select

  !> @brief Counterpart of Group_select: keeps the advanced random number state of walker \p w.
  Subroutine Group_release(w)
    Integer, intent(in) :: w
    If (n_lent == 0) return
    If (selected /= w .or. .not. with_rng) Call stop_here('Group_release: not the selected walker')
    Call random_seed(get=lent(w)%rng)
    with_rng = .false.
    Call Group_fields_release(w)
  end Subroutine Group_release

  Subroutine stop_here(msg)
    Character (len=*), intent(in) :: msg
    Write(error_unit,'(A)') ' Error: group_fields_mod: '//msg
    Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine stop_here

end module group_fields_mod
