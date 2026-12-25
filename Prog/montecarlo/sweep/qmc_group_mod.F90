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

Module qmc_group_mod

  !--------------------------------------------------------------------
  !> @author
  !> ALF-project
  !
  !> @brief
  !> Walker groups: the walkers that every step of the algorithm advances together, and their context.
  !>
  !> @details
  !> Groups_build cuts the walkers of the process into groups of walker_group_size (acceleration file) and allocates the
  !> context of each group (group_ctx_mod). It is called before Walker_alloc: afterwards walker%GR points into the array
  !> of the group, and Walker_alloc allocates a Green function only for a walker without a group. A group of one walker is
  !> made by the same code as a group of N.
  !>
  !> A slot call for a whole group stands between Group_begin and Group_end. Group_begin checks every walker, reserves it
  !> and loads the phases; Group_end checks that every decision is complete, releases the walkers and stores the phases.
  !> Both check the binding: walker%GR is still the plane of its lane, and the view of the lane still belongs to the
  !> walker. G is not copied. A sweep calls Group_check, the binding part, before its first step.
  !>
  !> The walkers stay in the caller's array, which needs the TARGET attribute and must not move while the group exists.
  !> The group keeps pointers to them, so the walkers are POINTER dummies here, never TARGET dummies: for a strided or
  !> reversed section nvfortran passes a TARGET dummy a packed copy, and the group would point to that copy after the
  !> return (KNOWN_ISSUES T344-6).
  !--------------------------------------------------------------------

  Use group_ctx_mod, only: group_ctx_t, Group_error
  Use qmc_walker_mod, only: qmc_walker_t, Walker_bind_view, Walker_assert_ready, Walker_check_completion, &
       &                    Walker_group_count, Walker_group_first, Walker_group_last
  Use Hamiltonian_main, only: Ndim, N_FL

  Implicit none
  private

  Type, public :: walker_group_t
     Type (qmc_walker_t), pointer :: walkers(:) => null()   !< not owned; lane w is walkers(w)
     Type (group_ctx_t) :: ctx
  End Type walker_group_t

  public :: Groups_build, Groups_free, Group_make, Group_free, Group_check, Group_begin, Group_end, Group_count_call

  contains

    !> @brief Cuts the walkers of the process into groups (walker_group_size) and makes each group.
    Subroutine Groups_build(groups, walkers)
      Type (walker_group_t), allocatable, intent(out) :: groups(:)
      Type (qmc_walker_t), pointer, intent(in) :: walkers(:)   ! the association is fixed, the walkers change
      Integer :: ig

      Allocate (groups(Walker_group_count()))
      Do ig = 1, size(groups)
         Call Group_make(groups(ig), Walker_group_first(ig), walkers(Walker_group_first(ig):Walker_group_last(ig)))
      Enddo
    End Subroutine Groups_build

    !> @brief Releases the arrays of all groups, after the last use of their walkers.
    Subroutine Groups_free(groups)
      Type (walker_group_t), allocatable, intent(inout) :: groups(:)
      Integer :: ig

      Do ig = 1, size(groups)
         Call Group_free(groups(ig))
      Enddo
      Deallocate (groups)
    End Subroutine Groups_free

    !> @brief Makes one group of the given walkers: allocates the context, points walker%GR into it, binds the views.
    !> @details The identity (logical_id, parameter_group) of the walkers must be set. Stops if a walker has a Green
    !> function already, its own or that of another group.
    !> @param first  index of walkers(1) among the walkers of the process; the hooks Device_load and Device_store count up
    !>               from it, so a run with a device path needs groups in ascending order, as Groups_build makes them
    Subroutine Group_make(group, first, walkers)
      Type (walker_group_t), intent(inout) :: group
      Integer, intent(in) :: first
      Type (qmc_walker_t), pointer, intent(in) :: walkers(:)
      Type (qmc_walker_t), pointer :: walker
      Integer :: iw

      Do iw = 1, size(walkers)
         If (associated(walkers(iw)%GR)) Call Group_error("Walker has a Green function already")
      Enddo
      Call group%ctx%alloc(Ndim, N_FL, size(walkers))
      group%ctx%first = first
      group%walkers => walkers
      Do iw = 1, size(walkers)
         walker => group%walkers(iw)
         walker%GR => group%ctx%G(:,:,:,iw)
         walker%grouped = .true.
         group%ctx%lanes(iw) = Walker_bind_view(walker)
      Enddo
    End Subroutine Group_make

    !> @brief Releases the arrays of a group. Its walkers must not be used afterwards (Walker_dealloc comes first).
    Subroutine Group_free(group)
      Type (walker_group_t), intent(inout) :: group

      Call group%ctx%dealloc()
      Nullify (group%walkers)
    End Subroutine Group_free

    !> @brief Stops if a walker of the group was released or its lane belongs to another walker.
    Subroutine Group_check(group)
      Type (walker_group_t), intent(in) :: group
      Integer :: iw

      If (.not. associated(group%walkers)) Call Group_error("Empty group")
      If (group%ctx%nw /= size(group%walkers)) Call Group_error("Wrong group shape")
      Do iw = 1, group%ctx%nw
         Call Check_binding(group, iw)
      Enddo
    End Subroutine Group_check

    ! Lane iw still belongs to walker iw: the same G and the same fields, stream, report, counters and identity.
    Subroutine Check_binding(group, iw)
      Type (walker_group_t), intent(in) :: group
      Integer, intent(in) :: iw
      Type (qmc_walker_t), pointer :: walker
      Character (len=128) :: message

      walker => group%walkers(iw)
      If (.not. associated(walker%GR)) then
         Write (message,'(A,I0,A)') "Walker ", walker%logical_id, &
              & " of a group was released (Walker_dealloc) and not allocated again (issue #502)"
         Call Group_error(message)
      Endif
      If (.not. associated(walker%GR, group%ctx%G(:,:,:,iw))) Call Group_error("Walker left the Green function of its group")
      Associate (lane => group%ctx%lanes(iw))
         If (lane%logical_id /= walker%logical_id .or. lane%parameter_group /= walker%parameter_group .or. &
              & .not. associated(lane%sigma, walker%sigma) .or. .not. associated(lane%rng, walker%rng) .or. &
              & .not. associated(lane%report, walker%report) .or. .not. associated(lane%updates, walker%updates)) &
              & Call Group_error("Changed group order")
      End Associate
    End Subroutine Check_binding

    !> @brief Begin one slot call for the whole group: check and reserve every walker, load the phases.
    Subroutine Group_begin(group)
      Type (walker_group_t), intent(inout) :: group
      Integer :: iw

      If (.not. associated(group%walkers)) Call Group_error("Empty group")
      Do iw = 1, size(group%walkers)
         Call Walker_assert_ready(group%walkers(iw))
      Enddo
      Call Group_check(group)
      group%ctx%active = .true.
      Do iw = 1, group%ctx%nw
         group%walkers(iw)%in_slot = .true.
         group%ctx%phase(iw) = group%walkers(iw)%Phase
      Enddo
    End Subroutine Group_begin

    !> @brief End the slot call: check completion of every walker, release it and, after an update, store the phases.
    Subroutine Group_end(group, updated)
      Type (walker_group_t), intent(inout) :: group
      Logical, intent(in) :: updated
      Integer :: iw

      If (.not. group%ctx%active) Call Group_error("Group workspace is idle")
      Do iw = 1, group%ctx%nw
         Call Walker_check_completion(group%walkers(iw))
         Call Check_binding(group, iw)
      Enddo
      Do iw = 1, group%ctx%nw
         If (updated) group%walkers(iw)%Phase = group%ctx%phase(iw)
         group%walkers(iw)%in_slot = .false.
      Enddo
      group%ctx%active = .false.
    End Subroutine Group_end

    !> @brief Credit one slot call of the group to its smallest logical ID, independent of lane order.
    Subroutine Group_count_call(group, measurement)
      Type (walker_group_t), intent(inout) :: group
      Logical, intent(in) :: measurement
      Integer :: owner

      owner = minloc(group%walkers%logical_id,dim=1)
      Associate (stat => group%walkers(owner)%report%stats)
         If (measurement) then
            stat%group_measurements = stat%group_measurements + 1
         else
            stat%group_slices = stat%group_slices + 1
         endif
      End Associate
    End Subroutine Group_count_call

End Module qmc_group_mod
