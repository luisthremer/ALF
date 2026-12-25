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

Module slice_stabilise_mod

  !--------------------------------------------------------------------
  !> @brief The stabilisation steps of a sweep for a walker group: start of a sweep and recomputation at Stab_nt.
  !> @details Called by qmc_sweep_mod. One text for every width: the slot (Stab_apply of stabilisation_mod) carries out the
  !> operations of the step (Stab_step_ops: advance, store, Green function) for the group, then each walker gets the
  !> precision guard and the phase (Finish_phase of weight_phase_mod). The device variants do not offer Stab_apply yet:
  !> a resident group in one call, other walkers one by one (luisthremer/ALF#513 removes both branches).
  !--------------------------------------------------------------------

  Use qmc_group_mod, only: walker_group_t, Group_begin, Group_end
  Use qmc_walker_mod, only: Walker_assert_ready
  Use Hamiltonian_main, only: N_FL
  Use weight_phase_mod, only: g_check_t
  Use stabilisation_mod, only: stab_op_t, Stab_apply, Stab_step_ops, Stab_begin_ops, Stabilise_finish, host_workers, &
       &                       Stab_begin, Stabilise, Stab_resident_begin, Stabilise_resident
  Use slot_walker_sync_mod, only: SYNC_G_WRAP, Walker_sync_group
  Use device_memory_mod, only: residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_BEGIN, ST_STAB

  Implicit none
  private

  public :: Stab_begin_group, Stabilise_group, host_workers

  contains

    !> @brief Start of a sweep: the propagation that the sweep builds (dir = +1: right, -1: left) back to its start.
    Subroutine Stab_begin_group(group, dir)
      Type (walker_group_t), intent(inout) :: group
      Integer,               intent(in)    :: dir
      Type (stab_op_t) :: ops(1)                      ! named: nvfortran 24.9 passes a wrong descriptor for a function result
      Type (g_check_t) :: unused(N_FL,size(group%walkers))
      Integer :: iw, first

      If (residence%shape%with_local) then
         Call Walker_sync_group(group%walkers,SYNC_G_WRAP,first)
         Call Stab_resident_begin(group%walkers,first,dir)
      Else if (.not. associated(Stab_apply)) then
         Do iw = 1, size(group%walkers)
            Call Slot_timer_start(ST_BEGIN)
            Call Stab_begin(group%walkers(iw), dir)
            Call Slot_timer_stop(ST_BEGIN)
            Call Walker_assert_ready(group%walkers(iw))
         Enddo
      Else
         Call Slot_timer_start(ST_BEGIN)
         Call Group_begin(group)
         ops = Stab_begin_ops(dir)
         Call Stab_apply(group, ops, unused)
         Call Group_end(group, updated=.false.)
         Call Slot_timer_stop(ST_BEGIN)
      Endif
    end Subroutine Stab_begin_group

    !> @brief Stabilisation at slice Stab_nt(nst): advance, store, Green function, then precision guard and phase.
    Subroutine Stabilise_group(group, nst, dir)
      Type (walker_group_t), intent(inout) :: group
      Integer,               intent(in)    :: nst, dir
      Type (stab_op_t), allocatable :: ops(:)
      Type (g_check_t) :: chk(N_FL,size(group%walkers))
      Integer :: iw, first

      If (residence%shape%with_local) then
         Call Walker_sync_group(group%walkers,SYNC_G_WRAP,first)
         Call Stabilise_resident(group%walkers,first,nst,dir)
      Else if (.not. associated(Stab_apply)) then
         Do iw = 1, size(group%walkers)
            Call Slot_timer_start(ST_STAB)
            Call Stabilise(group%walkers(iw), nst, dir)
            Call Slot_timer_stop(ST_STAB)
            Call Walker_assert_ready(group%walkers(iw))
         Enddo
      Else
         Call Slot_timer_start(ST_STAB)
         Call Group_begin(group)
         Do iw = 1, size(group%walkers)
            group%walkers(iw)%Phase_array = cmplx(1.d0, 0.d0, kind(0.D0))
         Enddo
         ops = Stab_step_ops(group%walkers(1)%Stab_nt, nst, dir)
         Call Stab_apply(group, ops, chk)
         Do iw = 1, size(group%walkers)
            Call Stabilise_finish(group%walkers(iw), chk(:,iw))
         Enddo
         Call Group_end(group, updated=.false.)
         Call Slot_timer_stop(ST_STAB)
      Endif
    end Subroutine Stabilise_group

end Module slice_stabilise_mod
