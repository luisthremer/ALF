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
  !> @details Called by qmc_sweep_mod. Stabilise_group selects host concurrency by host_workers, which
  !> Sweep_parallel_setup of qmc_sweep_mod sets; all other groups take Stabilise_default.
  !--------------------------------------------------------------------

  Use qmc_group_mod, only: walker_group_t
  Use qmc_walker_mod, only: qmc_walker_t, Walker_assert_ready
  Use stabilisation_mod, only: Stab_begin, Stabilise, Stab_resident_begin, Stabilise_resident
  Use slot_walker_sync_mod, only: SYNC_G_WRAP, Walker_sync_group
  Use device_memory_mod, only: residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_BEGIN, ST_STAB

  Implicit none
  private

  public :: Stab_begin_group, Stabilise_group, host_workers

  ! Set by Sweep_parallel_setup of qmc_sweep_mod (hence not protected).
  Integer :: host_workers = 0  ! immutable after setup, zero when walker_parallel is off

  contains

    !> @brief Start of a sweep (slot stabilisation, Stab_begin) for every walker of the group.
    Subroutine Stab_begin_group(group, dir)
      Type (walker_group_t), intent(inout) :: group
      Type (qmc_walker_t), pointer :: walkers(:)
      Integer,             intent(in)    :: dir
      Integer :: iw,first
      walkers => group%walkers
      If (residence%shape%with_local) then
         Call Walker_sync_group(walkers,SYNC_G_WRAP,first)
         Call Stab_resident_begin(walkers,first,dir)
         Return
      Endif
      Do iw = 1, size(walkers)
         Call Slot_timer_start(ST_BEGIN)
         Call Stab_begin(walkers(iw), dir)
         Call Slot_timer_stop(ST_BEGIN)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    end Subroutine Stab_begin_group

    !> @brief Select host concurrency only for groups with more than one worker.
    !> @details All other groups follow the usual stabilisation schedule.
    Subroutine Stabilise_group(group, nst, dir)
      Use stabilisation_mod, only: Stabilise_parallel
      Type (walker_group_t), intent(inout) :: group
      Type (qmc_walker_t), pointer :: walkers(:)
      Integer,             intent(in)    :: nst, dir
      Integer :: iw
      walkers => group%walkers
      If (host_workers <= 1 .or. size(walkers) <= 1) then
         Call Stabilise_default(group, nst, dir)
         return
      Endif
      Call Slot_timer_start(ST_STAB)
      Call Stabilise_parallel(walkers, nst, dir, min(host_workers,size(walkers)))
      Call Slot_timer_stop(ST_STAB)
      Do iw = 1, size(walkers)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    end Subroutine Stabilise_group

    !> @brief Stabilisation at slice Stab_nt(nst) (Stabilise: slot, precision guard, phase) for every walker of the group.
    Subroutine Stabilise_default(group, nst, dir)
      Type (walker_group_t), intent(inout) :: group
      Type (qmc_walker_t), pointer :: walkers(:)
      Integer,             intent(in)    :: nst, dir
      Integer :: iw,first
      walkers => group%walkers
      If (residence%shape%with_local) then
         Call Walker_sync_group(walkers,SYNC_G_WRAP,first)
         Call Stabilise_resident(walkers,first,nst,dir)
         Return
      Endif
      Do iw = 1, size(walkers)
         Call Slot_timer_start(ST_STAB)
         Call Stabilise(walkers(iw), nst, dir)
         Call Slot_timer_stop(ST_STAB)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    end Subroutine Stabilise_default

end Module slice_stabilise_mod
