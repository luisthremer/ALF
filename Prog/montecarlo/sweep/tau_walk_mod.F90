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

Module tau_walk_mod

  !--------------------------------------------------------------------
  !> @brief The time-displaced measurements that the sweep calls for a walker group, Ltau = 1.
  !> @details Called by Sweep_down of qmc_sweep_mod. The walk itself, for both algorithms, is Tau_walk of tau_m_mod.
  !--------------------------------------------------------------------

  Use qmc_group_mod, only: walker_group_t
  Use qmc_walker_mod, only: qmc_walker_t, Walker_assert_ready
  Use measure_schedule_mod, only: measure_walk_t, Measure_walk, LOCAL_TAU
  Use Tau_m_mod, only: tau_pass_t, Tau_bind, Tau_run
  Use time_displaced_mod, only: Tau_step_on_device
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_TAUM, ST_TAUP
  Use group_ctx_mod, only: Group_error

  Implicit none
  private

  public :: Tau_p_group, Tau_m_group, Tau_forces_group

  contains

    !> @brief A time-displaced walk of the group from stabilisation slice nst (projector).
    Subroutine Tau_p_group(group, nst)
      Type (walker_group_t), intent(inout) :: group
      Integer,             intent(in)    :: nst
      Call Walk(group, nst, ST_TAUP)
    end Subroutine Tau_p_group

    !> @brief A time-displaced walk of the group from time slice 0 (finite temperature).
    Subroutine Tau_m_group(group)
      Type (walker_group_t), intent(inout) :: group
      Call Walk(group, 0, ST_TAUM)
    end Subroutine Tau_m_group

    !> @brief The walk from time slice 0 that computes the forces of every walker (Langevin, HMC) and measures equal-time
    !> observables on the slices first..last.
    Subroutine Tau_forces_group(group, first, last)
      Type (walker_group_t), intent(inout) :: group
      Integer, intent(in) :: first, last
      Call Walk(group, 0, first=first, last=last)
    end Subroutine Tau_forces_group

    !> @brief The walk of all walkers of a group, step by step.
    !> @details The host variant keeps its matrices in the walkers, so it gets one pass per walker. A device variant keeps
    !> them in the group and serves all lanes in one pass. The order of the steps is that of Tau_run in both cases.
    Subroutine Walk(group, start, timer, first, last)
      Type (walker_group_t), intent(inout) :: group
      Integer, intent(in) :: start
      Integer, optional, intent(in) :: timer            ! the step of a sweep that this walk is; the walk with forces is none
      Integer, optional, intent(in) :: first, last      ! slices of the equal-time measurements with forces
      Type (tau_pass_t), allocatable :: passes(:)
      Type (qmc_walker_t), pointer :: walkers(:), walker
      Type (measure_walk_t) :: range
      Integer :: iw

      walkers => group%walkers
      range = Measure_walk(LOCAL_TAU)
      If (present(first)) range%first = first
      If (present(last)) range%last = last
      If (present(timer)) Call Slot_timer_start(timer)
      Do iw = 1, size(walkers)
         If (walkers(iw)%NSTM /= walkers(1)%NSTM) Call Group_error("Walkers of a group with different stabilisation slices")
         If (any(walkers(iw)%Stab_nt /= walkers(1)%Stab_nt)) &
              & Call Group_error("Walkers of a group with different stabilisation slices")
      Enddo
      If (Tau_step_on_device()) then
         Allocate (passes(1))
         Call Tau_bind(passes(1), walkers, group%ctx%G)
      Else
         Allocate (passes(size(walkers)))
         Do iw = 1, size(walkers)
            walker => walkers(iw)
            Call Tau_bind(passes(iw), walker)
         Enddo
      Endif
      Call Tau_run(passes, walkers(1)%Stab_nt, start, range%first, range%last)
      If (present(timer)) Call Slot_timer_stop(timer)
      Do iw = 1, size(walkers)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    end Subroutine Walk
end Module tau_walk_mod
