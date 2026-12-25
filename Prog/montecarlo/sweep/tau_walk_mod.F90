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
  Use accelerate_mod, only: Measure_on_device
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_TAU_M, Walker_sync_group
  Use device_memory_mod, only: residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_TAUM, ST_TAUP, Device_group_tau
  Use group_ctx_mod, only: Group_error

  Implicit none
  private

  public :: Tau_p_group, Tau_m_group

  contains

    !> @brief Projector: the walk around Thtrot, with G on slice Stab_nt(nst), after the synchronisation point sync
    !> (SYNC_G_TAU_P_STAB: the host walk reads udvr and GR, udvst came over at the exchange; SYNC_G_TAU_P_END: it reads
    !> GR, udvr was reset on the host).
    Subroutine Tau_p_group(group, nst, sync)
      Type (walker_group_t), intent(inout) :: group
      Integer,             intent(in)    :: nst, sync
      Call Walk_host(group%walkers, nst, sync, ST_TAUP)
    end Subroutine Tau_p_group

    !> @brief Finite temperature: the walk over all slices, with G on slice 0 (the host variant of time_displaced reads
    !> GR and udvst, exported at the exchange).
    Subroutine Tau_m_group(group)
      Type (walker_group_t), intent(inout) :: group
      Integer :: first
      If (residence%shape%with_local) then
         Call Walker_sync_group(group%walkers,SYNC_G_TAU_M,first)
         Call Device_group_tau(group%walkers,first)
         Return
      Endif
      Call Walk_host(group%walkers, 0, SYNC_G_TAU_M, ST_TAUM)
    end Subroutine Tau_m_group

    !> @brief The host walk of a group whose G is on slice Stab_nt(start).
    !> @details The walkers advance together. A device variant of time_displaced or measure without a resident group keeps
    !> one set of device work arrays for all walkers, so there they walk one after the other.
    Subroutine Walk_host(walkers, start, sync, timer)
      Type (qmc_walker_t), pointer, intent(in) :: walkers(:)
      Integer, intent(in) :: start, sync, timer
      Type (tau_pass_t), allocatable :: passes(:)
      Type (qmc_walker_t), pointer :: walker
      Type (measure_walk_t) :: walk
      Integer :: iw, lo, hi, width
      Logical :: on_dev

      walk = Measure_walk(LOCAL_TAU)
      width = size(walkers)
      If (Tau_step_on_device() .or. Measure_on_device()) width = 1
      Do lo = 1, size(walkers), width
         hi = min(lo+width-1, size(walkers))
         Call Slot_timer_start(timer)
         Allocate (passes(lo:hi))
         Do iw = lo, hi
            walker => walkers(iw)
            If (walker%NSTM /= walkers(lo)%NSTM) Call Group_error("Walkers of a group with different stabilisation slices")
            If (any(walker%Stab_nt /= walkers(lo)%Stab_nt)) &
                 & Call Group_error("Walkers of a group with different stabilisation slices")
            Call Walker_sync_g(walker, sync, on_dev)
            Call Tau_bind(passes(iw), walker)
         Enddo
         Call Tau_run(passes, walkers(lo)%Stab_nt, start, walk%first, walk%last)
         Deallocate (passes)
         Call Slot_timer_stop(timer)
         Do iw = lo, hi
            Call Walker_assert_ready(walkers(iw))
         Enddo
      Enddo
    end Subroutine Walk_host

end Module tau_walk_mod
