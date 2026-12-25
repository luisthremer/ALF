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
  !> @brief The time-displaced walks (Tau_p, Tau_m) that the sweep calls for a walker group, Ltau = 1.
  !> @details Called by Sweep_down of qmc_sweep_mod.
  !--------------------------------------------------------------------

  Use qmc_group_mod, only: walker_group_t
  Use qmc_walker_mod, only: qmc_walker_t, Walker_view, Walker_assert_ready
  Use measure_schedule_mod, only: measure_walk_t, Measure_walk, LOCAL_TAU
  Use Tau_m_mod, only: Tau_m
  Use Tau_p_mod, only: Tau_p
  Use slot_walker_sync_mod, only: Walker_sync_g, SYNC_G_TAU_M, Walker_sync_group
  Use device_memory_mod, only: residence
  Use device_path_mod, only: Slot_timer_start, Slot_timer_stop, ST_TAUM, ST_TAUP, Device_group_tau
  Use QMC_runtime_var, only: get_Nwrap

  Implicit none
  private

  public :: Tau_p_group, Tau_m_group

  contains

    !> @brief Projector, Ltau = 1: time-displaced measurement around Thtrot (Tau_p) of every walker of the group, after
    !> the synchronisation point sync (SYNC_G_TAU_P_STAB: the host Tau_p reads udvr and GR, udvst came over at the
    !> exchange; SYNC_G_TAU_P_END: it reads GR, udvr was reset on the host).
    Subroutine Tau_p_group(group, nst, sync)
      Type (walker_group_t), intent(inout) :: group
      Type (qmc_walker_t), pointer :: walkers(:)
      Integer,             intent(in)    :: nst, sync
      Integer :: iw
      Logical :: on_dev
      Type (measure_walk_t) :: walk
      walkers => group%walkers
      walk = Measure_walk(LOCAL_TAU)
      Do iw = 1, size(walkers)
         Call Slot_timer_start(ST_TAUP)
         Call Walker_sync_g(walkers(iw), sync, on_dev)
         Call tau_p (walkers(iw)%tau, walkers(iw)%Langevin_HMC, walkers(iw)%cgr, walkers(iw)%measure, [Walker_view(walkers(iw))],  walkers(iw)%udvl, walkers(iw)%udvr, walkers(iw)%udvst, walkers(iw)%GR, walkers(iw)%PHASE, walkers(iw)%NSTM, &
              &       walkers(iw)%STAB_NT, NST,  walk%first, walk%last )
         Call Slot_timer_stop(ST_TAUP)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    end Subroutine Tau_p_group

    !> @brief Finite temperature, Ltau = 1: time-displaced measurements (Tau_m) of every walker of the group, after the
    !> synchronisation point (the host variant of time_displaced reads GR and udvst, exported at the exchange).
    Subroutine Tau_m_group(group)
      Type (walker_group_t), intent(inout) :: group
      Type (qmc_walker_t), pointer :: walkers(:)
      Integer :: iw,first
      Logical :: on_dev
      Type (measure_walk_t) :: walk
      walkers => group%walkers
      If (residence%shape%with_local) then
         Call Walker_sync_group(walkers,SYNC_G_TAU_M,first)
         Call Device_group_tau(walkers,first)
         Return
      Endif
      walk = Measure_walk(LOCAL_TAU)
      Do iw = 1, size(walkers)
         Call Slot_timer_start(ST_TAUM)
         Call Walker_sync_g(walkers(iw), SYNC_G_TAU_M, on_dev)
         Call TAU_M(walkers(iw)%tau, walkers(iw)%Langevin_HMC, walkers(iw)%device, walkers(iw)%measure, [Walker_view(walkers(iw))],  walkers(iw)%udvst, walkers(iw)%GR, walkers(iw)%PHASE, walkers(iw)%NSTM, get_Nwrap(), walkers(iw)%STAB_NT, &
              &      walk%first, walk%last )
         Call Slot_timer_stop(ST_TAUM)
         Call Walker_assert_ready(walkers(iw))
      Enddo
    end Subroutine Tau_m_group

end Module tau_walk_mod
