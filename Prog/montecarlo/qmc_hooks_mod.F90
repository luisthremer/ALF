!  Copyright (C) 2016 - 2026 The ALF project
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
!> @brief
!> No-op-when-not-built wrappers for the GPU calls that main.F90 used to guard with #if.
!>
!> @details
!> One wrapper per guarded call, same order and arguments as before, so that main.F90 keeps every call and
!> has no #if. Device_* call the program variant device_path_mod (nothing without a device path) and, for the host
!> sweeps of MALA, the slot walker_sync.
!> The tempering steps are in tempering_mod.
!--------------------------------------------------------------------
module qmc_hooks_mod

  Use QMC_runtime_var, only: get_sequential, get_Sequential_MALA, get_Global_tau_MALA_moves, get_N_Global_tau_MALA, &
       &                     get_N_walkers
  Use qmc_init_mod, only: file_info
  Use device_path_mod, only: Device_path_setup => Device_setup, Device_setup_stack, Device_walker_store, &
       &                     Device_group_begin, Device_group_end, Device_walker_load, Device_path_obs_flush => Device_obs_flush
  Use slot_walker_sync_mod, only: Walker_host_sweep
  Use qmc_walker_mod, only: qmc_walker_t, Walker_assert_ready
  Use qmc_group_mod, only: walker_group_t
  Use device_memory_mod, only: Sync_sweep

  Implicit none
  private
  public :: Flush_diagnostics, Device_setup, Device_upload, Device_load, Device_store, Device_host_sweep, Device_obs_flush

contains

  !> @brief Drain rank output and verify each walker before committing a bin.
  Subroutine Flush_diagnostics(walkers)
    Use replay_mod, only: Replay_flush
    Use Trace_updates_mod, only: Trace_flush
    Type(qmc_walker_t), intent(in) :: walkers(:)
    Call Replay_flush(walkers%report)
    Call Trace_flush()
  End Subroutine Flush_diagnostics

  !> @brief Device mirror of the model (first walker) or the reason why the GPU path stays inactive.
  Subroutine Device_setup(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
    If (iw == 1) Call Device_path_setup(walkers(iw), file_info)
  end Subroutine Device_setup

  !> @brief UDV stacks and Green function of walker iw to the device stabilisation.
  Subroutine Device_upload(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
    Call Device_setup_stack(walkers(iw))
    Call Device_walker_store(walkers(iw), iw, size(walkers))
  end Subroutine Device_upload

  !> @brief A sweep of the walker group begins (one sweep per walker, counted by the synchronisation points); makes the
  !> group's device state current (the device path runs groups of one walker, device_path_mod).
  Subroutine Device_load(group)
    Type (walker_group_t), intent(inout) :: group
    Integer :: iw
    Do iw = 1, group%ctx%nw
       Call Sync_sweep()
       Call Walker_assert_ready(group%walkers(iw))
       Call Device_walker_load(group%walkers(iw), group%ctx%first+iw-1, get_N_walkers())
    Enddo
    Call Device_group_begin(group%walkers)
  end Subroutine Device_load

  !> @brief Stores the current device state of the walker group into the walkers' slots.
  Subroutine Device_store(group)
    Type (walker_group_t), intent(inout) :: group
    Integer :: iw
    Call Device_group_end(group%walkers)
    Do iw = 1, group%ctx%nw
       Call Device_walker_store(group%walkers(iw), group%ctx%first+iw-1, get_N_walkers())
       Call Walker_assert_ready(group%walkers(iw))
    Enddo
  end Subroutine Device_store

  !> @brief Sequential and global-tau MALA act inside the sweep on the host G: switch to host sweeps (on) and back, for
  !> every walker of the group.
  Subroutine Device_host_sweep(group, on)
    Type (walker_group_t), intent(inout) :: group
    Logical, intent(in) :: on
    Integer :: iw
    If (.not. (get_sequential() .and. (get_Sequential_MALA() .or. get_Global_tau_MALA_moves() .or. get_N_Global_tau_MALA() > 0))) &
         & return
    Do iw = 1, group%ctx%nw
       Call Walker_host_sweep(group%walkers(iw), on)   ! slot walker_sync
       Call Walker_assert_ready(group%walkers(iw))
    Enddo
  end Subroutine Device_host_sweep

  !> @brief Adds the device observable accumulators to the host Obs_* (before Pr_obs normalises them).
  Subroutine Device_obs_flush()
    Call Device_path_obs_flush()   ! named synchronisation point 'observables, end of bin'
  end Subroutine Device_obs_flush

end module qmc_hooks_mod
