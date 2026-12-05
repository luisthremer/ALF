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
!> No-op-when-not-built wrappers for the calls that main.F90 used to guard with #if.
!>
!> @details
!> One wrapper per guarded call, same order and arguments as before, so that main.F90 keeps every call and
!> has no #if. Tempering_* are empty without TEMPERING, Device_* are empty without ALF_GPU. In the final form
!> the Tempering_* wrappers belong to Global_mod and the Device_* ones to the GPU adapter (ADR 0007).
!--------------------------------------------------------------------
module qmc_hooks_mod

#if defined(TEMPERING)
  Use QMC_runtime_var, only: get_N_exchange_steps, get_N_Tempering_frequency, get_Tempering_calc_det
  Use Global_mod, only: Exchange_Step, Global_Tempering_init_obs, Global_Tempering_Pr
#endif
#ifdef ALF_GPU
  Use QMC_runtime_var, only: get_sequential, get_Sequential_MALA, get_Global_tau_MALA_moves, get_N_Global_tau_MALA
  Use qmc_setup_mod, only: Setup_gpu, Setup_gpu_stack
  Use qmc_init_mod, only: file_info
  Use gpu_obs_mod, only: gpu_obs_flush
  Use gpu_stab_mod, only: gpu_temper_pre, gpu_temper_post, gpu_walker_store, gpu_walker_load
  Use gpu_tau_mod, only: gpu_host_sweep
#endif
  Use qmc_walker_mod, only: qmc_walker_t
  Use device_memory_mod, only: Sync_sweep

  Implicit none
  private
  public :: Tempering_init_obs, Tempering_exchange, Tempering_print, &
       &    Device_setup, Device_upload, Device_load, Device_store, Device_to_host, Device_from_host, &
       &    Device_host_sweep, Device_obs_flush

contains

  !> @brief Sets the tempering acceptance to zero (TEMPERING only).
  Subroutine Tempering_init_obs()
#if defined(TEMPERING)
    Call Global_Tempering_init_obs
#endif
  end Subroutine Tempering_init_obs

  !> @brief Writes the tempering acceptance of the bin (TEMPERING without PARALLEL_PARAMS only).
  Subroutine Tempering_print()
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    Call Global_Tempering_Pr
#endif
  end Subroutine Tempering_print

  !> @brief Every N_Tempering_frequency sweeps: exchange configurations between parameter sets
  !> (TEMPERING without PARALLEL_PARAMS only).
  Subroutine Tempering_exchange(walker, NSW)
    Type (qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: NSW
#if defined(TEMPERING) && !defined(PARALLEL_PARAMS)
    IF (MOD(NSW,get_N_Tempering_frequency()) == 0) then
       Call Device_to_host(walker)
       CALL Exchange_Step(walker%Phase,walker%GR,walker%udvr, walker%udvl,walker%Stab_nt, walker%udvst, &
            &             get_N_exchange_steps(), get_Tempering_calc_det())
       Call Device_from_host(walker)
    endif
#endif
  end Subroutine Tempering_exchange

  !> @brief Device mirror of the model (first walker) or the reason why the GPU path stays inactive.
  Subroutine Device_setup(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
#ifdef ALF_GPU
    If (iw == 1) Call Setup_gpu(walkers(iw), file_info)
#endif
  end Subroutine Device_setup

  !> @brief UDV stacks and Green function of walker iw to the device stabilisation.
  Subroutine Device_upload(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
#ifdef ALF_GPU
    Call Setup_gpu_stack(walkers(iw))
    Call gpu_walker_store(iw, size(walkers))
#endif
  end Subroutine Device_upload

  !> @brief A sweep of walker iw begins (counted by the synchronisation points); makes walker iw's device state current.
  Subroutine Device_load(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
    Call Sync_sweep()
#ifdef ALF_GPU
    Call gpu_walker_load(iw, size(walkers))
#endif
  end Subroutine Device_load

  !> @brief Stores the current device state into walker iw's slot.
  Subroutine Device_store(walkers, iw)
    Type (qmc_walker_t), intent(inout) :: walkers(:)
    Integer, intent(in) :: iw
#ifdef ALF_GPU
    Call gpu_walker_store(iw, size(walkers))
#endif
  end Subroutine Device_store

  !> @brief Before host code that reads or writes G and the UDV stacks: make the host walker current.
  Subroutine Device_to_host(walker)
    Type (qmc_walker_t), intent(inout) :: walker
#ifdef ALF_GPU
    Call gpu_temper_pre(walker)
#endif
  end Subroutine Device_to_host

  !> @brief After such host code: copy the host walker back to the device.
  Subroutine Device_from_host(walker)
    Type (qmc_walker_t), intent(inout) :: walker
#ifdef ALF_GPU
    Call gpu_temper_post(walker)
#endif
  end Subroutine Device_from_host

  !> @brief Sequential and global-tau MALA act inside the sweep on the host G: switch to host sweeps (on) and back.
  Subroutine Device_host_sweep(walker, on)
    Type (qmc_walker_t), intent(inout) :: walker
    Logical, intent(in) :: on
#ifdef ALF_GPU
    If (get_sequential() .and. (get_Sequential_MALA() .or. get_Global_tau_MALA_moves() .or. get_N_Global_tau_MALA() > 0)) &
         & Call gpu_host_sweep(walker, on)
#endif
  end Subroutine Device_host_sweep

  !> @brief Adds the device observable accumulators to the host Obs_* (before Pr_obs normalises them).
  Subroutine Device_obs_flush()
#ifdef ALF_GPU
    Call gpu_obs_flush()
#endif
  end Subroutine Device_obs_flush

end module qmc_hooks_mod
