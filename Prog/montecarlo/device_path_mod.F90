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
!> @author
!> ALF-project
!
!> @brief
!> Program variant "device path" (ALF_GPU): the one module of the simulation outside the device variants that knows
!> whether the build has a device path (ADR 0007, program variants in their own module).
!>
!> @details
!> Offers the device variants of the slots (Device_declare_*, called by Setup_accel in the order the defaults need),
!> builds and releases the device mirror of the model and the walkers (Device_setup, Device_setup_stack, Device_finalize),
!> swaps the device state of the walkers (Device_walker_store / _load) and flushes the device observable accumulators
!> (Device_obs_flush). Without ALF_GPU every routine does nothing and no device variant is offered, so the slots keep
!> their host variants. Moved from qmc_setup_mod and qmc_hooks_mod (ticket luisthremer/ALF#30).
!--------------------------------------------------------------------
module device_path_mod

  Use qmc_walker_mod, only: qmc_walker_t
#ifdef ALF_GPU
  Use qmc_walker_mod, only: Walker_group_size
  Use Hamiltonian_main, only: nsigma, Ndim, N_FL, N_FL_eff, Op_V, Projector, S0_slice_local, reconstruction_needed
  Use QMC_runtime_var, only: get_N_walkers, get_Propose_S0, get_N_Global_tau, get_N_Global_tau_MALA, get_Ltau, get_sequential, get_Langevin
  Use Wrapgr_mod, only: Wrapgr_group_supported
  Use replay_mod, only: Replay_on, replay_mode
  Use device_memory_mod, only: Dev_group_open, Dev_group_close, wg_g
  Use gpu_state_mod, only: info_line, hop_big, td_any
  Use gpu_update_mod, only: gpu_g_host, gpu_upd_enabled
  Use gpu_measure_mod, only: gpu_measure_eq_dev
  Use gpu_vxb_mod, only: group_local_launches
  Use gpu_wrap_mod, only: group_hop_launches
  Use accel_coverage_mod, only: COV_DEVICE
  Use QMC_runtime_var, only: get_Nt_sequential_end, get_Nt_sequential_start, get_Sequential_MALA, get_Global_tau_MALA_moves, &
       &                     get_Global_moves, get_HMC, get_Global_MALA_moves
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use iso_fortran_env, only: error_unit
  Use lowrank_update_mod, only: Lowrank_init
  Use accel_config_mod, only: Accel_get_str, Accel_get_int, Accel_get_log
  Use accel_coverage_mod, only: Coverage_enforce, Coverage_report, Coverage_add, Coverage_set_path, COV_HOST
  Use comm_mod, only: is_root
  Use Hamiltonian_main, only: Group_Comm
  Use accelerate_mod, only: Local_update_on_device
  Use device_memory_mod, only: nsigma_d, Sync_to_device
  Use gpu_state_mod, only: gpu_state_setup, gpu_state_finalize, gpu_active, Gpu_declare_settings
  Use debug_config_mod, only: Debug_is
  Use gpu_wrap_mod, only: gpu_wrap_hook, Wrap_declare_settings
  Use gpu_lowrank_mod, only: gpu_lr_finalize
  Use program_variant_mod, only: tempering_enabled, parallel_params_enabled
  Use gpu_vxb_mod, only: Vxb_declare_settings
  Use gpu_update_mod, only: gpu_g_host_wrote, gpu_upd_finalize, Gpu_local_declare_settings, gpu_upd_coverage
  Use householder_qr_device_mod, only: Householder_qr_device_declare_settings
  Use gpu_stab_mod, only: gpu_stab_on, gpu_stab_setup, gpu_stab_hook, gpu_stab_finalize, gpu_stab_put_udv, &
       &                  gpu_walker_finalize, gpu_walker_store, gpu_walker_load
  Use gpu_measure_mod, only: gpu_measure_setup, gpu_measure_finalize, gpu_measure_flush, Obs_declare_settings
  Use gpu_tau_mod, only: gpu_tau_setup, gpu_tau_finalize, Tau_device_declare_settings
  Use gpu_langevin_mod, only: Lang_declare_settings, gpu_lang_check, gpu_lang_finalize
  Use gpu_uprof_mod, only: st_tic, st_toc, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_SYNCG, ST_MEAS, ST_TAUM, ST_TAUP
#endif

  Implicit none
  private
  public :: Device_declare_local_update, Device_declare_stab, Device_declare_tau, Device_declare_other
  public :: Device_group_enter, Device_group_leave
  public :: Device_setup, Device_setup_stack, Device_finalize, Device_walker_store, Device_walker_load, Device_obs_flush
  public :: Slot_timer_start, Slot_timer_stop, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_SYNCG, ST_MEAS, ST_TAUM, ST_TAUP
#ifndef ALF_GPU
  ! slot timers of the sweep (gpu_uprof_mod, debug namelist gpu_uprof) exist in GPU builds only; here the calls do nothing
  Integer, Parameter :: ST_SWEEP = 1, ST_BEGIN = 2, ST_WRAP = 3, ST_STAB = 8, ST_SYNCG = 9, ST_MEAS = 10, ST_TAUM = 11, ST_TAUP = 12
#endif

contains

  !> @brief Starts the slot timer i of the sweep (ticket #42; off unless gpu_uprof = "1" in the debug namelist of a GPU build).
  Subroutine Slot_timer_start(i)
    Integer, intent(in) :: i
#ifdef ALF_GPU
    Call st_tic(i)
#endif
  end Subroutine Slot_timer_start

  !> @brief Stops the slot timer i of the sweep (the device is synchronised first when the timers are on).
  Subroutine Slot_timer_stop(i)
    Integer, intent(in) :: i
#ifdef ALF_GPU
    Call st_toc(i)
#endif
  end Subroutine Slot_timer_stop

  !--------------------------------------------------------------------
  !> @brief
  !> Offers the device variants of local_update (plain names, the default of a GPU build) and returns the suffix of the
  !> host variants: '_host' in a GPU build, '' otherwise (Lowrank_declare_settings(host_suffix) comes next).
  !--------------------------------------------------------------------
  Subroutine Device_declare_local_update(host_suffix)
    Character (len=*), intent(out) :: host_suffix
    host_suffix = ''
#ifdef ALF_GPU
    Call Gpu_local_declare_settings()
    host_suffix = '_host'
#endif
  end Subroutine Device_declare_local_update

  !> @brief Offers the device variant of the stabilisation scheme householder_qr (after the host variant).
  Subroutine Device_declare_stab()
#ifdef ALF_GPU
    Call Householder_qr_device_declare_settings()
#endif
  end Subroutine Device_declare_stab

  !> @brief Offers the device variant of time_displaced (after the host variant).
  Subroutine Device_declare_tau()
#ifdef ALF_GPU
    Call Tau_device_declare_settings()
#endif
  end Subroutine Device_declare_tau

  !> @brief The settings of the device path and the device variants of langevin_forces and walker_sync.
  Subroutine Device_declare_other()
#ifdef ALF_GPU
    Call Gpu_declare_settings()
    Call Wrap_declare_settings()
    Call Vxb_declare_settings()
    Call Obs_declare_settings()
    Call Lang_declare_settings()
#endif
  end Subroutine Device_declare_other

  !--------------------------------------------------------------------
  !> @brief
  !> Builds the device mirror for the model and the walker layout, or records in the info file why the device path stays
  !> inactive (gpu_state_mod). Called between Walker_alloc and Walker_init_stack. If the path is active it also runs the
  !> gpu_wrap_mod hook (kernel tuning variables, self-test) and sets up the device stabilisation (gpu_stab_mod; its hook
  !> runs the self-test and arms the fault controls).
  !--------------------------------------------------------------------
  Subroutine Device_setup(walker, file_info)
    Type (qmc_walker_t), intent(in) :: walker
    Character (len=*),   intent(in) :: file_info
#ifdef ALF_GPU
    Call gpu_state_setup(walker, file_info)
    If (Accel_get_str('Sequential_scheme') == 'group_device' .or. Accel_get_str('propagate_slice') == 'group_device') then
       Call setup_group()
    elseif (gpu_active .and. Walker_group_size() > 1) then
       Write(error_unit,*) 'walker_group_size > 1 is not supported (yet) on the device path: set walker_group_size = 1 or gpu_disable = .true.'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    If (gpu_active .and. .not. Local_update_on_device()) then
       Write(error_unit,*) 'Sequential_scheme = ', trim(Accel_get_str('Sequential_scheme')), ' is a host variant: it needs the GPU path off (gpu_disable = .true.)'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
    ! P2.6.2: Sequential_scheme = auto on the device path follows the GPU rule (submatrix, or standard with non-diagonal
    ! vertices): re-resolve it here, once the path is known to be active (the CPU rule of Setup_update_schemes stays otherwise)
    If (gpu_active .and. Accel_get_str('Sequential_scheme') == 'auto') &
         & Call Lowrank_init(Accel_get_str('Sequential_scheme'), Accel_get_int('N_delay'), get_Nt_sequential_start(), get_Nt_sequential_end(), &
         &                   file_info=file_info, on_device=.true.)
    ! kernel tuning settings and, with gpu_selftest = 2 of the debug namelist, the device wrap self-test
    If (gpu_active) Call gpu_wrap_hook()
    ! device stabilisation (on iff the device update path is active), then its self-test / fault controls
    Call gpu_stab_setup(walker)
    Call gpu_stab_hook()
    ! one info line: device or host observables (the plans of ham%Obser / ham%ObserT recorded here)
    If (gpu_active) Call gpu_measure_setup()
    ! device tau pass (needs the device stabilisation and the device tau observables): one info line
    If (gpu_active) Call gpu_tau_setup(walker)
    ! device coverage (ADR 0011): the steps registered above and by the slots; the strict setting stops a run with a host variant
    If (allocated(wg_g)) then
       Call Coverage_add('stab_scheme', 'stabilisation per walker', merge(COV_DEVICE,COV_HOST,gpu_stab_on), &
            & 'device stabilisation inactive')
       Call Coverage_add('measure', 'measurement per walker', merge(COV_DEVICE,COV_HOST,gpu_measure_eq_dev()), &
            & 'device measurement inactive')
    endif
    Call gpu_upd_coverage()
    Call run_coverage()
    Call Coverage_set_path(gpu_active)
    Call Coverage_enforce(Accel_get_log('coverage_strict'), .true., file_info, is_root(Group_Comm))
    Call Coverage_report(file_info, is_root(Group_Comm), .true.)
#endif
  end Subroutine Device_setup

#ifdef ALF_GPU
  ! The two group slots share a resident G. Refuse an incomplete pair or a sweep that would bypass either slot.
  Subroutine setup_group()
    Integer :: st
    Logical :: ok
    Character(len=160) :: reason
    ok = gpu_active .and. Walker_group_size() > 1 .and. Accel_get_str('Sequential_scheme') == 'group_device' .and. &
         & Accel_get_str('propagate_slice') == 'group_device'
    If (ok) ok = gpu_upd_enabled() .and. get_sequential() .and. .not. Projector .and. get_Ltau() == 0 .and. &
         & .not. (get_Global_moves() .or. get_Global_tau_MALA_moves() .or. get_Global_MALA_moves() .or. get_HMC())
    If (ok) ok = .not. get_Langevin() .and. .not. (tempering_enabled .and. .not. parallel_params_enabled)
    If (ok) ok = Wrapgr_group_supported(get_Propose_S0(), get_Nt_sequential_start(), get_Nt_sequential_end(), &
         & get_N_Global_tau(), get_Sequential_MALA(), get_N_Global_tau_MALA(), reason)
    If (ok) ok = S0_slice_local .and. .not. reconstruction_needed .and. N_FL == N_FL_eff .and. N_FL <= 2 .and. &
         & all(Op_V%N == 1) .and. all(Op_V%N_non_zero == 1) .and. .not. td_any .and. .not. any(hop_big)
    If (ok) then
       If (Replay_on()) ok = replay_mode == 2
    endif
    If (.not. ok) then
       Write(error_unit,*) 'group_device requires both group slots, an active device, width > 1, discrete rank-one ', &
            & 'local sweeps, static small hopping blocks, Ltau=0 and no recording'
       Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    Call Dev_group_open(Ndim, N_FL, size(Op_V,1), Walker_group_size(), st)
    If (st /= 0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end Subroutine setup_group
#endif

  !> @brief Restore one walker for a per-walker step between group calls.
  !> @details The stack is private to the walker. The preceding group pass owns the latest G and fields.
  !> Measurements only read G and fields. Leave all stacks in their slots for that step.
  Subroutine Device_group_enter(walker, with_stack)
    Type (qmc_walker_t), intent(in) :: walker
    Logical, intent(in) :: with_stack
#ifdef ALF_GPU
    If (.not. allocated(wg_g)) return
    If (with_stack) Call gpu_walker_load(1 + mod(walker%chain, get_N_walkers()), get_N_walkers())
    nsigma_d(:,:) = nsigma%f
    Call Sync_to_device('fields, group walker', size(nsigma_d), nsigma_d)
    Call gpu_g_host_wrote()
    ! walker_sync and gpu_stab_cgr upload the new G when needed.
#endif
  end Subroutine Device_group_enter

  !> @brief Save the private stack and return the current G to the group.
  Subroutine Device_group_leave(walker)
    Type (qmc_walker_t), intent(inout) :: walker
#ifdef ALF_GPU
    If (.not. allocated(wg_g)) return
    Call gpu_g_host(walker%GR)
    Call gpu_walker_store(1 + mod(walker%chain, get_N_walkers()), get_N_walkers())
#endif
  end Subroutine Device_group_leave

  !> The parts of a device run that are host code by construction, registered where the run accepts them (device coverage,
  !> ADR 0011): the sweeps of sequential and global-tau MALA (gpu_host_sweep), the global moves, the determinants of HMC and
  !> global MALA. Only with an active device path (else the entry of the inactive path says it).
  Subroutine run_coverage()
#ifdef ALF_GPU
    Logical :: seq_mala, tau_mala, hmc_det
    If (.not. gpu_active) return
    seq_mala = get_Sequential_MALA(); tau_mala = get_Global_tau_MALA_moves(); hmc_det = get_HMC() .or. get_Global_MALA_moves()
    ! debug-only faults (ALF_GPU_FAULT, debug builds): the report behaves as if the run used the update, for the S4 tests of
    ! the registration (these updates need a continuous-field model)
    If (Debug_is('gpu_fault', 'mala-seq')) seq_mala = .true.
    If (Debug_is('gpu_fault', 'mala-tau')) tau_mala = .true.
    If (Debug_is('gpu_fault', 'hmc')) hmc_det = .true.
    If (seq_mala) Call Coverage_add('Sequential_scheme', 'sequential MALA sweeps', COV_HOST, &
         & 'the sweeps run on the host G (gpu_host_sweep)')
    If (tau_mala) Call Coverage_add('Sequential_scheme', 'global tau MALA sweeps', COV_HOST, &
         & 'the sweeps run on the host G (gpu_host_sweep)')
    If (get_Global_moves()) Call Coverage_add('walker_sync', 'global moves (Global_Updates)', COV_HOST, &
         & 'host code, bracketed by the walker copies of the slot walker_sync')
    If (hmc_det) Call Coverage_add('langevin_forces', 'fermion determinants of HMC / global MALA', &
         & COV_HOST, 'Compute_Fermion_Det on a storage rebuilt on the host')
    If (tempering_enabled .and. .not. parallel_params_enabled) Call Coverage_add('walker_sync', 'tempering exchange (Exchange_Step)', &
         & COV_HOST, 'host code, bracketed by the walker copies of the slot walker_sync (gpu_temper_pre / gpu_temper_post)')
#endif
  end Subroutine run_coverage

  !--------------------------------------------------------------------
  !> @brief
  !> Hands the host stacks built by Walker_init_stack and the Green function of Walker_init_GR over to the device
  !> stabilisation. Called once per walker, after Walker_init_GR. Does nothing if the device stabilisation is off.
  !--------------------------------------------------------------------
  Subroutine Device_setup_stack(walker)
    Type (qmc_walker_t), intent(in) :: walker
#ifdef ALF_GPU
    ! fields of the active walker (gpu_state_setup copied those of walker 1; with N_walkers > 1 every walker has its own)
    If (gpu_active) then
       nsigma_d = nsigma%f
       call Sync_to_device('fields, upload of the walker', size(nsigma_d), nsigma_d)
    Endif
    If (gpu_stab_on) then
       ! H->D of udvst, udvl, udvr: built on the host once per run (Walker_init_stack, Walker_init_GR), the sweeps then keep them on the device;
       ! the wrapper also makes the tracked det(U) of every uploaded U (gpu_stab_mod)
       Call gpu_stab_put_udv(walker)
       ! Walker_init_GR wrote the host GR: the device copy is stale
       Call gpu_g_host_wrote()
    Endif
    ! the host variants of langevin_forces and walker_sync cannot see device data: stop if one is chosen on an active path
    Call gpu_lang_check()
#endif
  end Subroutine Device_setup_stack

  !--------------------------------------------------------------------
  !> @brief
  !> Releases the device state (delayed/submatrix arrays, the stabilisation buffers, then the mirror). Called before
  !> Walker_dealloc.
  !--------------------------------------------------------------------
  Subroutine Device_finalize()
#ifdef ALF_GPU
    Character(len=100) :: line
    If (allocated(wg_g)) then
       Write(line,'(A,I0)') 'Grouped local launches: ', group_local_launches
       Call info_line(trim(line))
       Write(line,'(A,I0)') 'Grouped hopping launches: ', group_hop_launches
       Call info_line(trim(line))
       Call Dev_group_close()
    endif
    Call gpu_lang_finalize()        ! info line with the device force passes, frees the device force buffers
    Call gpu_tau_finalize()
    Call gpu_measure_finalize()
    Call gpu_lr_finalize()          ! writes the update counts, frees the device arrays of the delayed/submatrix state
    Call gpu_upd_finalize()         ! frees G_st_d and the rank-r scratch of gpu_update_mod
    Call gpu_walker_finalize()
    Call gpu_stab_finalize()
    Call gpu_state_finalize()
#endif
  end Subroutine Device_finalize

  !> @brief Stores the current device state into the slot of walker iw (of nw walkers).
  Subroutine Device_walker_store(iw, nw)
    Integer, intent(in) :: iw, nw
#ifdef ALF_GPU
    Call gpu_walker_store(iw, nw)
#endif
  end Subroutine Device_walker_store

  !> @brief Makes the device state of walker iw (of nw walkers) current.
  Subroutine Device_walker_load(iw, nw)
    Integer, intent(in) :: iw, nw
#ifdef ALF_GPU
    Call gpu_walker_load(iw, nw)
#endif
  end Subroutine Device_walker_load

  !> @brief Adds the device observable accumulators to the host Obs_* (named synchronisation point 'observables, end of bin').
  Subroutine Device_obs_flush()
#ifdef ALF_GPU
    Call gpu_measure_flush()
#endif
  end Subroutine Device_obs_flush

end module device_path_mod
