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
!> builds and releases the device mirror of the model and the walkers (Device_setup, Device_setup_stack, Device_finalize_walkers),
!> swaps the device state of the walkers (Device_walker_store / _load) and flushes the device observable accumulators
!> (Device_obs_flush). Without ALF_GPU every routine does nothing and no device variant is offered, so the slots keep
!> their host variants. Moved from qmc_setup_mod and qmc_hooks_mod (ticket luisthremer/ALF#30).
!--------------------------------------------------------------------
module device_path_mod

  Use qmc_walker_mod, only: qmc_walker_t
  Use shell_trace_mod, only: shell_trace_on, Shell_trace_enter, Shell_trace_leave, TRACE_PASS, TRACE_BEGIN, TRACE_WRAP, &
       &                     TRACE_STAB, TRACE_SYNC, TRACE_MEASURE, TRACE_TAU_M, TRACE_TAU_P, TRACE_UNKNOWN
  Use iso_fortran_env, only: int64
#ifdef ALF_GPU
  Use qmc_walker_mod, only: Walker_group_size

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
  Use device_memory_mod, only: nsigma_d, Sync_to_device, residence
  Use gpu_execution_mod, only: Execution_setup, Execution_upload, Execution_plan, Execution_begin, Execution_end, &
       & Execution_finish, Execution_observed
  Use gpu_state_mod, only: gpu_state_setup, gpu_state_finalize, gpu_active, Gpu_declare_settings, gpu_walkers_refused
  Use debug_config_mod, only: Debug_is
  Use gpu_wrap_mod, only: gpu_wrap_hook, Wrap_declare_settings
  Use gpu_lowrank_mod, only: gpu_lr_finalize
  Use program_variant_mod, only: tempering_enabled, parallel_params_enabled
  Use gpu_vxb_mod, only: Vxb_declare_settings
  Use gpu_update_mod, only: gpu_g_host_wrote, gpu_upd_finalize, Gpu_local_declare_settings, gpu_upd_coverage
  Use householder_qr_device_mod, only: Householder_qr_device_declare_settings
  Use gpu_stab_mod, only: gpu_stab_on, gpu_stab_setup, gpu_stab_prepare, gpu_stab_hook, gpu_stab_finalize, gpu_stab_put_udv, &
       &                  gpu_walker_finalize, gpu_walker_store, gpu_walker_load
  Use gpu_measure_mod, only: gpu_measure_setup, gpu_measure_finalize, gpu_measure_flush, Obs_declare_settings
  Use gpu_tau_mod, only: gpu_tau_group_pass, gpu_tau_setup, gpu_tau_on, gpu_tau_prepare, gpu_tau_finalize, Tau_device_declare_settings
  Use gpu_langevin_mod, only: Lang_declare_settings, gpu_lang_check, gpu_lang_finalize
  Use gpu_uprof_mod, only: st_tic, st_toc, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_SYNCG, ST_MEAS, ST_TAUM, ST_TAUP
#endif

  Implicit none
  private
  public :: Device_declare_local_update, Device_declare_stab, Device_declare_tau, Device_declare_other
  public :: Device_group_begin, Device_group_end, Device_group_tau, Device_finalize_walkers, Device_resident_requested, Device_gpu_build, &
       &    Device_walkers_refused
  public :: Device_setup, Device_setup_stack, Device_retire, Device_finalize, Device_walker_store, Device_walker_load, Device_obs_flush
  public :: Slot_timer_counts
  public :: Slot_timer_start, Slot_timer_stop, ST_SWEEP, ST_BEGIN, ST_WRAP, ST_STAB, ST_SYNCG, ST_MEAS, ST_TAUM, ST_TAUP
#ifndef ALF_GPU
  ! slot timers of the sweep (gpu_uprof_mod, debug namelist gpu_uprof) exist in GPU builds only; here the calls do nothing
  Integer, Parameter :: ST_SWEEP = 1, ST_BEGIN = 2, ST_WRAP = 3, ST_STAB = 8, ST_SYNCG = 9, ST_MEAS = 10, ST_TAUM = 11, ST_TAUP = 12
#endif

  ! timer calls of each step since the start of the run (Slot_timer_counts): always counted, so that a run with the trace of
  ! the shell can be compared with one without it
  Integer(int64) :: timer_calls(ST_TAUP) = 0

contains

  !> @brief Starts the slot timer i of the sweep (ticket #42; off unless gpu_uprof = "1" in the debug namelist of a GPU build)
  !> and tells the trace of the shell, if it is on (shell_trace_mod).
  Subroutine Slot_timer_start(i)
    Integer, intent(in) :: i
    timer_calls(i) = timer_calls(i) + 1
    If (shell_trace_on) Call trace_timer(i, .true.)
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
    If (shell_trace_on) Call trace_timer(i, .false.)
  end Subroutine Slot_timer_stop

  !> @brief Writes the route of the run in numbers to \p unit: the calls of each step of the sweep and, in a GPU build, the
  !> counted launches and the bytes copied. They do not depend on the trace of the shell.
  Subroutine Slot_timer_counts(unit)
#ifdef ALF_GPU
    Use gpu_wrap_mod, only: gpu_n_launch
    Use device_memory_mod, only: Sync_bytes, SYNC_SETUP, SYNC_RUN
#endif
    Integer, intent(in) :: unit
    Write(unit,'(A,I0)') 'sweep ', timer_calls(ST_SWEEP), 'stab_begin ', timer_calls(ST_BEGIN), 'wrap ', timer_calls(ST_WRAP), &
         & 'stabilise ', timer_calls(ST_STAB), 'sync ', timer_calls(ST_SYNCG), 'measure ', timer_calls(ST_MEAS), &
         & 'tau_m ', timer_calls(ST_TAUM), 'tau_p ', timer_calls(ST_TAUP)
#ifdef ALF_GPU
    Write(unit,'(A,I0)') 'launches ', gpu_n_launch, 'bytes ', Sync_bytes(SYNC_SETUP, '') + Sync_bytes(SYNC_RUN, '')
#endif
  end Subroutine Slot_timer_counts

  !> Hands a timer call to the trace of the shell, with the counters of device work that this build has.
  Subroutine trace_timer(i, start)
#ifdef ALF_GPU
    Use gpu_wrap_mod, only: gpu_n_launch
    Use device_memory_mod, only: Sync_bytes, SYNC_SETUP, SYNC_RUN
#endif
    Integer, intent(in) :: i
    Logical, intent(in) :: start
    Integer :: step
    Integer(int64) :: launches, bytes
    Select case (i)
    Case (ST_SWEEP); step = TRACE_PASS
    Case (ST_BEGIN); step = TRACE_BEGIN
    Case (ST_WRAP);  step = TRACE_WRAP
    Case (ST_STAB);  step = TRACE_STAB
    Case (ST_SYNCG); step = TRACE_SYNC
    Case (ST_MEAS);  step = TRACE_MEASURE
    Case (ST_TAUM);  step = TRACE_TAU_M
    Case (ST_TAUP);  step = TRACE_TAU_P
    Case default;    step = TRACE_UNKNOWN
    End select
    launches = 0
    bytes = 0
#ifdef ALF_GPU
    If (step == TRACE_PASS) then
       launches = gpu_n_launch
       bytes = Sync_bytes(SYNC_SETUP, '') + Sync_bytes(SYNC_RUN, '')
    Endif
#endif
    If (start) then
       Call Shell_trace_enter(step, launches, bytes)
    Else
       Call Shell_trace_leave(step, launches, bytes, Device_gpu_build())
    Endif
  end Subroutine trace_timer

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
    Type (qmc_walker_t), intent(inout) :: walker
    Character (len=*),   intent(in) :: file_info
#ifdef ALF_GPU
    If (Device_resident_requested()) then
       Call Execution_setup(walker,file_info)
       Call report_plan(file_info)
       Return
    Endif
    Call gpu_state_setup(walker, file_info)
    ! An unrequested group must never enter one walker's device mirror.
    If (gpu_active .and. Walker_group_size() > 1) then
       Write(error_unit,*) 'walker_group_size > 1 requires experimental gpu_resident or gpu_disable = .true.'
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
    If (gpu_active) Call gpu_wrap_hook(walker%sigma)
    ! device stabilisation (on iff the device update path is active), then its self-test / fault controls
    Call gpu_stab_setup(walker)
    Call gpu_stab_hook(walker%device, walker%sigma)
    ! one info line: device or host observables (the plans of ham%Obser / ham%ObserT recorded here)
    If (gpu_active) Call gpu_measure_setup(walker%sigma)
    ! device tau pass (needs the device stabilisation and the device tau observables): one info line
    If (gpu_active) Call gpu_tau_setup(walker)
    ! device coverage (ADR 0011): the steps registered above and by the slots; the strict setting stops a run with a host variant
    Call gpu_upd_coverage()
    Call report_plan(file_info)
#endif
  end Subroutine Device_setup

  !> @brief Whether this is a build with a GPU backend.
  Logical Function Device_gpu_build()
    Device_gpu_build=.false.
#ifdef ALF_GPU
    Device_gpu_build=.true.
#endif
  End Function Device_gpu_build

  !> @brief Whether setup will check the experimental resident schedule.
  Logical Function Device_resident_requested()
    Device_resident_requested=.false.
#ifdef ALF_GPU
    Device_resident_requested=Accel_get_log('gpu_resident')
#endif
  End Function

  !> @brief Whether the backend refuses this run's N_walkers > 1 (its walker limits); then \p reason is its text.
  !> @details For checks that must stop a run before its start is accepted; the device set-up asks again.
  Logical Function Device_walkers_refused(reason)
    Character(*), intent(inout) :: reason
    Device_walkers_refused=.false.
#ifdef ALF_GPU
    Device_walkers_refused=gpu_walkers_refused(reason)
#endif
  End Function Device_walkers_refused

#ifdef ALF_GPU
  Subroutine report_plan(file_info)
    Character(*), intent(in) :: file_info
    Call run_coverage()
    Call Coverage_set_path(gpu_active)
    Call Coverage_enforce(Accel_get_log('coverage_strict'), .true., file_info, is_root(Group_Comm))
    Call Coverage_report(file_info, is_root(Group_Comm), .true.)
    Call Execution_plan()
  End Subroutine report_plan
#endif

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
    Type (qmc_walker_t), intent(inout) :: walker
#ifdef ALF_GPU
    If (residence%shape%with_local) then
       Call Execution_upload(walker)
       Return
    Endif
    ! gpu_state_setup copied walker 1. Upload this owner's fields before using its device slot.
    If (gpu_active) then
       If (.not.walker%device%g%bound()) Call walker%device%g%acquire(walker%logical_id,walker%GR)
       nsigma_d = walker%sigma%f
       call Sync_to_device('fields, upload of the walker', size(nsigma_d), nsigma_d)
    Endif
    If (gpu_tau_on) Call gpu_tau_prepare(walker%device)
    If (gpu_stab_on) then
       Call gpu_stab_prepare(walker%device)
       ! H->D of udvst, udvl, udvr: built on the host once per run (Walker_init_stack, Walker_init_GR), the sweeps then keep them on the device;
       ! the wrapper also makes the tracked det(U) of every uploaded U (gpu_stab_mod)
       Call gpu_stab_put_udv(walker)
       ! Walker_init_GR wrote the host GR: the device copy is stale
       Call gpu_g_host_wrote(walker%device%g)
    Endif
    ! the host variants of langevin_forces and walker_sync cannot see device data: stop if one is chosen on an active path
    Call gpu_lang_check()
#endif
  end Subroutine Device_setup_stack

  !> @brief Invalidate the completed walker after its last checkpoint reader.
  Subroutine Device_retire(walker)
#ifdef ALF_GPU
    Use gpu_lowrank_mod, only: gpu_lr_pending
#endif
    Type(qmc_walker_t), intent(inout) :: walker
#ifdef ALF_GPU
    Call walker%device%require_idle()
    If (gpu_active) Call walker%device%g%retire(walker%logical_id,gpu_lr_pending())
#endif
  end Subroutine Device_retire

  !--------------------------------------------------------------------
  !> @brief
  !> Releases the device state (delayed/submatrix arrays, the stabilisation buffers, then the mirror). Called before
  !> Walker_dealloc.
  !--------------------------------------------------------------------
  Subroutine Device_finalize(walker, others)
    Use field_state_mod, only: update_counts_t
    Type(qmc_walker_t), intent(inout) :: walker
    Type(update_counts_t), intent(in), optional :: others(:)
#ifdef ALF_GPU
    Type(update_counts_t) :: total
    Call Device_retire(walker)
    total = walker%updates%gpu_counts
    If (present(others)) then
       total%site_proposals = total%site_proposals + sum(others%site_proposals)
       total%site_accepted = total%site_accepted + sum(others%site_accepted)
       total%proposals = total%proposals + sum(others%proposals)
       total%accepted = total%accepted + sum(others%accepted)
       total%flushes = total%flushes + sum(others%flushes)
       total%capacity = total%capacity + sum(others%capacity)
       total%forced = total%forced + sum(others%forced)
       total%fused = total%fused + sum(others%fused)
       total%blocks = total%blocks + sum(others%blocks)
    Endif
    Call gpu_lang_finalize()        ! info line with the device force passes, frees the device force buffers
    Call gpu_tau_finalize()
    Call gpu_measure_finalize()
    Call gpu_lr_finalize(total)          ! writes the update counts, frees the device arrays of the delayed/submatrix state
    Call gpu_upd_finalize()         ! frees G_st_d and the rank-r scratch of gpu_update_mod
    Call gpu_walker_finalize()
    Call gpu_stab_finalize()
    Call gpu_state_finalize(walker%device%g,total%site_proposals,total%site_accepted)
#endif
  end Subroutine Device_finalize

  !> @brief Check the complete group before any slot operates on it.
  Subroutine Device_group_begin(group)
    Type(qmc_walker_t), intent(inout) :: group(:)
#ifdef ALF_GPU
    Call Execution_begin(group)
#endif
  End Subroutine

  !> @brief Wait for the occupied range before lending scratch to another group.
  Subroutine Device_group_end(group)
    Type(qmc_walker_t), intent(inout) :: group(:)
#ifdef ALF_GPU
    Call Execution_end(group)
#endif
  End Subroutine

  !> @brief Run the finite-temperature pass on the locked resident group.
  Subroutine Device_group_tau(group,first)
    Type(qmc_walker_t), intent(inout), target :: group(:)
    Integer, intent(in) :: first
#ifdef ALF_GPU
    Call gpu_tau_group_pass(group,first)
#endif
  End Subroutine

  !> @brief Finish all owners before deallocation and the final run marker.
  Subroutine Device_finalize_walkers(walkers)
    Type(qmc_walker_t), intent(inout) :: walkers(:)
#ifdef ALF_GPU
    Integer :: iw
    Logical :: grouped
    grouped=residence%shape%with_local
    Call Execution_finish(walkers)
    If (.not.grouped) Then
       Do iw=2,size(walkers)
          Call Device_retire(walkers(iw))
       Enddo
       Call Device_finalize(walkers(1),walkers(2:)%updates%gpu_counts)
    Endif
    Call Execution_observed()
#endif
  End Subroutine

  !> @brief Stores the current device state into the slot of walker iw (of nw walkers).
  Subroutine Device_walker_store(walker, iw, nw)
    Type(qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: iw, nw
#ifdef ALF_GPU
    If (.not.residence%shape%with_local) Call gpu_walker_store(walker, iw, nw)
#endif
  end Subroutine Device_walker_store

  !> @brief Makes the device state of walker iw (of nw walkers) current.
  Subroutine Device_walker_load(walker, iw, nw)
    Type(qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: iw, nw
#ifdef ALF_GPU
    If (.not.residence%shape%with_local) Call gpu_walker_load(walker, iw, nw)
#endif
  end Subroutine Device_walker_load

  !> @brief Adds the device observable accumulators to the host Obs_* (named synchronisation point 'observables, end of bin').
  Subroutine Device_obs_flush()
#ifdef ALF_GPU
    Call gpu_measure_flush()
#endif
  end Subroutine Device_obs_flush

end module device_path_mod
