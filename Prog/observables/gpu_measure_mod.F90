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
!> Device variant 'openmp_offload' of the slot measure (ticket luisthremer/ALF#28, option C). Compiled only with -DALF_GPU.
!>
!> @details
!> The variant evaluates the model's own ham%Obser / ham%ObserT on device-resident Green functions: the model reads G
!> only through the Predefined_Obs helpers (it declared so with Predefined_Obs_set_helpers_only), and the helpers hand
!> each formula to this engine (Predefined_Obs_device). No model and no observable layout is known here.
!>  * Set-up (gpu_measure_setup, end of Setup_gpu): ham%Obser and ham%ObserT run once on dummy data in RECORD mode (the
!>    destinations are a disposable copy of the layout); the helpers record the plan: Wick terms of scalar and local
!>    formulas, the correlation kind and index table of each predefined correlation, dimer bond tables. The plan runs on
!>    the device if every step has a kernel here; otherwise the model is measured on the host, and the info line gives
!>    the reason (a host-only helper names its formula).
!>  * Residency rule: Measure_eq_dev / Measure_tau_dev measure on the device only if handed the device arrays (G_d; GT0_d of
!>    the tau pass), else they call the host variant (every host path of a GPU run unchanged).
!>  * Run: Symm is applied on the device (static hopping; a time-dependent Symm keeps the host variant), then ham%Obser /
!>    ham%ObserT run in RUN mode on the device arrays. Scalars come back as device reductions (one complex number per
!>    helper call); correlations and local observables accumulate on the device; gpu_measure_flush (hook Device_obs_flush,
!>    named synchronisation point 'observables, end of bin') adds them into the host observables before Pr_obs.
!> Kernels: generic Wick-term sums; the correlation sums of the predefined Green, SpinSUN, Den, SpinMz (one gather per output
!> element, partner table o_jc of Latt%imj, index table of List); the dimer and cotunneling of N_FL = 1 with N_SUN = 2, 4, 6, 8
!> and the dimer of N_FL = 2 (the cases of the host formulas); the backend's own
!> kernel for the correlations (kernel table kn_corr, accel_kernels_mod) when the layout fits. Summation order differs from the
!> host at the 1e-13 level.
!> Fourier transform of every tau-resolved lattice observable in Print_bin_Latt: gpu_ft_latt (hook Obs_FT_hook), one ZGEMM
!> with the phase table per observable and bin; gpu_hostft keeps the host transform.
!> Negative control ALF_GPU_FAULT=obs: device scalars and weights times 1 + 1e-3. Debug switch ALF_GPU_NOOBS=1: host variant.
!--------------------------------------------------------------------
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module gpu_measure_mod
  Use iso_fortran_env, only: output_unit, error_unit, int64
  Use iso_c_binding, only: c_loc, c_associated, c_ptr
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Lattices_v3, only: Lattice, Iscalar
  Use Observables, only: Obs_FT_hook, observable_set
  Use Hamiltonian_main, only: Observable_destination, Observable_owner_bounds
  Use Hamiltonian_main, only: ham, Obs_scal, Obs_eq, Obs_tau, Obs_local, reconstruction_needed, Symm
  Use QMC_runtime_var, only: get_Langevin, get_HMC, get_Global_MALA_moves, get_Ltau
  Use accel_kernels_mod, only: kn_corr, kn_corr_note, kn_tcorr
  Use linalg_mod, only: la_zgemm
  Use accel_coverage_mod, only: Coverage_add, COV_DEVICE, COV_HOST, COV_ASSISTED
  Use accel_config_mod, only: Accel_declare_flag, Accel_get_log, ACCEL_STABLE, Accel_limit
  Use accelerate_mod, only: Measure_add, Measure_on_device
Use measure_mod, only: Measure_eq_host, Measure_tau_host
  Use device_memory_mod, only: Dev_map_ft_phase, Dev_map_ft_work, Dev_map_obs, Dev_map_obs_gw, Dev_map_obs_tau, &
       &                       Dev_map_obs_ts, Dev_map_symm, Dev_unmap_ft_phase, Dev_unmap_ft_work, Dev_unmap_obs, &
       &                       Dev_unmap_obs_gw, Dev_unmap_obs_tau, Dev_unmap_obs_ts, Dev_unmap_symm, G_d, GT0_d, &
       &                       o_jc, ob_ti, ob_te, ob_tc, ob_tg, ob_vacc, ob_tx, ob_w, acc, acc0, tacc, tacc0, Asy, Bsy, &
       &                       Tmp, Gw, Ts, &
       &                       ft_P, ft_X, ft_Y, Sync_to_device, Sync_to_device_r, Sync_to_host
  Use gpu_state_mod, only: gpu_active, td_symm_active, info_line
  Use debug_config_mod, only: Debug_is
  Use gpu_stab_mod, only: gpu_stab_on
  Use gpu_wrap_mod, only: gpu_symm_build, gpu_symm_copy, gpu_group_symm
  Use resident_layout_mod, only: resident_shape_t, Resident_error, Resident_add
  Use device_memory_mod, only: Dev_obs_table_bytes, Dev_resident_idle, Dev_resident_origin, Dev_resident_active, &
       & residence, Sync_skipped, ob_scalar_d, ob_weight_d
  Use Predefined_Obs_device, only: obs_helpers_only, obs_steps, obs_te, obs_tc, obs_tg, obs_ti, obs_refs, obs_imj, &
       &                           obs_nterm, obs_ntarget, obs_nti, obs_nref, obs_plan_lo, obs_plan_hi, OBS_PLAN_EQ, &
       &                           OBS_PLAN_TAU, OBS_STEP_GRC, OBS_STEP_SCAL, OBS_STEP_VEC, OBS_STEP_CORR, OBS_STEP_TCORR, &
       &                           OBS_STEP_DIMER, OBS_STEP_HOST, OBS_GREEN, OBS_SPINSUN, OBS_DEN, OBS_SPINMZ, OBS_GRC, &
       &                           OBS_GR, Obs_dev_record_begin, Obs_dev_record_end, Obs_dev_run_begin, Obs_dev_run_end, &
       &                           Obs_dev_install, Obs_dev_reset, Obs_dev_resolve_channels, OBS_STEP_TBOND, OBS_STEP_WSUM, OBS_STEP_WCORR, &
       &                           OBS_STEP_RECON, OBS_STEP_TRECON, OBS_TDIMER, OBS_COTUN, OBS_PARITY, OBS_GSIGN, &
       &                           OBS_RC_COPY, OBS_RC_PH, obs_tx, obs_ntx
  Use Observables, only: Obser_Vec, Obser_Latt, Obser_Latt_local
  Implicit none
  Private
  Public :: Obs_declare_settings, gpu_measure_setup, gpu_measure_flush, gpu_measure_finalize, gpu_measure_eq_dev, &
       &    gpu_measure_tau_dev, gpu_measure_register_tau, gpu_measure_g_dev, Measure_eq_dev, Measure_tau_dev, gpu_ft_latt
  Public :: gpu_measure_pool_bytes, gpu_measure_group_plan, gpu_measure_group_setup, gpu_measure_group_stats
  !> @brief Slot counters for the lifetime of a grouped measurement plan.
  !> @details Counts describe operations before scaling by the width. The
  !> transfers are small reduced values and weights or complete bin flushes.
  Type, public :: group_measure_stats_t
     Integer :: width=0
     Integer(int64) :: eq=0, tau=0, scalar=0, vec=0, corr=0, tcorr=0, recon=0, flush=0
     Integer(int64) :: scalar_bytes=0, weight_bytes=0, bin_bytes=0
     Logical :: on_host=.false.      ! the host variant measures on fetched Green functions
  End type
  Type(group_measure_stats_t) :: m_counts
  Integer(int64), public, protected :: gpu_individual_eq=0,gpu_individual_tau=0, gpu_scalar_map_bytes=0
  Integer(int64) :: m_flushed_eq,m_flushed_tau
  Public :: k_corr                                   ! test hook (testsuite/GPU.tests/56-kernel-table)
  Public :: gpu_measure_plan_ok                      ! test hook (testsuite/GPU.tests/53-gpu-obs, mode plan)

  Logical, Save :: m_eq = .false., m_tau = .false.   ! the eq / tau plan runs on the device
  Logical, Save :: m_dev = .false., m_tdev = .false. ! device pools allocated
  Logical, Save :: m_fetch = .false.                 ! resident group: G goes to the host, the host variant measures
  Logical, Save :: m_fault = .false., m_symm = .false.
  Logical, Save :: symm_built = .false.
  Logical, Save :: m_msf = .false.                 ! gpu_meas_symm_fact: Symm of the measurement by the group kernels (gpu_symm_copy)
  Integer, Save :: m_N = 0, m_nb = 0, m_Nt = 0, m_neslot = 0, m_ntslot = 0, m_nd = 0, m_nfl = 0
  ! Shape of this rank's persistent pools. Slots within one plan are shared
  ! metadata. Each destination supplies its own offset inside the pools.
  Integer, Save :: m_first = 0, m_owners = 1
  Integer, Allocatable, Save :: m_eslot(:), m_tslot(:)   ! pool slot of an observable (obs_refs) in acc / tacc, 0 none
  Real (Kind=Kind(0.d0)), Save :: m_ff = 1.d0              ! 1 + 1e-3 with ALF_GPU_FAULT=obs
  Integer, Allocatable, Save :: ft_list(:,:), ft_listk(:,:)
  ! for the device coverage: observables that read G outside the helpers, helpers without a device form (found while recording)
  Character (len=200), Save :: m_reason = '', m_treason = ''
  Character (len=1), Parameter :: KEY_SCAL = '#', KEY_EQ = '~', KEY_TAU = '^', KEY_LOC = '%'   ! kind of an observable in m_own keys
  Character (len=65), Allocatable, Save :: m_own(:)
  Character (len=65), Allocatable, Save :: m_unmeas(:)   ! observables that no helper call or code of the model fills (keys as m_own)
  Character (len=48), Allocatable, Save :: m_hoststep(:)
  Real (Kind=Kind(0.d0)), Save :: ft_vec(8) = 0.d0
  ! Finite-value snapshots of the probe set for coverage and G-dependence tests.
  Type :: snap_t
     Integer, Allocatable :: n(:)
     Integer(int64), Allocatable :: zi(:)       ! zi(i): first element of z of observable i (zi(n+1) = size(z)+1)
     Real (Kind=Kind(0.d0)), Allocatable :: s(:)
     Complex (Kind=Kind(0.d0)), Allocatable :: z(:)
  end Type snap_t

Contains

!--------------------------------------------------------------------
!> Offers the device variant of the slot measure and declares its settings: gpu_hostft (Fourier transform of the
!> tau-resolved observables on the host). A backend's own correlation kernel declares its settings itself.
!--------------------------------------------------------------------
  Subroutine Obs_declare_settings()
    Implicit none
    Call Measure_add('openmp_offload', Measure_eq_dev, Measure_tau_dev, ACCEL_STABLE, .true.)
    Call Accel_declare_flag('gpu_hostft', .false., ACCEL_STABLE)
    Call Accel_declare_flag('gpu_meas_symm_fact', .false., ACCEL_STABLE)   ! Symm half step by the group kernels (#57)
  End Subroutine Obs_declare_settings

!> .true. if the equal-time measurement runs on the device (the caller then hands G_d to the slot)
  Logical Function gpu_measure_eq_dev()
    gpu_measure_eq_dev = m_eq .and. (gpu_stab_on .or. residence%shape%measure_steps>0)
  End Function gpu_measure_eq_dev

!> .true. if the time-displaced measurement runs on the device (checked by gpu_tau_mod)
  Logical Function gpu_measure_tau_dev()
    gpu_measure_tau_dev = m_tau .and. (gpu_stab_on .or. residence%shape%measure_steps>0)
  End Function gpu_measure_tau_dev

!> H->D of the flavours whose device copy G_d is stale (a host writer ran since the last device update); once, not per slice
  Subroutine gpu_measure_g_dev(mirror,GR)
    Use device_memory_mod, only: G_mirror_t
    Type(G_mirror_t), intent(inout) :: mirror
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
    Integer :: nf,id
    id=mirror%owner()
    do nf=1,size(GR,3)
       call mirror%to_device(id,nf,GR,'G, before the measurement')
       call mirror%device_read(id,nf)
    enddo
  End Subroutine gpu_measure_g_dev

  Logical Function same_addr(X, Y)
    Complex (Kind=Kind(0.d0)), Target, intent(in) :: X(*), Y(*)
    same_addr = c_associated(c_loc(X(1)), c_loc(Y(1)))
  End Function same_addr

!--------------------------------------------------------------------
!> @brief
!> Records the plans of the model and decides once whether they run on the device; writes the info lines.
!> @details
!> Called at the end of Setup_gpu (device stabilisation set up, so gpu_stab_on is final).
!--------------------------------------------------------------------
  Subroutine gpu_measure_setup(nsigma)
    Use Fields_mod, only: Fields
    Implicit none
    Type(Fields), intent(in) :: nsigma
    Character (len=400) :: line
    Character (len=200) :: reason, treason
    Logical :: eq_ok, tau_ok
    Integer :: last
    ! Fourier transform of the tau-resolved observables in Print_bin_Latt: device GEMM (any model), unless gpu_hostft
    if (gpu_active .and. .not. Accel_get_log('gpu_hostft')) then
       Obs_FT_hook => gpu_ft_latt
       call Coverage_add('observables', 'Fourier transform of tau-resolved observables', COV_DEVICE)
       call info_line('GPU Fourier transform of tau-resolved observables: phase-table GEMM through la_zgemm (device BLAS, host BLAS with GPU=host)')
    else
       Obs_FT_hook => null()
       if (gpu_active) call info_line('GPU Fourier transform of tau-resolved observables: HOST (gpu_hostft)')
       if (gpu_active) call Coverage_add('observables', 'Fourier transform of tau-resolved observables', COV_ASSISTED, &
            & 'optional host switch: gpu_hostft = .true. in the acceleration file')
    endif
    m_fault = Debug_is('gpu_fault', 'obs')
    m_ff = 1.d0
    if (m_fault) m_ff = 1.d0 + 1.d-3
    m_symm = Symm
    m_msf = Accel_get_log('gpu_meas_symm_fact')
    m_eq = .false.; m_tau = .false.
    reason = ''
    if (.not. Measure_on_device()) then
       reason = 'measure = host (acceleration settings)'
    elseif (.not. obs_helpers_only) then
       reason = 'the model reads G outside the Predefined_Obs helpers (no Predefined_Obs_set_helpers_only)'
    elseif ((get_Langevin() .or. get_HMC() .or. get_Global_MALA_moves()) .and. get_Ltau() == 1) then
       ! the equal-time and time-displaced measurements are made by the host Tau_m on its own host copies
       reason = 'Langevin, HMC or global MALA with Ltau = 1 (measurements in the host Tau_m)'
    elseif (Debug_is('gpu_noobs', '1')) then
       reason = 'ALF_GPU_NOOBS=1 (debug)'
    elseif (.not. gpu_active .or. .not. gpu_stab_on) then
       reason = 'device stabilisation inactive'
    elseif (td_symm_active .and. m_symm) then
       reason = 'time-dependent Symm half step'
    endif
    treason = ''
    if (len_trim(reason) == 0) then
       m_nd = size(G_d,1)
       m_nfl = size(G_d,3)
       call record_plans(nsigma, eq_ok, tau_ok, reason, treason)
       if (eq_ok) then
          m_eq = .true.
          m_tau = tau_ok
          call Observable_owner_bounds(m_first, last)
          m_owners = last - m_first + 1
          call Obs_dev_install(eng_scal, eng_vec, eng_corr, eng_tcorr, eng_wsum, eng_wcorr, eng_recon, eng_trecon)
       endif
    endif
    if (m_eq) then
       write(line,'(A,I0,A,L1,A,L1,A,L1,A,I0,A)') 'GPU observables (step 1e): DEVICE (N_FL ', m_nfl, ', Symm ', m_symm, &
            & ', local h0 ', obs_ntarget > 0, ', tau-resolved ', m_tau, ', plan of ', &
            & obs_plan_hi(OBS_PLAN_EQ) - obs_plan_lo(OBS_PLAN_EQ) + 1, ' helper calls)'
       if (.not. m_tau .and. len_trim(treason) > 0) line = trim(line)//', tau-resolved on the host: '//trim(treason)
       line = trim(line)//trim(kn_corr_note)       ! the backend's correlation kernel, if it has one
       if (m_symm .and. m_msf) line = trim(line)//', Symm by group kernels (gpu_meas_symm_fact)'
    else
       line = 'GPU observables (step 1e): HOST, reason: '//trim(reason)
    endif
    if (gpu_active) call info_line(trim(line))
    if (gpu_active) call register_coverage(reason, treason)
  End Subroutine gpu_measure_setup

  !> @brief Size one immutable helper plan and disjoint raw bins for all IDs.
  !> @details Record against a detached set before asking for device memory.
  !> A plan with a step that has no grouped form is not used: the host variant then measures on fetched matrices.
  Subroutine gpu_measure_group_plan(nsigma,s)
    Use Hamiltonian_main, only: Ndim,N_FL,N_FL_eff,Ltrot
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Type(resident_shape_t), intent(inout) :: s
    Character(200) :: reason,treason
    Logical :: eq_ok,tau_ok
    Integer :: last
    If (s%measure_steps/=0.or.m_dev) Call Resident_error('repeated measurement setup')
    If (s%n/=Ndim.or.s%nfl/=N_FL.or.s%nfe/=N_FL_eff.or.s%ltrot/=Ltrot.or.s%nop/=size(nsigma%f,1).or. &
         & s%ltrot/=size(nsigma%f,2)) Call Resident_error('wrong measurement dimensions')
    If (.not.Measure_on_device()) Call Resident_error('host measurement variant')
    If (s%with_tau.neqv.(get_Ltau()==1)) Call Resident_error('inconsistent measurement pass')
    If (get_Langevin().or.get_HMC().or.get_Global_MALA_moves()) Call Resident_error('force measurement schedule')
    Call Observable_owner_bounds(m_first,last)
    m_owners=last-m_first+1
    If (m_first/=s%first_id.or.m_owners/=s%owners.or.m_owners<1) Call Resident_error('wrong measurement directory')
    m_fault=Debug_is('gpu_fault','obs')
    m_ff=1.d0
    If (m_fault) m_ff=1.d0+1.d-3
    m_symm=Symm
    m_msf=.not.s%dense
    m_nd=s%n
    m_nfl=s%nfl
    reason=''
    treason=''
    m_fetch=.false.
    If (.not.obs_helpers_only) Then
       reason='the model reads G outside the Predefined_Obs helpers (no Predefined_Obs_set_helpers_only)'
    Elseif (Debug_is('gpu_noobs','1')) Then
       reason='ALF_GPU_NOOBS=1 (debug)'
    Elseif (Symm.and.td_symm_active) Then
       reason='time-dependent Symm half step'
    Else
       Call record_plans(nsigma,eq_ok,tau_ok,reason,treason)
       If (eq_ok) reason=''
       If (.not.eq_ok.and.len_trim(reason)==0) reason='no equal-time plan'
       If (eq_ok.and.s%with_tau.and..not.tau_ok) reason='time-displaced plan: '//trim(treason)
       If (eq_ok.and.maxval(obs_plan_hi)<1) reason='empty measurement plan'
       If (len_trim(reason)==0) Call check_group_steps(maxval(obs_plan_hi),s%nfl,reason)
    Endif
    If (len_trim(reason)>0) Then
       ! The default for any model: both kinds of measurement on the host. The mirror arrays on the host are the staging.
       m_fetch=.true.
       m_reason=reason
       Return
    Endif
    m_tau=tau_ok
    s%measure_steps=maxval(obs_plan_hi)
    s%sites=m_N
    s%bands=m_nb
    s%times=m_Nt
    s%eq_slots=m_neslot
    s%tau_slots=m_ntslot
    s%local_values=obs_ntarget
    Call Resident_add(s%shared_bytes,Dev_obs_table_bytes())
  End Subroutine

  !> Why a step of the plan has no grouped form, else unchanged.
  Subroutine check_group_steps(steps,nfl,reason)
    Integer, intent(in) :: steps,nfl
    Character(*), intent(inout) :: reason
    Integer :: k
    Do k=1,steps
       Associate(step=>obs_steps(k))
         Select case(step%knd)
         Case(OBS_STEP_SCAL)
            If (.not.step%has_owner) reason='scalar helper without an explicit destination'
         Case(OBS_STEP_CORR,OBS_STEP_TCORR)
            If (step%sub==OBS_SPINMZ.and.(nfl/=2.or.step%nsun/=1)) reason='inactive spin helper'
            If (step%sub==OBS_SPINSUN.and.nfl/=1) reason='inactive spin helper'
         Case(OBS_STEP_GRC,OBS_STEP_VEC,OBS_STEP_RECON,OBS_STEP_TRECON)
            Cycle
         Case default
            reason='unavailable grouped helper: '//trim(step%what)
         End Select
       End Associate
    Enddo
  End Subroutine

  !> @brief Bind the callbacks after reserving the complete measurement pool.
  !> @details Model bookkeeping uses explicit destinations. Only reduced
  !> scalars and the corresponding weights cross the device boundary.
  Subroutine gpu_measure_group_setup()
    If (m_fetch) Then
       If (.not.gpu_active.or.m_dev) Call Resident_error('unplanned measurement')
       m_counts=group_measure_stats_t()
       m_counts%width=residence%shape%width
       m_counts%on_host=.true.
       Obs_FT_hook=>null()
       Call info_line('GPU observables: the Green functions of a group go to the host once per slice, reason: '//trim(m_reason))
       Call Coverage_add('measure','measurement on fetched Green functions',COV_ASSISTED,trim(m_reason))
       Return
    Endif
    Associate(s=>residence%shape)
      If (.not.gpu_active.or.s%measure_steps<=0.or.m_dev.or..not.m_eq) Call Resident_error('unplanned measurement')
      If (s%owners/=m_owners.or.s%first_id/=m_first.or.s%measure_steps/=maxval(obs_plan_hi).or. &
           & s%n/=m_nd.or.s%nfl/=m_nfl.or.s%sites/=m_N.or.s%bands/=m_nb.or.s%times/=m_Nt.or. &
           & s%eq_slots/=m_neslot.or.s%tau_slots/=m_ntslot.or.s%local_values/=obs_ntarget.or.(s%with_tau.neqv.m_tau)) &
           & Call Resident_error('mismatched observable pool')
      m_counts=group_measure_stats_t()
      m_flushed_eq=0
      m_flushed_tau=0
      m_counts%width=s%width
    End Associate
    m_dev=.true.
    m_tdev=m_tau
    Call Obs_dev_install(eng_scal,eng_vec,eng_corr,eng_tcorr,eng_wsum,eng_wcorr,eng_recon,eng_trecon)
    Call register_coverage('','')
    If (m_tau) Call gpu_measure_register_tau('')
    Obs_FT_hook=>null()
    If (m_tau) Call Coverage_add('observables','Fourier transform of tau-resolved observables',COV_ASSISTED, &
         & 'host bin output after pooling in logical ID order')
  End Subroutine

  !> @brief Read counts of completed operations, excluding the recording probe.
  !> @details A call counts once even if it writes multiple channels.
  Subroutine gpu_measure_group_stats(stats)
    Type(group_measure_stats_t), intent(out) :: stats
    stats=m_counts
  End Subroutine

  ! Check the full destination sequence before the first assignment.
  Subroutine check_group(lanes,nw,first)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: nw,first
    Integer :: w,slot
    Type(observable_set), pointer :: dest
    If (.not.m_dev.or..not.m_eq) Call Resident_error('unavailable group measurement')
    Call Dev_resident_active(first,nw)
    Do w=1,nw
       slot=first+(w-1)
       If (lanes(w)%logical_id/=m_first+(slot-1).or.lanes(w)%parameter_group/=residence%shape%parameter_group) &
            & Call Resident_error('wrong measurement owner')
       dest=>Observable_destination(lanes(w)%logical_id)
       If (.not.associated(dest)) Call Resident_error('missing measurement owner')
       If (allocated(dest%scal)) Then
          If (any(dest%scal%owner_slot/=slot)) Call Resident_error('crossed scalar destination')
       Endif
       If (allocated(dest%local)) Then
          If (any(dest%local%owner_slot/=slot)) Call Resident_error('crossed local destination')
       Endif
       If (allocated(dest%eq)) Then
          If (any(dest%eq%owner_slot/=slot)) Call Resident_error('crossed equal-time destination')
       Endif
       If (m_tau) Then
          If (.not.allocated(dest%tau)) Call Resident_error('missing tau destination')
          If (any(dest%tau%owner_slot/=slot)) Call Resident_error('crossed tau destination')
       Endif
    Enddo
  End Subroutine

  !> One matrix per flavour and walker from the resident arrays to the host arrays of the same name.
  Subroutine fetch_group(n,nfl,nw,G)
    Integer, intent(in) :: n,nfl,nw
    Complex(Kind=Kind(0.d0)), intent(inout) :: G(n,n,nfl,nw)
    Call Sync_to_host('resident G for the host measurement',size(G),G)
    Call check_measure_sync()
  End Subroutine

  Integer Function group_lane(slot) Result(w)
    Integer, intent(in) :: slot
    If (slot<1.or.slot>m_owners) Call Resident_error('invalid measurement destination')
    w=1+mod(slot-1,m_counts%width)
    Call Dev_resident_active(slot-(w-1),m_counts%width)
  End Function

  Subroutine check_measure_sync()
    If (Sync_skipped()/=0) Call Resident_error('missing measurement transfer')
  End Subroutine

  ! One work item per matrix element, followed by ordered half hops on the
  ! private copy. Neither symmetrisation nor reconstruction changes the state.
  Subroutine prepare_group(src,dst,n,nfl,nw,first)
    Integer, intent(in) :: n,nfl,nw,first
    Complex(Kind=Kind(0.d0)), intent(in) :: src(n,n,nfl*nw)
    Complex(Kind=Kind(0.d0)), intent(inout) :: dst(n,n,nfl*nw)
    Integer :: i,j,f
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC:src,dst) OMP_TARGET_TL
    Do f=1,nfl*nw
       Do j=1,n
          Do i=1,n
             dst(i,j,f)=src(i,j,f)
          Enddo
       Enddo
    Enddo
    If (m_symm) Call gpu_group_symm(dst,n,nfl,nw,first)
  End Subroutine

  ! Group reductions must precede the host model call. The stable slot
  ! supplied by each scalar helper selects its lane's precomputed result.
  Subroutine reduce_group(k,t0,t1,nd,nfl,nw,Gm)
    Integer, intent(in) :: k,t0,t1,nd,nfl,nw
    Complex(Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl,nw)
    Integer :: t,w
    Complex(Kind=Kind(0.d0)) :: sum
    !$omp target teams distribute private(sum) map(OMP_DEV_ALLOC:Gm) OMP_TARGET_TL
    Do w=1,nw
       sum=(0.d0,0.d0)
       !$omp parallel do reduction(+:sum)
       Do t=t0,t1
          sum=sum+ob_tc(t)*elem(ob_te(1,t),ob_te(2,t),ob_te(3,t),ob_te(4,t),nd,nfl,Gm(1,1,1,w)) &
               &          *elem(ob_te(5,t),ob_te(6,t),ob_te(7,t),ob_te(8,t),nd,nfl,Gm(1,1,1,w))
       Enddo
       !$omp end parallel do
       ob_scalar_d(k,w)=sum
    Enddo
    m_counts%scalar=m_counts%scalar+1
  End Subroutine

  Subroutine measure_eq_group(lanes,G,n,nfl,nw,first,phase,ntau,weight)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n,nfl,nw,first,ntau
    Complex(Kind=Kind(0.d0)), intent(in) :: phase(nw),G(n,n,nfl,nw)
    Real(Kind=Kind(0.d0)), intent(in) :: weight
    Integer :: k
    Call prepare_group(G,Gw,n,nfl,nw,first)
    Do k=obs_plan_lo(OBS_PLAN_EQ),obs_plan_hi(OBS_PLAN_EQ)
       If (obs_steps(k)%knd==OBS_STEP_RECON) Call reconstruct_group(k,n,nfl,nw,Gw)
    Enddo
    Call accumulate_eq(lanes,Gw,n,nfl,nw,first,phase,ntau,weight)
  End Subroutine

  Subroutine accumulate_eq(lanes,Gm,n,nfl,nw,first,phase,ntau,weight)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n,nfl,nw,first,ntau
    Complex(Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Complex(Kind=Kind(0.d0)), intent(inout) :: Gm(n,n,nfl*nw)
    Real(Kind=Kind(0.d0)), intent(in) :: weight
    Type(observable_set), pointer :: dest
    Integer :: k,w,f
    Do k=obs_plan_lo(OBS_PLAN_EQ),obs_plan_hi(OBS_PLAN_EQ)
       Associate(step=>obs_steps(k))
         Select case(step%knd)
         Case(OBS_STEP_SCAL)
            Call reduce_group(k,step%t0,step%t1,n,nfl,nw,Gm)
         Case default
            Cycle
         End Select
       End Associate
    Enddo
    Call Sync_to_host('resident scalar measurements',size(ob_scalar_d),ob_scalar_d)
    Call check_measure_sync()
    m_counts%scalar_bytes=m_counts%scalar_bytes+16*size(ob_scalar_d,kind=int64)
    ob_weight_d=0
    Do w=1,nw
       f=1+(w-1)*nfl
       dest=>Observable_destination(lanes(w)%logical_id)
       Call Obs_dev_run_begin(OBS_PLAN_EQ)
       If (reconstruction_needed) Call ham%GR_reconstruction(lanes(w)%sigma,Gm(:,:,f:f+nfl-1))
       Call ham%Obser(lanes(w)%sigma,dest%scal,dest%local,dest%eq,Gm(:,:,f:f+nfl-1),phase(w),ntau,weight)
       Call Obs_dev_run_end()
    Enddo
    Call send_weights()
    Do k=obs_plan_lo(OBS_PLAN_EQ),obs_plan_hi(OBS_PLAN_EQ)
       Associate(step=>obs_steps(k))
         Select case(step%knd)
         Case(OBS_STEP_VEC)
            Call targets_kernel(pool_offset(first,obs_ntarget),step%g0,step%g1,step%t1,0.d0,0.d0,n,nfl,Gm,nw,obs_ntarget,k)
            m_counts%vec=m_counts%vec+1
         Case(OBS_STEP_CORR)
            Call corr_kernel(pool_offset(first,m_neslot)+m_eslot(step%ref(1)),step%sub,step%n,step%norb,nfl, &
                 & dble(step%nsun),sqrt(3.d0),0.d0,0.d0,n,Gm,ob_ti(step%i0+1),nw,m_neslot,k)
            m_counts%corr=m_counts%corr+1
         Case default
            Cycle
         End Select
       End Associate
    Enddo
    m_counts%eq=m_counts%eq+1
  End Subroutine

  ! The four matrix arguments have different time origins. Check their
  ! identities and the owning range, even if a pair happens to be equal.
  Subroutine measure_tau_group(lanes,GT0,G0T,G00,GTT,n,nfl,nw,phase,nt,t,weight,with_eq)
    Use field_state_mod, only: field_view_t
    Use device_memory_mod, only: G0T_d,G00_d,GTT_d
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n,nfl,nw,nt,t
    Complex(Kind=Kind(0.d0)), intent(in) :: phase(nw),GT0(n,n,nfl,nw),G0T(n,n,nfl,nw),G00(n,n,nfl,nw),GTT(n,n,nfl,nw)
    Real(Kind=Kind(0.d0)), intent(in) :: weight
    Logical, intent(in) :: with_eq
    Type(observable_set), pointer :: dest
    Integer :: first,k,w,f,h,j,nr
    If (.not.m_tdev.or.n/=m_nd.or.nfl/=m_nfl.or.nw/=m_counts%width) Call Resident_error('invalid tau group')
    If (.not.same_addr(GT0,GT0_d).or..not.same_addr(G0T,G0T_d).or..not.same_addr(G00,G00_d).or. &
         & .not.same_addr(GTT,GTT_d)) Call Resident_error('wrong time-displaced matrix')
    If (nt<0.or.nt>=m_Nt) Call Resident_error('invalid measurement displacement')
    If (lanes(1)%logical_id<m_first.or.lanes(1)%logical_id>m_first+(m_owners-1)) &
         & Call Resident_error('wrong measurement owner')
    first=1+(lanes(1)%logical_id-m_first)
    Call check_group(lanes,nw,first)
    Call prepare_group(GT0,Ts(:,:,:,1),n,nfl,nw,first)
    Call prepare_group(G0T,Ts(:,:,:,2),n,nfl,nw,first)
    Call prepare_group(G00,Ts(:,:,:,3),n,nfl,nw,first)
    Call prepare_group(GTT,Ts(:,:,:,4),n,nfl,nw,first)
    ! Recording visits G00, GTT and the displaced pair, in this order.
    If (reconstruction_needed) Then
       nr=count(obs_steps(obs_plan_lo(OBS_PLAN_EQ):obs_plan_hi(OBS_PLAN_EQ))%knd==OBS_STEP_RECON)
       k=obs_plan_lo(OBS_PLAN_TAU)
       Do h=3,4
          Do j=1,nr
             If (k>obs_plan_hi(OBS_PLAN_TAU)) Call Resident_error('incomplete reconstruction plan')
             If (obs_steps(k)%knd/=OBS_STEP_RECON) Call Resident_error('wrong reconstruction order')
             Call reconstruct_group(k,n,nfl,nw,Ts(:,:,:,h))
             k=k+1
          Enddo
       Enddo
       Do j=k,obs_plan_hi(OBS_PLAN_TAU)
          If (obs_steps(j)%knd==OBS_STEP_RECON) Call Resident_error('unexpected reconstruction')
          If (obs_steps(j)%knd==OBS_STEP_TRECON) Call reconstruct_pair(j,n,nfl,nw,Ts(:,:,:,1),Ts(:,:,:,2))
       Enddo
    Endif
    ob_weight_d=0
    Do w=1,nw
       f=1+(w-1)*nfl
       h=f+nfl-1
       dest=>Observable_destination(lanes(w)%logical_id)
       Call Obs_dev_run_begin(OBS_PLAN_TAU)
       If (reconstruction_needed) Then
          Call ham%GR_reconstruction(lanes(w)%sigma,Ts(:,:,f:h,3))
          Call ham%GR_reconstruction(lanes(w)%sigma,Ts(:,:,f:h,4))
          Call ham%GRT_reconstruction(lanes(w)%sigma,Ts(:,:,f:h,1),Ts(:,:,f:h,2))
       Endif
       Call ham%ObserT(lanes(w)%sigma,dest%tau,nt,Ts(:,:,f:h,1),Ts(:,:,f:h,2),Ts(:,:,f:h,3),Ts(:,:,f:h,4),phase(w),weight)
       Call Obs_dev_run_end()
    Enddo
    Call send_weights()
    Do k=obs_plan_lo(OBS_PLAN_TAU),obs_plan_hi(OBS_PLAN_TAU)
       Associate(step=>obs_steps(k))
         If (step%knd/=OBS_STEP_TCORR) Cycle
         If (nt>=step%nt) Call Resident_error('invalid channel displacement')
         Call tcorr_kernel(pool_offset(first,m_ntslot)+m_tslot(step%ref(1)),step%sub,nt,0.d0,0.d0,step%n,step%norb, &
              & nfl,step%nsun,n,Ts(:,:,:,1),Ts(:,:,:,2),Ts(:,:,:,3),Ts(:,:,:,4),ob_ti(step%i0+1),nw,m_ntslot,k)
         m_counts%tcorr=m_counts%tcorr+1
       End Associate
    Enddo
    m_counts%tau=m_counts%tau+1
    If (with_eq) Call accumulate_eq(lanes,Ts(:,:,:,4),n,nfl,nw,first,phase,t,weight)
  End Subroutine

  Subroutine send_weights()
    Call Sync_to_device('resident measurement weights',size(ob_weight_d),ob_weight_d)
    Call check_measure_sync()
    m_counts%weight_bytes=m_counts%weight_bytes+16*size(ob_weight_d,kind=int64)
  End Subroutine

  !> The device coverage of the observables (accel_coverage_mod): every observable of the model by name, device or host
  !> with the reason of its plan; a host step of the plan (a helper without a device form) and an observable that reads G
  !> outside the helpers (own loop) are named.
  Subroutine register_coverage(reason, treason)
    Character (len=*), intent(in) :: reason, treason
    Integer :: i, k
    Character (len=200) :: why
    m_reason = reason; m_treason = treason
    why = reason
    if (m_eq) call Coverage_add('measure', 'model signs and weights', COV_ASSISTED, &
         & 'host supplies weights and accumulates reduced scalars in the model')
    if (m_eq .and. m_symm) then       ! how the device measurement applies Symm (both are device code)
       if (residence%shape%measure_steps>0) then
          call Coverage_add('measure', 'Symm half step on resident groups', COV_DEVICE)
       elseif (m_msf) then
          call Coverage_add('measure', 'Symm half step: group kernels (gpu_meas_symm_fact = .true.)', COV_DEVICE)
       else
          call Coverage_add('measure', 'Symm half step: dense products', COV_DEVICE)
       endif
    endif
    if (allocated(m_hoststep)) then
       do k = 1, size(m_hoststep)
          call Coverage_add('measure', 'helper '//trim(m_hoststep(k)), COV_HOST, 'a helper of ham%Obser / ham%ObserT without a device form')
       enddo
    endif
    if (allocated(Obs_scal)) then
       do i = 1, size(Obs_scal); call put(trim(Obs_scal(i)%File_Vec), KEY_SCAL, '', why); enddo
    endif
    if (allocated(Obs_eq)) then
       do i = 1, size(Obs_eq); call put(trim(Obs_eq(i)%File_Latt), KEY_EQ, '', why); enddo
    endif
    if (allocated(Obs_local)) then
       do i = 1, size(Obs_local); call put(trim(Obs_local(i)%File_Latt), KEY_LOC, '', why); enddo
    endif
  End Subroutine register_coverage

  !> The device coverage of the time-displaced observables, called by gpu_tau_setup once the tau pass is decided:
  !> \p pass_reason is empty if the device tau pass runs, else why it does not (time_displaced = host, projector, ...).
  Subroutine gpu_measure_register_tau(pass_reason)
    Character (len=*), intent(in) :: pass_reason
    Integer :: i
    Character (len=200) :: why
    if (get_Ltau() /= 1 .or. .not. allocated(Obs_tau)) return
    if (.not. m_eq) then
       why = m_reason
    elseif (.not. m_tau) then
       why = m_treason
       if (len_trim(why) == 0) why = 'the time-displaced plan does not run on the device'
    elseif (len_trim(pass_reason) > 0) then
       why = 'the time-displaced pass is on the host: '//trim(pass_reason)
    else
       why = ''
    endif
    if (len_trim(why) == 0) call Coverage_add('measure', 'model weights (time-displaced)', COV_ASSISTED, &
         & 'host supplies weights to the device measurement')
    do i = 1, size(Obs_tau); call put(trim(Obs_tau(i)%File_Latt), KEY_TAU, ' (time-displaced)', why); enddo
  End Subroutine gpu_measure_register_tau

  !> one observable of kind key: device, or host variant with the reason (an observable that reads G outside the helpers
  !> is named as such; the key is name + kind, since an equal-time and a time-displaced observable may share a file name)
  Subroutine put(name, key, suffix, why)
    Character (len=*), intent(in) :: name, key, suffix, why
    Character (len=96) :: item
    Logical :: own
    item = 'observable '//name//suffix
    own = .false.
    if (allocated(m_own)) own = any(m_own == name//key)
    if (own) then
       call Coverage_add('measure', trim(item), COV_HOST, 'own loop: reads G outside the Predefined_Obs helpers')
    elseif (len_trim(why) == 0 .and. unmeasured(name//key)) then
       call Coverage_add('measure', trim(item), COV_HOST, 'not measured: no Predefined_Obs helper call or code of the model fills it')
    elseif (len_trim(why) == 0) then
       call Coverage_add('measure', trim(item), COV_DEVICE)
    else
       call Coverage_add('measure', trim(item), COV_HOST, trim(why))
    endif
  End Subroutine put

  !> Names of the observables whose values differ between two snapshots (the order of snap: Obs_scal, Obs_eq, Obs_tau,
  !> Obs_local), appended to m_own.
  Subroutine note_own(sa, sb)
    Type (snap_t), intent(in) :: sa, sb
    Character (len=65), Allocatable :: nm(:), tmp(:)
    Integer :: i, n
    nm = obs_names()
    do i = 1, size(nm)
       ! by value plus the bit-pattern check of reads_g: x /= x is NaN-blind under -ffast-math
       if (sa%n(i) /= sb%n(i) .or. sa%s(i) /= sb%s(i) .or. nonfinite(sa%s(i)) .or. nonfinite(sb%s(i)) .or. &
            & any(sa%z(sa%zi(i):sa%zi(i+1)-1) /= sb%z(sb%zi(i):sb%zi(i+1)-1)) .or. &
            & any(nonfinite(real(sa%z(sa%zi(i):sa%zi(i+1)-1), kind(0.d0)))) .or. &
            & any(nonfinite(aimag(sa%z(sa%zi(i):sa%zi(i+1)-1)))) .or. &
            & any(nonfinite(real(sb%z(sb%zi(i):sb%zi(i+1)-1), kind(0.d0)))) .or. &
            & any(nonfinite(aimag(sb%z(sb%zi(i):sb%zi(i+1)-1))))) then
          If (any(m_own==nm(i))) cycle
          n = size(m_own)
          allocate(tmp(n+1)); tmp(1:n) = m_own; tmp(n+1) = nm(i)
          call move_alloc(tmp, m_own)
       endif
    enddo
  End Subroutine note_own

  !> After the recording run of plan p (from Init_obs): the observables of the plan that nothing fills, appended to m_unmeas
  !> (a helper call that was removed, for example). A lattice or local observable is filled when a recorded step writes it
  !> (obs_refs) or the run left a value in it (a formula of the fields, which reads no G); a scalar observable, which the
  !> model fills itself, when the run counted it.
  Subroutine note_unmeasured(p, probe)
    Type(observable_set), intent(in) :: probe
    Integer, intent(in) :: p
    Type (snap_t) :: sx
    Integer :: i, k
    call snap(sx, probe)
    k = 0
    if (allocated(probe%scal)) then
       do i = 1, size(probe%scal)
          k = k + 1
          if (p == OBS_PLAN_EQ .and. sx%n(k) == 0) call add(trim(probe%scal(i)%File_Vec)//KEY_SCAL)
       enddo
    endif
    if (allocated(probe%eq)) then
       do i = 1, size(probe%eq)
          k = k + 1
          if (p == OBS_PLAN_EQ .and. .not. (written(probe%eq(i)%Obs_Latt) .or. filled(k))) &
               & call add(trim(probe%eq(i)%File_Latt)//KEY_EQ)
       enddo
    endif
    if (allocated(probe%tau)) then
       do i = 1, size(probe%tau)
          k = k + 1
          if (p == OBS_PLAN_TAU .and. .not. (written(probe%tau(i)%Obs_Latt) .or. filled(k))) &
               & call add(trim(probe%tau(i)%File_Latt)//KEY_TAU)
       enddo
    endif
    if (allocated(probe%local)) then
       do i = 1, size(probe%local)
          k = k + 1
          if (p == OBS_PLAN_EQ .and. .not. (written_loc(probe%local(i)%Obs_Latt) .or. filled(k))) &
               & call add(trim(probe%local(i)%File_Latt)//KEY_LOC)
       enddo
    endif
    deallocate(sx%n, sx%s, sx%z, sx%zi)
  contains
    Logical Function filled(j)
      Integer, intent(in) :: j
      filled = any(sx%z(sx%zi(j):sx%zi(j+1)-1) /= (0.d0, 0.d0))
    End Function filled
    Subroutine add(nk)
      Character (len=*), intent(in) :: nk
      Character (len=65), Allocatable :: tmp(:)
      Integer :: n
      n = size(m_unmeas)
      allocate(tmp(n+1)); tmp(1:n) = m_unmeas; tmp(n+1) = nk
      call move_alloc(tmp, m_unmeas)
    End Subroutine add
    Logical Function written(x)
      Complex (Kind=Kind(0.d0)), pointer, intent(in) :: x(:,:,:,:)
      Integer :: r
      written = .false.
      do r = 1, obs_nref
         if (associated(obs_refs(r)%latt, x)) written = .true.
      enddo
    End Function written
    Logical Function written_loc(x)
      Complex (Kind=Kind(0.d0)), pointer, intent(in) :: x(:,:,:)
      Integer :: r
      written_loc = .false.
      do r = 1, obs_nref
         if (associated(obs_refs(r)%loc, x)) written_loc = .true.
      enddo
    End Function written_loc
  End Subroutine note_unmeasured

  Logical Function unmeasured(nk)
    Character (len=*), intent(in) :: nk
    unmeasured = .false.
    if (allocated(m_unmeas)) unmeasured = any(m_unmeas == nk)
  End Function unmeasured

  !> the names of every host observable in the order of snap
  Function obs_names() result(nm)
    Character (len=65), Allocatable :: nm(:)
    Integer :: i
    allocate(nm(0))
    if (allocated(Obs_scal)) then
       do i = 1, size(Obs_scal); nm = [Character (len=65) :: nm, trim(Obs_scal(i)%File_Vec)//KEY_SCAL]; enddo
    endif
    if (allocated(Obs_eq)) then
       do i = 1, size(Obs_eq); nm = [Character (len=65) :: nm, trim(Obs_eq(i)%File_Latt)//KEY_EQ]; enddo
    endif
    if (allocated(Obs_tau)) then
       do i = 1, size(Obs_tau); nm = [Character (len=65) :: nm, trim(Obs_tau(i)%File_Latt)//KEY_TAU]; enddo
    endif
    if (allocated(Obs_local)) then
       do i = 1, size(Obs_local); nm = [Character (len=65) :: nm, trim(Obs_local(i)%File_Latt)//KEY_LOC]; enddo
    endif
  End Function obs_names

  !> the helpers without a device form of the plan just recorded (the plan is reset when it cannot run on the device)
  Subroutine note_host_steps(p)
    Integer, intent(in) :: p
    Character (len=48), Allocatable :: tmp(:)
    Integer :: k, n
    do k = obs_plan_lo(p), obs_plan_hi(p)
       if (obs_steps(k)%knd == OBS_STEP_HOST) then
          n = size(m_hoststep)
          allocate(tmp(n+1)); tmp(1:n) = m_hoststep; tmp(n+1) = obs_steps(k)%what
          call move_alloc(tmp, m_hoststep)
       endif
    enddo
  End Subroutine note_host_steps

  !> Record the plans on an isolated set whose targets can be released before production.
  Subroutine record_plans(nsigma, eq_ok, tau_ok, reason, treason)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Logical, intent(out) :: eq_ok, tau_ok
    Character (len=*), intent(inout) :: reason, treason
    Type(observable_set) :: probe
    Complex (Kind=Kind(0.d0)), allocatable :: Gz(:,:,:), Gy(:,:,:)
    Logical :: lk, eq_g, tau_g, rc_w
    if (allocated(m_own)) deallocate(m_own)
    if (allocated(m_hoststep)) deallocate(m_hoststep)
    if (allocated(m_unmeas)) deallocate(m_unmeas)
    allocate(m_own(0), m_hoststep(0), m_unmeas(0))
    allocate(Gz(m_nd, m_nd, m_nfl), Gy(m_nd, m_nd, m_nfl))
    Gz = (0.d0, 0.d0); Gy = (0.d0, 0.d0)
    call probe%copy_layout(Obs_scal, Obs_local, Obs_eq, Obs_tau)
    ! A formula of Obser / ObserT that reads G outside the helpers
    ! changes the observables differently for two different G; a reconstruction outside the helpers writes G
    eq_g = reads_g(nsigma, OBS_PLAN_EQ, probe)
    tau_g = .false.
    if (get_Ltau() == 1 .and. allocated(Obs_tau)) tau_g = reads_g(nsigma, OBS_PLAN_TAU, probe)
    rc_w = .false.
    if (reconstruction_needed) rc_w = recon_writes_g(nsigma)
    call Obs_dev_reset()
    ! from zero, as in the probes (T44-1): no unset accumulator enters the recording run
    call probe%reset()
    ! the sequence of the host variant (measure_mod): Calc_Fl reconstruction, then ham%Obser / ham%ObserT
    call Obs_dev_record_begin(OBS_PLAN_EQ)
    if (reconstruction_needed) call ham%GR_reconstruction(nsigma, Gz)
    call ham%Obser(nsigma, probe%scal, probe%local, probe%eq, Gz, (1.d0, 0.d0), 1, 1.d0)
    lk = Obs_dev_record_end()
    call note_host_steps(OBS_PLAN_EQ)
    call note_unmeasured(OBS_PLAN_EQ, probe)
    eq_ok = plan_ok(OBS_PLAN_EQ, lk, reason)
    if (eq_ok .and. reconstruction_needed .and. (rc_w .or. .not. has_step(OBS_PLAN_EQ, OBS_STEP_RECON))) then
       eq_ok = .false.; reason = 'Calc_Fl reconstruction outside the Predefined_Obs helpers'
    endif
    if (eq_ok .and. eq_g) then
       eq_ok = .false.; reason = 'a formula of Obser reads G outside the Predefined_Obs helpers'
    endif
    tau_ok = .false.
    if (eq_ok .and. get_Ltau() == 1 .and. allocated(Obs_tau)) then
       call Obs_dev_record_begin(OBS_PLAN_TAU)
       if (reconstruction_needed) then
          call ham%GR_reconstruction(nsigma, Gz)
          call ham%GR_reconstruction(nsigma, Gz)
          call ham%GRT_reconstruction(nsigma, Gz, Gy)
       endif
       call ham%ObserT(nsigma, probe%tau, 0, Gz, Gz, Gz, Gz, (1.d0, 0.d0), 1.d0)
       lk = Obs_dev_record_end()
       call note_host_steps(OBS_PLAN_TAU)
       call note_unmeasured(OBS_PLAN_TAU, probe)
       tau_ok = plan_ok(OBS_PLAN_TAU, lk, treason)
       if (tau_ok .and. reconstruction_needed .and. (rc_w .or. .not. has_step(OBS_PLAN_TAU, OBS_STEP_TRECON))) then
          tau_ok = .false.; treason = 'Calc_Fl reconstruction outside the Predefined_Obs helpers'
       endif
       if (tau_ok .and. tau_g) then
          tau_ok = .false.; treason = 'a formula of ObserT reads G outside the Predefined_Obs helpers'
       endif
    endif
    deallocate(Gz, Gy)
    if (eq_ok) then
       m_eq = .true.
       call build_tables(tau_ok)
       if (.not. m_eq) reason = 'SpinMz observables shared with another correlation'
       eq_ok = m_eq
    endif
    if (eq_ok) then
       call Obs_dev_resolve_channels(probe)
    else
       call Obs_dev_reset()
    endif
    call probe%release()
  End Subroutine record_plans

  !> @brief Detect model formulas that read G outside the registered helpers.
  !> @details Record on a private destination. At each of zero and positive
  !> displacement vary each time argument independently, keeping the others
  !> distinct and the fields and time fixed. This distinguishes even a formula
  !> proportional to GT0-G0T, without attributing field-only changes to G.
  Logical Function reads_g(nsigma, p, probe)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Integer, intent(in) :: p
    Type(observable_set), intent(inout) :: probe
    Type (snap_t) :: sa, sb
    Complex (Kind=Kind(0.d0)), allocatable :: trial(:,:,:,:)
    Logical :: lk
    Integer :: nmat,nt,j,k,stat
    nmat=merge(1,4,p==OBS_PLAN_EQ)
    Allocate(trial(m_nd,m_nd,m_nfl,nmat),stat=stat)
    If (stat/=0) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    reads_g=.false.
    Do j=1,nmat
       Call probe_g(trial(:,:,:,j),j)
    Enddo
    Do nt=0,merge(0,1,p==OBS_PLAN_EQ)
       Call one_run(sa)
       Do k=1,nmat
          Call probe_g(trial(:,:,:,k),k+nmat)
          Call one_run(sb)
          ! Never count NaN or Inf as equal, including under -ffast-math.
          If (any(sa%n /= sb%n) .or. any(sa%s /= sb%s) .or. any(sa%z /= sb%z) &
               & .or. any(nonfinite(sa%s)) .or. any(nonfinite(sb%s)) &
               & .or. any(nonfinite(real(sa%z, kind(0.d0)))) .or. any(nonfinite(aimag(sa%z))) &
               & .or. any(nonfinite(real(sb%z, kind(0.d0)))) .or. any(nonfinite(aimag(sb%z)))) Then
             reads_g=.true.
             Call note_own(sa,sb)
          Endif
          Call probe_g(trial(:,:,:,k),k)
       Enddo
    Enddo
    Call Obs_dev_reset()
  contains
    Subroutine one_run(sx)
      Type (snap_t), intent(out) :: sx
      call Obs_dev_reset()
      ! the accumulators are not set yet at Device_setup (Alloc_obs has run, Init_obs not; KNOWN_ISSUES T44-1): from zero, so
      ! both probes add to the same finite numbers
      call probe%reset()
      call Obs_dev_record_begin(p)
      if (p == OBS_PLAN_EQ) then
         call ham%Obser(nsigma, probe%scal, probe%local, probe%eq, trial(:,:,:,1), (1.d0, 0.d0), 1, 1.d0)
      else
         call tau_probe(nt,trial(:,:,:,1),trial(:,:,:,2),trial(:,:,:,3),trial(:,:,:,4))
      endif
      lk = Obs_dev_record_end()
      ! negative control ALF_GPU_FAULT=ownloop (debug build): the first scalar observable of the model reads G in a loop of
      ! its own, as a model that bypasses the helpers would
      Associate(G=>trial(:,:,:,1))
         if (p == OBS_PLAN_EQ .and. Debug_is('gpu_fault', 'ownloop') .and. allocated(probe%scal)) &
              & probe%scal(1)%Obs_vec(1) = probe%scal(1)%Obs_vec(1) + G(1,2,1)
      End Associate
      call snap(sx, probe)
    End Subroutine one_run

    Subroutine tau_probe(nt,GT0,G0T,G00,GTT)
      Integer, intent(in) :: nt
      Complex(Kind=Kind(0.d0)), intent(in) :: GT0(:,:,:),G0T(:,:,:),G00(:,:,:),GTT(:,:,:)
      Complex(Kind=Kind(0.d0)) :: own
      Integer :: channel
      Call ham%ObserT(nsigma,probe%tau,nt,GT0,G0T,G00,GTT,(1.d0,0.d0),1.d0)
      ! Simulate a user formula that vanishes for equal arguments or zero displacement.
      If (nt==0) return
      If (Debug_is('gpu_fault','owntau')) Then
         own=GT0(1,1,1)-G0T(1,1,1)
      Else If (Debug_is('gpu_fault','owndiag')) Then
         own=GTT(1,1,1)-G00(1,1,1)
      Else
         Return
      Endif
      If (size(probe%tau)==0) return
      channel=lbound(probe%tau,1)
      Associate(entry=>probe%tau(channel)%Obs_Latt(1,1,1,1))
         entry=entry+own
      End Associate
    End Subroutine
  End Function reads_g

  !> .true. for NaN and Inf: the exponent bits all set. Integer arithmetic on the bit pattern, which no floating-point flag
  !> (-ffast-math, -ffinite-math-only) may fold away, unlike x /= x or ieee_is_nan.
  Elemental Logical Function nonfinite(x)
    Real (Kind=Kind(0.d0)), intent(in) :: x
    Integer, parameter :: i8 = selected_int_kind(18)
    nonfinite = iand(ishft(transfer(x, 0_i8), -52), int(z'7FF', i8)) == int(z'7FF', i8)
  End Function nonfinite

  !> Probe of the reconstruction in RECORD mode: .true. if ham%GR_reconstruction or ham%GRT_reconstruction writes G (the
  !> helpers only record there, so a loop of the model's own did it). The plan is reset afterwards.
  Logical Function recon_writes_g(nsigma)
    Use Fields_mod, only: Fields
    Type(Fields), intent(in) :: nsigma
    Complex (Kind=Kind(0.d0)), allocatable :: GA(:,:,:), GB(:,:,:), GA0(:,:,:), GB0(:,:,:)
    Logical :: lk
    allocate(GA(m_nd, m_nd, m_nfl), GB(m_nd, m_nd, m_nfl), GA0(m_nd, m_nd, m_nfl), GB0(m_nd, m_nd, m_nfl))
    call probe_g(GA0, 1); call probe_g(GB0, 2)
    GA = GA0; GB = GB0
    call Obs_dev_reset()
    call Obs_dev_record_begin(OBS_PLAN_EQ)
    call ham%GR_reconstruction(nsigma, GA)
    lk = Obs_dev_record_end()
    recon_writes_g = any(GA /= GA0)
    GA = GA0
    call Obs_dev_record_begin(OBS_PLAN_TAU)
    call ham%GRT_reconstruction(nsigma, GA, GB)
    lk = Obs_dev_record_end()
    recon_writes_g = recon_writes_g .or. any(GA /= GA0) .or. any(GB /= GB0)
    deallocate(GA, GB, GA0, GB0)
    call Obs_dev_reset()
  End Function recon_writes_g

  !> a dense G without symmetries for the probes (variant v = 1, 2: two different ones)
  Subroutine probe_g(G, v)
    Complex (Kind=Kind(0.d0)), intent(out) :: G(:,:,:)
    Integer, intent(in) :: v
    Integer :: i, j, f
    do f = 1, size(G,3)
       do j = 1, size(G,2)
          do i = 1, size(G,1)
             G(i,j,f) = cmplx(0.3d0*sin(dble(v*i + 3*j + 7*f)), 0.2d0*cos(dble(2*i + v*j + 5*f)), kind(0.d0))
          enddo
       enddo
    enddo
  End Subroutine probe_g

  !> .true. if plan p has a step of kind knd
  Logical Function has_step(p, knd)
    Integer, intent(in) :: p, knd
    Integer :: k
    has_step = .false.
    do k = obs_plan_lo(p), obs_plan_hi(p)
       if (obs_steps(k)%knd == knd) has_step = .true.
    enddo
  End Function has_step

  !> The plan check of plan p (as recorded by Obs_dev_record_begin/_end; no_host = their result), for tests: plan_ok.
  Logical Function gpu_measure_plan_ok(p, no_host, reason)
    Integer, intent(in) :: p
    Logical, intent(in) :: no_host
    Character (len=*), intent(inout) :: reason
    gpu_measure_plan_ok = plan_ok(p, no_host, reason)
  End Function gpu_measure_plan_ok

  !> .true. if every step of plan p has a kernel here; else reason
  Logical Function plan_ok(p, no_host, reason)
    Integer, intent(in) :: p
    Logical, intent(in) :: no_host
    Character (len=*), intent(inout) :: reason
    Integer :: k
    plan_ok = .false.
    do k = obs_plan_lo(p), obs_plan_hi(p)
       associate (s => obs_steps(k))
         select case (s%knd)
         case (OBS_STEP_HOST)
            reason = 'helper without a device form: '//trim(s%what); return
         case (OBS_STEP_SCAL, OBS_STEP_VEC)
            if (p /= OBS_PLAN_EQ) then
               reason = 'scalar or local helper in ObserT: '//trim(s%what); return
            endif
         case (OBS_STEP_CORR, OBS_STEP_TCORR)
            if (.not. s%inv_full .or. .not. s%same_latt .or. s%n /= size(obs_imj,1)) then
               reason = trim(s%what)//' correlation: List is not one row per (unit cell, orbital), or another lattice'; return
            endif
            if (s%sub == OBS_SPINMZ .and. s%nref /= 3) then
               reason = 'SpinMz without its three observables'; return
            endif
         case (OBS_STEP_DIMER, OBS_STEP_TBOND)
            if (Accel_limit('dimer_corr', reason)) return     ! a backend that cannot run the device dimer step: host variant
            ! the cases of the host formulas (Predefined_Obs_Dimer): N_FL = 1 with N_SUN = 2, 4, 6, 8; the dimer also N_FL = 2
            ! (cotunneling with N_FL = 2: no model measures it, so no device form)
            if (.not. ((s%nfl == 1 .and. any(s%nsun == [2, 4, 6, 8])) .or. (s%nfl == 2 .and. s%sub /= OBS_COTUN))) then
               reason = trim(s%what)//' correlation: no formula for this N_FL and N_SUN'; return
            endif
            if (.not. s%same_latt .or. s%n /= size(obs_imj,1)) then
               reason = trim(s%what)//' correlation needs the lattice of the other correlations'; return
            endif
         case (OBS_STEP_WSUM)
            if (p /= OBS_PLAN_EQ) then
               reason = 'scalar helper in ObserT: '//trim(s%what); return
            endif
            if (s%nw < s%n .or. s%n > s%ndim) then
               reason = trim(s%what)//': fewer field weights than sites'; return
            endif
         case (OBS_STEP_WCORR)
            ! equal time only: its pool slot (m_eslot), the size of ob_w and the G it reads are those of the equal-time plan
            if (p /= OBS_PLAN_EQ) then
               reason = 'weighted correlation helper in ObserT: '//trim(s%what); return
            endif
            ! the kernel reads w(I + N(J-1)), w(N^2 + I) (parity) or w(I) (site signs): exactly that many field weights
            if ((s%sub == OBS_PARITY .and. s%nw /= s%n*s%n + s%n) .or. (s%sub == OBS_GSIGN .and. s%nw /= s%n)) then
               reason = trim(s%what)//': field weights not of the size of the lattice'; return
            endif
            if (.not. s%same_latt .or. s%n /= size(obs_imj,1) .or. s%n > s%ndim) then
               reason = trim(s%what)//': sites are not the unit cells of the other correlations'; return
            endif
         case (OBS_STEP_RECON, OBS_STEP_TRECON)
            if (s%sub == OBS_RC_PH .and. (s%n < 1 .or. s%n > s%ndim)) then
               reason = 'reconstruction: sign table larger than the Green function'; return
            endif
            if (s%knd == OBS_STEP_RECON .and. s%sub == OBS_RC_PH .and. s%n /= s%ndim) then
               reason = 'reconstruction: sign table not of the size of the Green function'; return
            endif
         end select
       end associate
    enddo
    if (.not. no_host) then
       reason = 'helper without a device form'; return
    endif
    if (allocated(obs_imj)) then
       if (.not. jc_ok()) then
          reason = 'imj is not a bijection per unit cell'; return
       endif
    endif
    plan_ok = .true.
  End Function plan_ok

  !> partner table o_jc(I, imj) = the J with imj(I,J) = imj (a bijection per I)
  Logical Function jc_ok()
    Integer :: I, J, k, n
    Integer, allocatable :: cnt(:,:)
    n = size(obs_imj,1)
    jc_ok = .false.
    if (size(obs_imj,2) /= n) return
    if (allocated(o_jc)) deallocate(o_jc)
    allocate(o_jc(n,n), cnt(n,n)); cnt = 0; o_jc = 0
    do I = 1, n
       do J = 1, n
          k = obs_imj(I,J)
          if (k < 1 .or. k > n) return
          o_jc(I,k) = J; cnt(I,k) = cnt(I,k) + 1
       enddo
    enddo
    jc_ok = all(cnt == 1)
  End Function jc_ok

  !> host copies of the plan tables and the pool slots of the observables
  Subroutine build_tables(tau_ok)
    Logical, intent(inout) :: tau_ok
    Integer :: k, r, j
    m_N = 1; if (allocated(obs_imj)) m_N = size(obs_imj,1)
    if (.not. allocated(o_jc)) then
       allocate(o_jc(1,1)); o_jc = 1
    endif
    allocate(m_eslot(max(obs_nref,1)), m_tslot(max(obs_nref,1)))
    m_eslot = 0; m_tslot = 0; m_neslot = 0; m_ntslot = 0; m_nb = 1; m_Nt = 1
    do k = obs_plan_lo(OBS_PLAN_EQ), obs_plan_hi(OBS_PLAN_EQ)
       associate (s => obs_steps(k))
         if (s%knd == OBS_STEP_CORR .or. s%knd == OBS_STEP_DIMER .or. s%knd == OBS_STEP_WCORR) then
            m_nb = max(m_nb, s%norb)
            do j = 1, s%nref
               r = s%ref(j)
               if (m_eslot(r) == 0) then
                  m_neslot = m_neslot + 1; m_eslot(r) = m_neslot
               endif
            enddo
         endif
       end associate
    enddo
    if (tau_ok) then
       do k = obs_plan_lo(OBS_PLAN_TAU), obs_plan_hi(OBS_PLAN_TAU)
          associate (s => obs_steps(k))
            if (s%knd == OBS_STEP_TCORR .or. s%knd == OBS_STEP_TBOND) then
               m_nb = max(m_nb, s%norb); m_Nt = max(m_Nt, s%nt)
               do j = 1, s%nref
                  r = s%ref(j)
                  if (m_tslot(r) == 0) then
                     m_ntslot = m_ntslot + 1; m_tslot(r) = m_ntslot
                  endif
               enddo
            endif
          end associate
       enddo
    endif
    ! SpinMz writes its three observables into consecutive slots (the kernels' k, k+1, k+2)
    do k = obs_plan_lo(OBS_PLAN_EQ), max(obs_plan_hi(OBS_PLAN_EQ), obs_plan_hi(OBS_PLAN_TAU))
       associate (s => obs_steps(k))
         if ((s%knd == OBS_STEP_CORR .or. s%knd == OBS_STEP_TCORR) .and. s%sub == OBS_SPINMZ) then
            if (s%knd == OBS_STEP_CORR) then
               if (m_eslot(s%ref(2)) /= m_eslot(s%ref(1)) + 1 .or. m_eslot(s%ref(3)) /= m_eslot(s%ref(1)) + 2) m_eq = .false.
            elseif (tau_ok) then
               if (m_tslot(s%ref(2)) /= m_tslot(s%ref(1)) + 1 .or. m_tslot(s%ref(3)) /= m_tslot(s%ref(1)) + 2) tau_ok = .false.
            endif
         endif
       end associate
    enddo
    allocate(ob_ti(max(obs_nti,1)), ob_te(8,max(obs_nterm,1)), ob_tc(max(obs_nterm,1)), ob_tg(3,max(obs_ntarget,1)))
    allocate(ob_tx(max(obs_ntx,1)), ob_w(max(maxval(obs_steps(1:max(obs_plan_hi(OBS_PLAN_EQ),1))%nw),1)))
    ob_tx = 0.d0; ob_w = 0.d0
    if (obs_ntx > 0) ob_tx(1:obs_ntx) = obs_tx(1:obs_ntx)
    ob_ti = 1; ob_te = 1; ob_tc = (0.d0, 0.d0); ob_tg = 1
    if (obs_nti > 0) ob_ti(1:obs_nti) = obs_ti(1:obs_nti)
    if (obs_nterm > 0) then
       ob_te(:,1:obs_nterm) = obs_te(:,1:obs_nterm); ob_tc(1:obs_nterm) = obs_tc(1:obs_nterm)
    endif
    if (obs_ntarget > 0) ob_tg(:,1:obs_ntarget) = obs_tg(:,1:obs_ntarget)
  End Subroutine build_tables

  !> Snapshot only the probe values. A sum of several lattice sizes may exceed the default integer range.
  Subroutine snap(sn, probe)
    Type (snap_t), intent(inout) :: sn
    Type(observable_set), intent(in) :: probe
    Integer :: ni, stat
    Integer(int64) :: nz
    ni = 0; nz = 0
    allocate(sn%n(cnt_n()), sn%s(cnt_n()), sn%z(cnt_z()), sn%zi(cnt_n()+1), stat=stat)
    if (stat /= 0) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (allocated(probe%scal)) call walk_vec(probe%scal)
    if (allocated(probe%eq)) call walk_latt(probe%eq)
    if (allocated(probe%tau)) call walk_latt(probe%tau)
    if (allocated(probe%local)) call walk_loc(probe%local)
    sn%zi(ni+1) = nz + 1
  contains
    Integer Function cnt_n()
      cnt_n = 0
      if (allocated(probe%scal)) cnt_n = cnt_n + size(probe%scal)
      if (allocated(probe%eq)) cnt_n = cnt_n + size(probe%eq)
      if (allocated(probe%tau)) cnt_n = cnt_n + size(probe%tau)
      if (allocated(probe%local)) cnt_n = cnt_n + size(probe%local)
    End Function cnt_n
    Integer(int64) Function cnt_z()
      Integer :: i
      cnt_z = 0
      if (allocated(probe%scal)) then
         do i = 1, size(probe%scal); cnt_z = cnt_z + size(probe%scal(i)%Obs_vec,kind=int64); enddo
      endif
      if (allocated(probe%eq)) then
         do i = 1, size(probe%eq); cnt_z = cnt_z + size(probe%eq(i)%Obs_Latt,kind=int64) + size(probe%eq(i)%Obs_Latt0,kind=int64); enddo
      endif
      if (allocated(probe%tau)) then
         do i = 1, size(probe%tau); cnt_z = cnt_z + size(probe%tau(i)%Obs_Latt,kind=int64) + size(probe%tau(i)%Obs_Latt0,kind=int64); enddo
      endif
      if (allocated(probe%local)) then
         do i = 1, size(probe%local); cnt_z = cnt_z + size(probe%local(i)%Obs_Latt,kind=int64); enddo
      endif
    End Function cnt_z
    Subroutine one(n, s)
      Integer, intent(in) :: n
      Real (Kind=Kind(0.d0)), intent(in) :: s
      ni = ni + 1
      sn%n(ni) = n; sn%s(ni) = s; sn%zi(ni) = nz + 1
    End Subroutine one
    Subroutine arr(x, m)
      Integer(int64), intent(in) :: m
      Complex (Kind=Kind(0.d0)), intent(in) :: x(m)
      sn%z(nz+1:nz+m) = x
      nz = nz + m
    End Subroutine arr
    Subroutine walk_vec(o)
      Type (Obser_Vec), intent(in) :: o(:)
      Integer :: i
      do i = 1, size(o)
         call one(o(i)%N, o(i)%Ave_sign); call arr(o(i)%Obs_vec, size(o(i)%Obs_vec,kind=int64))
      enddo
    End Subroutine walk_vec
    Subroutine walk_latt(o)
      Type (Obser_Latt), intent(in) :: o(:)
      Integer :: i
      do i = 1, size(o)
         call one(o(i)%N, o(i)%Ave_sign)
         call arr(o(i)%Obs_Latt, size(o(i)%Obs_Latt,kind=int64)); call arr(o(i)%Obs_Latt0, size(o(i)%Obs_Latt0,kind=int64))
      enddo
    End Subroutine walk_latt
    Subroutine walk_loc(o)
      Type (Obser_Latt_local), intent(in) :: o(:)
      Integer :: i
      do i = 1, size(o)
         call one(o(i)%N, o(i)%Ave_sign); call arr(o(i)%Obs_Latt, size(o(i)%Obs_Latt,kind=int64))
      enddo
    End Subroutine walk_loc
  End Subroutine snap

!--------------------------------------------------------------------
!> @brief Slot entry, equal time. On G_d (and the plan on the device): Symm on the device, then ham%Obser in RUN mode;
!> otherwise the host variant.
!--------------------------------------------------------------------
  Subroutine Measure_eq_dev(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Use slot_measure_mod, only: Measure_workspace
    Type(Measure_workspace), intent(inout) :: measure
    Type(observable_set), pointer :: dest
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, ntau
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Integer :: nf,first
    Logical :: on_dev
    If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    If (residence%shape%owners>0) Then
       first=Dev_resident_origin(G,n,nfl,nw)
       If (m_fetch) Then
          Call fetch_group(n,nfl,nw,G)
          Call Measure_eq_host(measure,lanes,G,n,nfl,nw,phase,ntau,weight)
          m_counts%eq=m_counts%eq+1
          Return
       Endif
       Call check_group(lanes,nw,first)
       Call measure%reset(n,nfl,m_symm,.false.)
       Call measure_eq_group(lanes,G,n,nfl,nw,first,phase,ntau,weight)
       Call measure%complete()
       Return
    Endif
    on_dev = .false.
    if (allocated(G_d) .and. nw == 1) on_dev = same_addr(G, G_d)
    if (.not. (on_dev .and. gpu_measure_eq_dev())) then
       call Measure_eq_host(measure, lanes, G, n, nfl, nw, phase, ntau, weight)
       return
    endif
    dest => Observable_destination(lanes(1)%logical_id)
    call measure%reset(n,nfl,m_symm,.false.)
    if (.not. m_dev) call alloc_dev()
    if (m_symm) then                  ! measure on Symm(G), G_d stays as it is
       if (.not. allocated(Gw)) then
          allocate(Gw(n,n,nfl))
          call Dev_map_obs_gw()
       endif
       do nf = 1, nfl
          if (m_msf) then
             call gpu_symm_copy(G_d(1,1,nf), Gw(1,1,nf), n, nf, 1)
          else
             call symm_apply(n, G_d(1,1,nf), Gw(1,1,nf), nf)
          endif
       enddo
       call Obs_dev_run_begin(OBS_PLAN_EQ)
       if (reconstruction_needed) call ham%GR_reconstruction(lanes(1)%sigma, Gw)
       if (associated(dest)) then
          call ham%Obser(lanes(1)%sigma, dest%scal, dest%local, dest%eq, Gw, phase(1), ntau, weight)
       else
          call ham%Obser(lanes(1)%sigma, Obs_scal, Obs_local, Obs_eq, Gw, phase(1), ntau, weight)
       endif
    else
       call Obs_dev_run_begin(OBS_PLAN_EQ)
       if (reconstruction_needed) call ham%GR_reconstruction(lanes(1)%sigma, G_d)     ! flavours not computed, as the host variant does in G
       if (associated(dest)) then
          call ham%Obser(lanes(1)%sigma, dest%scal, dest%local, dest%eq, G_d, phase(1), ntau, weight)
       else
          call ham%Obser(lanes(1)%sigma, Obs_scal, Obs_local, Obs_eq, G_d, phase(1), ntau, weight)
       endif
    endif
    call Obs_dev_run_end()
    call measure%complete()
    gpu_individual_eq=gpu_individual_eq+1
  End Subroutine Measure_eq_dev

!--------------------------------------------------------------------
!> @brief Slot entry, time displaced. On the tau-pass arrays GT0_d.. (and the tau plan on the device): Symm on the device
!> (G00 reused while measure%g00_same), then ham%ObserT in RUN mode; otherwise the host variant.
!--------------------------------------------------------------------
  Subroutine Measure_tau_dev(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Use slot_measure_mod, only: Measure_workspace
    Type(Measure_workspace), intent(inout) :: measure
    Type(observable_set), pointer :: dest
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, t, t0
    Logical, intent(in) :: with_eq
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(n, n, nfl, nw), G0T(n, n, nfl, nw), G00(n, n, nfl, nw), &
         &                                      GTT(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: weight
    Integer :: nf
    Logical :: on_dev, reuse
    If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    If (residence%shape%owners>0) Then
       ! Finite-temperature sequential passes start at slice zero.
       If (t0/=0.or.nt/=t) Call Resident_error('wrong measurement time')
       If (m_fetch) Then
          Call fetch_group(n,nfl,nw,GT0)
          Call fetch_group(n,nfl,nw,G0T)
          Call fetch_group(n,nfl,nw,G00)
          Call fetch_group(n,nfl,nw,GTT)
          Call Measure_tau_host(measure,lanes,GT0,G0T,G00,GTT,n,nfl,nw,phase,nt,t,t0,weight,with_eq)
          m_counts%tau=m_counts%tau+1
          Return
       Endif
       Call measure%reset(n,nfl,m_symm,.true.)
       Call measure_tau_group(lanes,GT0,G0T,G00,GTT,n,nfl,nw,phase,nt,t,weight,with_eq)
       measure%g00_same=.false.
       Call measure%complete()
       Return
    Endif
    on_dev = .false.
    if (allocated(GT0_d) .and. nw == 1 .and. .not. with_eq) on_dev = same_addr(GT0, GT0_d)
    if (.not. (on_dev .and. gpu_measure_tau_dev())) then
       call Measure_tau_host(measure, lanes, GT0, G0T, G00, GTT, n, nfl, nw, phase, nt, t, t0, weight, with_eq)
       return
    endif
    dest => Observable_destination(lanes(1)%logical_id)
    call measure%reset(n,nfl,m_symm,.true.)
    if (.not. m_tdev) call alloc_tdev()
    if (m_symm) then
       reuse = measure%g00_same
       if (.not. allocated(Ts)) then
          allocate(Ts(n,n,nfl,4))
          call Dev_map_obs_ts()
          reuse = .false.                        ! a fresh Ts holds no symmetrised G00 yet
       endif
       do nf = 1, nfl
          if (m_msf) then                        ! t1 = 1: static hopping (a time-dependent Symm keeps the host variant)
             call gpu_symm_copy(GT0(1,1,nf,1), Ts(1,1,nf,1), n, nf, 1)
             call gpu_symm_copy(G0T(1,1,nf,1), Ts(1,1,nf,2), n, nf, 1)
             if (.not. reuse) call gpu_symm_copy(G00(1,1,nf,1), Ts(1,1,nf,3), n, nf, 1)
             call gpu_symm_copy(GTT(1,1,nf,1), Ts(1,1,nf,4), n, nf, 1)
          else
             call symm_apply(n, GT0(1,1,nf,1), Ts(1,1,nf,1), nf)
             call symm_apply(n, G0T(1,1,nf,1), Ts(1,1,nf,2), nf)
             if (.not. reuse) call symm_apply(n, G00(1,1,nf,1), Ts(1,1,nf,3), nf)
             call symm_apply(n, GTT(1,1,nf,1), Ts(1,1,nf,4), nf)
          endif
       enddo
       call Obs_dev_run_begin(OBS_PLAN_TAU)
       if (reconstruction_needed) then         ! idempotent: a reused symmetrised G00 may be reconstructed again
          call ham%GR_reconstruction(lanes(1)%sigma, Ts(:,:,:,3))
          call ham%GR_reconstruction(lanes(1)%sigma, Ts(:,:,:,4))
          call ham%GRT_reconstruction(lanes(1)%sigma, Ts(:,:,:,1), Ts(:,:,:,2))
       endif
       if (associated(dest)) then
          call ham%ObserT(lanes(1)%sigma, dest%tau, nt, Ts(:,:,:,1), Ts(:,:,:,2), Ts(:,:,:,3), Ts(:,:,:,4), phase(1), weight)
       else
          call ham%ObserT(lanes(1)%sigma, Obs_tau, nt, Ts(:,:,:,1), Ts(:,:,:,2), Ts(:,:,:,3), Ts(:,:,:,4), phase(1), weight)
       endif
    else
       call Obs_dev_run_begin(OBS_PLAN_TAU)
       if (reconstruction_needed) then
          call ham%GR_reconstruction(lanes(1)%sigma, G00(:,:,:,1))
          call ham%GR_reconstruction(lanes(1)%sigma, GTT(:,:,:,1))
          call ham%GRT_reconstruction(lanes(1)%sigma, GT0(:,:,:,1), G0T(:,:,:,1))
       endif
       if (associated(dest)) then
          call ham%ObserT(lanes(1)%sigma, dest%tau, nt, GT0(:,:,:,1), G0T(:,:,:,1), G00(:,:,:,1), GTT(:,:,:,1), phase(1), weight)
       else
          call ham%ObserT(lanes(1)%sigma, Obs_tau, nt, GT0(:,:,:,1), G0T(:,:,:,1), G00(:,:,:,1), GTT(:,:,:,1), phase(1), weight)
       endif
    endif
    call Obs_dev_run_end()
    measure%g00_same = m_symm  ! TAU_M invalidates the cache before begin and each stabilisation
    call measure%complete()
    gpu_individual_tau=gpu_individual_tau+1
  End Subroutine Measure_tau_dev

!> out = Symm(inn) = A inn B (A, B built once from the hopping elements); inn and out must be different arrays
  Subroutine symm_apply(nd, inn, out, nf)
    Implicit none
    Integer, intent(in) :: nd, nf
    Complex (Kind=Kind(0.d0)), intent(in) :: inn(nd,nd)
    Complex (Kind=Kind(0.d0)), intent(inout) :: out(nd,nd)
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), czero = (0.d0,0.d0)
    Integer :: kb
    if (.not. symm_built) then
       allocate(Asy(nd,nd,m_nfl), Bsy(nd,nd,m_nfl), Tmp(nd,nd))
       call Dev_map_symm()
       do kb = 1, m_nfl
          call gpu_symm_build(Asy(1,1,kb), Bsy(1,1,kb), nd, nd, kb)
       enddo
       symm_built = .true.
    endif
    call la_zgemm('N', 'N', nd, nd, nd, cone, Asy(1,1,nf), nd, inn, nd, czero, Tmp, nd)
    call la_zgemm('N', 'N', nd, nd, nd, cone, Tmp, nd, Bsy(1,1,nf), nd, czero, out, nd)
  End Subroutine symm_apply

  !> Check the padded pool size before allocating it or passing the element
  !> count to Sync_to_device/host, both of which take a default integer.
  Integer Function pool_extent(stride, dimensions) result(slots)
    Integer, intent(in) :: stride, dimensions(:)
    Integer :: i, elements

    if (stride < 0 .or. stride > huge(slots)/m_owners) call pool_error()
    slots = max(1, stride*m_owners)
    elements = slots
    do i = 1, size(dimensions)
       if (dimensions(i) < 1 .or. dimensions(i) > huge(slots)/elements) call pool_error()
       elements = elements*dimensions(i)
    enddo
  End Function pool_extent

  Subroutine pool_error()
    write(error_unit,*) 'Device observable pool exceeds the supported element count'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  End Subroutine pool_error

  !> @brief Bytes in one copy of the currently allocated deferred observable accumulators.
  !> @details Includes padding, backgrounds and every local walker. The
  !> host mirror and the device each need this amount when all plans run.
  Integer(int64) Function gpu_measure_pool_bytes() result(bytes)
    Integer(int64) :: elements
    elements = 0_int64
    if (m_dev) elements = size(acc,kind=int64) + size(acc0,kind=int64) + size(ob_vacc,kind=int64)
    if (m_tdev) elements = elements + size(tacc,kind=int64) + size(tacc0,kind=int64)
    bytes = elements*(storage_size((0.d0, 0.d0))/8)
  End Function gpu_measure_pool_bytes

  !> All products were checked before pool allocation. Leave immutable table indices unchanged.
  Integer Function pool_offset(slot, stride) result(offset)
    Integer, intent(in) :: slot, stride
    if (slot < 1 .or. slot > m_owners) then
       write(error_unit,*) 'Invalid device observable owner', slot
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    offset = (slot - 1)*stride
  End Function pool_offset

  !> equal-time pools (zeroed) and the plan tables, copied once at the first device measurement
  Subroutine alloc_dev()
    Implicit none
    Integer :: stat, epool, vpool
    epool = pool_extent(m_neslot, [m_N, m_nb, m_nb])
    vpool = pool_extent(obs_ntarget, [1])
    allocate(acc(m_N,1,m_nb,m_nb,epool), acc0(m_nb,epool), ob_vacc(vpool), stat=stat)
    if (stat /= 0) call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    acc = (0.d0, 0.d0); acc0 = (0.d0, 0.d0); ob_vacc = (0.d0, 0.d0)
    call Dev_map_obs()
    m_dev = .true.
  End Subroutine alloc_dev

  !> time-displaced pools (zeroed), copied once
  Subroutine alloc_tdev()
    Implicit none
    Integer :: stat, tpool
    ! Projector and host tau paths can record an eligible plan without
    ! ever requesting this pool. Check the bound only on a device call.
    tpool = pool_extent(m_ntslot, [m_N, m_Nt, m_nb, m_nb])
    if (.not. m_dev) call alloc_dev()
    allocate(tacc(m_N,m_Nt,m_nb,m_nb,tpool), tacc0(m_nb,tpool), stat=stat)
    if (stat /= 0) call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    tacc = (0.d0, 0.d0); tacc0 = (0.d0, 0.d0)
    call Dev_map_obs_tau()
    m_tdev = .true.
  End Subroutine alloc_tdev

!====================================================================
!  Engine (Predefined_Obs_device hooks)
!====================================================================
  !> E = GRC(i,j,f) = delta_ij - G(j,i,f), GR(i,j,f) = G(i,j,f), or 1
  Complex (Kind=Kind(0.d0)) Function elem(i, j, f, y, nd, nfl, Gm)
    !$omp declare target
    Integer, intent(in) :: i, j, f, y, nd, nfl
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    if (y == OBS_GRC) then
       elem = -Gm(j,i,f)
       if (i == j) elem = elem + (1.d0, 0.d0)
    elseif (y == OBS_GR) then
       elem = Gm(i,j,f)
    else
       elem = (1.d0, 0.d0)
    endif
  End Function elem

  !> s = sum_{t = t0..t1} c_t E1_t E2_t on Gm
  Subroutine k_terms(t0, t1, nd, nfl, Gm, s)
    Integer, intent(in) :: t0, t1, nd, nfl
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)), intent(out) :: s
    Integer :: t
    s = (0.d0, 0.d0)
    !$omp target teams distribute parallel do reduction(+:s) map(tofrom: s) OMP_TARGET_TL
    do t = t0, t1
       s = s + ob_tc(t)*elem(ob_te(1,t), ob_te(2,t), ob_te(3,t), ob_te(4,t), nd, nfl, Gm) &
            &          *elem(ob_te(5,t), ob_te(6,t), ob_te(7,t), ob_te(8,t), nd, nfl, Gm)
    enddo
    gpu_scalar_map_bytes = gpu_scalar_map_bytes + storage_size(s)/8
  End Subroutine k_terms

  !> targets g0..g1 (terms from ob_tg(3,g) to the next target's first term - 1, the last to t1): ob_vacc(offset+g) += ZW sum
  Subroutine targets_kernel(offset, g0, g1, t1, wr, wi, nd, nfl, Gm, nw, stride, step)
    Integer, intent(in) :: offset, nw, stride, step
    Integer, intent(in) :: g0, g1, t1, nd, nfl
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl,nw)
    Integer :: g, t, te, w, slot
    Complex (Kind=Kind(0.d0)) :: s,zw
    !$omp target teams distribute parallel do collapse(2) private(t,te,s,slot,zw) OMP_TARGET_TL
    do w=1,nw
       do g = g0, g1
          te = t1
          if (g < g1) te = ob_tg(3,g+1) - 1
          s = (0.d0, 0.d0)
          do t = ob_tg(3,g), te
             s = s + ob_tc(t)*elem(ob_te(1,t), ob_te(2,t), ob_te(3,t), ob_te(4,t), nd, nfl, Gm(1,1,1,w)) &
                  &          *elem(ob_te(5,t), ob_te(6,t), ob_te(7,t), ob_te(8,t), nd, nfl, Gm(1,1,1,w))
          enddo
          slot=offset+(w-1)*stride+g
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          ob_vacc(slot)=ob_vacc(slot)+s*zw
       enddo
    enddo
  End Subroutine targets_kernel

  Subroutine eng_scal(k, slot, Z)
    Integer, intent(in) :: k, slot
    Complex (Kind=Kind(0.d0)), intent(out) :: Z
    Complex (Kind=Kind(0.d0)) :: s
    if (residence%shape%measure_steps>0) then
       s=ob_scalar_d(k,group_lane(slot))
    elseif (m_symm) then
       call k_terms(obs_steps(k)%t0, obs_steps(k)%t1, m_nd, m_nfl, Gw, s)
    else
       call k_terms(obs_steps(k)%t0, obs_steps(k)%t1, m_nd, m_nfl, G_d, s)
    endif
    ! D->H: one complex number per helper call (the reduction)
    Z = (obs_steps(k)%c0 + s)*m_ff
  End Subroutine eng_scal

  Subroutine eng_vec(k, slot, ZW)
    Integer, intent(in) :: k, slot
    Complex (Kind=Kind(0.d0)), intent(in) :: ZW
    Real (Kind=Kind(0.d0)) :: wr, wi
    Integer :: offset
    If (residence%shape%measure_steps>0) Then
       ob_weight_d(k,group_lane(slot))=ZW*m_ff
       Return
    Endif
    offset = pool_offset(slot, obs_ntarget)
    if (obs_steps(k)%g1 < obs_steps(k)%g0) return
    wr = real(ZW)*m_ff; wi = aimag(ZW)*m_ff
    if (m_symm) then
       call targets_kernel(offset, obs_steps(k)%g0, obs_steps(k)%g1, obs_steps(k)%t1, wr, wi, m_nd, m_nfl, Gw,1,0,0)
    else
       call targets_kernel(offset, obs_steps(k)%g0, obs_steps(k)%g1, obs_steps(k)%t1, wr, wi, m_nd, m_nfl, G_d,1,0,0)
    endif
  End Subroutine eng_vec

  Subroutine eng_corr(k, slot, G, nd, nfl, ZW)
    Integer, intent(in) :: k, slot, nd, nfl
    Complex (Kind=Kind(0.d0)), intent(in) :: G(nd, nd, nfl), ZW
    Real (Kind=Kind(0.d0)) :: wr, wi
    Integer :: offset
    If (residence%shape%measure_steps>0) Then
       ob_weight_d(k,group_lane(slot))=ZW*m_ff*obs_steps(k)%scale
       Return
    Endif
    offset = pool_offset(slot, m_neslot)
    wr = real(ZW)*m_ff*obs_steps(k)%scale; wi = aimag(ZW)*m_ff*obs_steps(k)%scale
    associate (s => obs_steps(k))
      if (s%knd == OBS_STEP_DIMER) then
         if (nfl == 1 .and. s%nsun == 2) then
            call k_dimer(offset+m_eslot(s%ref(1)), s%n, s%norb, dble(s%nsun), wr, wi, nd, G, ob_ti(s%i0+1))
         else
            if (nfl == 1) call check_nsun(s%nsun)
            call k_dimer_any(offset+m_eslot(s%ref(1)), s%n, s%norb, nfl, s%nsun, wr, wi, nd, G, ob_ti(s%i0+1))
         endif
         return
      endif
      if (s%sub == OBS_SPINMZ .and. (s%nsun /= 1 .or. nfl /= 2)) return   ! the host routine measures only N_FL 2, N_SUN 1
      if (s%sub == OBS_SPINSUN .and. nfl /= 1) return                     ! the host routine measures only N_FL 1 (#44)
      ! backend kernels index the pool with the step's orbital count: only if it is the pool's
      call k_corr(offset+m_eslot(s%ref(1)), s%sub, s%n, s%norb, nfl, dble(s%nsun), sqrt(3.d0), wr, wi, nd, G, ob_ti(s%i0+1), &
           &      s%norb == m_nb)
    end associate
  End Subroutine eng_corr

  !> The device formulas dimer_poly_sun / cotun_poly_sun exist for N_SUN = 4, 6, 8 (N_SUN = 2 has its own kernels). plan_ok admits
  !> nothing else; if a later change lets another value through, stop here instead of measuring a wrong value.
  Subroutine check_nsun(nsun)
    Integer, intent(in) :: nsun
    If (nsun /= 4 .and. nsun /= 6 .and. nsun /= 8) then
       Write(error_unit,'(A,I0)') 'gpu_measure: no device dimer / cotunnelling formula for N_SUN = ', nsun
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    Endif
  End Subroutine check_nsun

  Subroutine eng_tcorr(k, slot, nt, GT0, G0T, G00, GTT, nd, nfl, ZW)
    Integer, intent(in) :: k, slot, nt, nd, nfl
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd, nd, nfl), G0T(nd, nd, nfl), G00(nd, nd, nfl), GTT(nd, nd, nfl), ZW
    Real (Kind=Kind(0.d0)) :: wr, wi
    Integer :: offset
    If (residence%shape%measure_steps>0) Then
       ob_weight_d(k,group_lane(slot))=ZW*m_ff*obs_steps(k)%scale
       Return
    Endif
    offset = pool_offset(slot, m_ntslot)
    wr = real(ZW)*m_ff*obs_steps(k)%scale; wi = aimag(ZW)*m_ff*obs_steps(k)%scale
    associate (s => obs_steps(k))
      if (s%knd == OBS_STEP_TBOND) then
         if (nfl == 1 .and. s%nsun == 2) then
            call k_tbond(offset+m_tslot(s%ref(1)), s%sub, nt, wr, wi, s%n, s%norb, nd, GT0, G0T, G00, GTT, ob_ti(s%i0+1))
         else
            if (nfl == 1) call check_nsun(s%nsun)
            call k_tbond_any(offset+m_tslot(s%ref(1)), s%sub, nt, wr, wi, s%n, s%norb, nfl, s%nsun, nd, GT0, G0T, G00, GTT, &
                 &           ob_ti(s%i0+1))
         endif
         return
      endif
      call k_tcorr(offset+m_tslot(s%ref(1)), s%sub, nt, wr, wi, s%n, s%norb, nfl, s%nsun, nd, GT0, G0T, G00, GTT, ob_ti(s%i0+1))
    end associate
  End Subroutine eng_tcorr


  !> equal-time correlators of kind kind_k into acc(:,:,:,:,k..)
  Subroutine k_corr(k, kind_k, N, Norb, NFL, ns, sq3, wr, wi, nd, Gm, inv, vend)
    Implicit none
    Integer, intent(in) :: k, kind_k, N, Norb, NFL, nd
    Real (Kind=Kind(0.d0)), intent(in) :: ns, sq3, wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,NFL)
    Integer, intent(in) :: inv(N,Norb)        ! inv(I,no): the row of List of unit cell I, orbital no
    Logical, intent(in) :: vend               ! the backend kernel may be used (pool layout fits)
    if (associated(kn_corr) .and. vend) then
       call kn_corr(kind_k, k, N, Norb, NFL, ns, sq3, wr, wi, nd, Gm, o_jc, inv, acc, acc0)
       return
    endif
    Call corr_kernel(k, kind_k, N, Norb, NFL, ns, sq3, wr, wi, nd, Gm, inv, 1, 0, 0)
  End Subroutine k_corr

  ! Flat team index over the correlation outputs and lanes. Each team
  ! reduces one unit-cell sum. The background uses its own orbital sum.
  ! Construct a private complex weight on target even for the one-lane call.
  Subroutine corr_kernel(k, kind_k, N, Norb, NFL, ns, sq3, wr, wi, nd, Gm, inv, nw, stride, step)
    Implicit none
    Integer, intent(in) :: nw, stride, step
    Integer, intent(in) :: k, kind_k, N, Norb, NFL, nd
    Real (Kind=Kind(0.d0)), intent(in) :: ns, sq3, wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,NFL,nw)
    Integer, intent(in) :: inv(N,Norb)        ! inv(I,no): the row of List of unit cell I, orbital no
    Integer :: w, slot
    Complex(Kind=Kind(0.d0)) :: zw
    Integer :: m, imj, no, no2, I, J, i1, j1, nf
    Complex (Kind=Kind(0.d0)) :: s1, s2, s3, z, zi, zj, zxy, zz, a, b, zs0

    ! (no complex scalar enters the target regions: nvfortran loses complex firstprivate scalars, see k_upd_geru)
    if (kind_k == 1) then            ! Green
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,nf,z,a) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             z = (0.d0, 0.d0)
             do nf = 1, NFL
                a = -Gm(j1,i1,nf,w); if (i1 == j1) a = a + (1.d0, 0.d0)
                z = z + a
             enddo
             s1 = s1 + z*ns
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,slot) = acc(imj,1,no,no2,slot) + s1*zw
       enddo
    elseif (kind_k == 2) then        ! SpinSUN (N_FL = 1)
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,a) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             a = -Gm(j1,i1,1,w); if (i1 == j1) a = a + (1.d0, 0.d0)
             s1 = s1 + a*Gm(i1,j1,1,w)*ns
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,slot) = acc(imj,1,no,no2,slot) + s1*zw
       enddo
    elseif (kind_k == 3) then        ! Den
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,nf,z,zi,zj,a) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             zi = (0.d0, 0.d0); zj = (0.d0, 0.d0); z = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - Gm(i1,i1,nf,w))
                zj = zj + ((1.d0, 0.d0) - Gm(j1,j1,nf,w))
                a = -Gm(j1,i1,nf,w); if (i1 == j1) a = a + (1.d0, 0.d0)
                z = z + a*Gm(i1,j1,nf,w)
             enddo
             s1 = s1 + (zi*ns)*(zj*ns) + z*ns
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,slot) = acc(imj,1,no,no2,slot) + s1*zw
       enddo
       !$omp target teams distribute private(w,slot,zw,no,I,i1,zi,nf,zs0) OMP_TARGET_TL
       do m = 0, Norb*nw - 1
          no=1+mod(m,Norb)
          w=1+m/Norb
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          zs0 = (0.d0, 0.d0)
          !$omp parallel do private(I,i1,zi,nf) reduction(+:zs0)
          do I = 1, N
             i1 = inv(I,no); zi = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - Gm(i1,i1,nf,w))
             enddo
             zs0 = zs0 + zi*ns
          enddo
          !$omp end parallel do
          acc0(no,slot) = acc0(no,slot) + zs0*zw
       enddo
    else                             ! SpinMz (N_FL = 2, N_SUN = 1): Obs_eq(k) = SpinZ, k+1 = SpinXY, k+2 = SpinT
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1,s2,s3) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0); s2 = (0.d0, 0.d0); s3 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,zxy,zz,a,b,zi,zj) reduction(+:s1,s2,s3)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             a = -Gm(j1,i1,1,w); if (i1 == j1) a = a + (1.d0, 0.d0)      ! GRC(I1,J1,1)
             b = -Gm(j1,i1,2,w); if (i1 == j1) b = b + (1.d0, 0.d0)      ! GRC(I1,J1,2)
             zxy = a*Gm(i1,j1,2,w) + b*Gm(i1,j1,1,w)
             zi = ((1.d0, 0.d0) - Gm(i1,i1,2,w)) - ((1.d0, 0.d0) - Gm(i1,i1,1,w))     ! GRC(I1,I1,2) - GRC(I1,I1,1)
             zj = ((1.d0, 0.d0) - Gm(j1,j1,2,w)) - ((1.d0, 0.d0) - Gm(j1,j1,1,w))
             zz = a*Gm(i1,j1,1,w) + b*Gm(i1,j1,2,w) + zi*zj
             s1 = s1 + zz
             s2 = s2 + zxy
             s3 = s3 + (2.d0*zxy + zz)/3.d0
          enddo
          !$omp end parallel do
          acc(imj,1,no,no2,slot)   = acc(imj,1,no,no2,slot)   + s1*zw
          acc(imj,1,no,no2,slot+1) = acc(imj,1,no,no2,slot+1) + s2*zw
          acc(imj,1,no,no2,slot+2) = acc(imj,1,no,no2,slot+2) + s3*zw
       enddo
       !$omp target teams distribute private(w,slot,zw,no,I,i1,zi,zs0) OMP_TARGET_TL
       do m = 0, Norb*nw - 1
          no=1+mod(m,Norb)
          w=1+m/Norb
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          zs0 = (0.d0, 0.d0)
          !$omp parallel do private(I,i1,zi) reduction(+:zs0)
          do I = 1, N
             i1 = inv(I,no)
             zi = ((1.d0, 0.d0) - Gm(i1,i1,2,w)) - ((1.d0, 0.d0) - Gm(i1,i1,1,w))
             zs0 = zs0 + zi
          enddo
          !$omp end parallel do
          acc0(no,slot)   = acc0(no,slot)   + zs0*zw
          acc0(no,slot+2) = acc0(no,slot+2) + zs0*zw/sq3
       enddo
    endif
  End Subroutine corr_kernel


  !> time-displaced correlators of kind kind_k at slice nt into tacc(:,nt+1,:,:,k..)
  Subroutine k_tcorr(k, kind_k, nt, wr, wi, N, Norb, NFL, NSUN, nd, GT0, G0T, G00, GTT, inv)
    Implicit none
    Integer, intent(in) :: k, kind_k, nt, N, Norb, NFL, NSUN, nd
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,NFL), G0T(nd,nd,NFL), G00(nd,nd,NFL), GTT(nd,nd,NFL)
    Integer, intent(in) :: inv(N,Norb)        ! inv(I,no): the row of List of unit cell I, orbital no
    if (associated(kn_tcorr)) then             ! a backend with its own form of this kernel
       call kn_tcorr(k, kind_k, nt, wr, wi, N, Norb, NFL, NSUN, nd, GT0, G0T, G00, GTT, inv)
       return
    endif
    Call tcorr_kernel(k, kind_k, nt, wr, wi, N, Norb, NFL, NSUN, &
         & nd, GT0, G0T, G00, GTT, inv, 1, 0, 0)
  End Subroutine k_tcorr

  ! Flat team index over the correlation outputs and lanes. Each team
  ! reduces one unit-cell sum. The background uses its own orbital sum.
  ! Construct a private complex weight on target even for the one-lane call.
  Subroutine tcorr_kernel(k, kind_k, nt, wr, wi, N, Norb, NFL, NSUN, &
         & nd, GT0, G0T, G00, GTT, inv, nw, stride, step)
    Implicit none
    Integer, intent(in) :: nw, stride, step
    Integer, intent(in) :: k, kind_k, nt, N, Norb, NFL, NSUN, nd
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,NFL,nw), G0T(nd,nd,NFL,nw), G00(nd,nd,NFL,nw), GTT(nd,nd,NFL,nw)
    Integer, intent(in) :: inv(N,Norb)        ! inv(I,no): the row of List of unit cell I, orbital no
    Integer :: w, slot
    Complex(Kind=Kind(0.d0)) :: zw
    Integer :: m, imj, no, no2, I, J, i1, j1, nf, it
    Complex (Kind=Kind(0.d0)) :: s1, s2, s3, z, zi, zj, zxy, zz, zs0
    Real (Kind=Kind(0.d0)) :: ns, rn, sq3


    it = nt + 1
    ns = dble(NSUN); rn = 1.d0/dble(NFL); sq3 = sqrt(3.d0)
    if (kind_k == 1) then            ! Green: sum_nf GT0 / N_FL
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,nf,z) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             z = (0.d0, 0.d0)
             do nf = 1, NFL
                z = z + GT0(i1,j1,nf,w)
             enddo
             s1 = s1 + z*rn
          enddo
          !$omp end parallel do
          tacc(imj,it,no,no2,slot) = tacc(imj,it,no,no2,slot) + s1*zw
       enddo
    elseif (kind_k == 2) then        ! SpinSUN (N_FL = 1): - N_SUN G0T(J1,I1,1) GT0(I1,J1,1)
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             s1 = s1 - ns*G0T(j1,i1,1,w)*GT0(i1,j1,1,w)
          enddo
          !$omp end parallel do
          tacc(imj,it,no,no2,slot) = tacc(imj,it,no,no2,slot) + s1*zw
       enddo
    elseif (kind_k == 3) then        ! Den
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,nf,z,zi,zj) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             zi = (0.d0, 0.d0); zj = (0.d0, 0.d0); z = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - GTT(i1,i1,nf,w))
                zj = zj + ((1.d0, 0.d0) - G00(j1,j1,nf,w))
                z = z - G0T(j1,i1,nf,w)*GT0(i1,j1,nf,w)
             enddo
             s1 = s1 + (zi*ns)*(zj*ns) + z*ns
          enddo
          !$omp end parallel do
          tacc(imj,it,no,no2,slot) = tacc(imj,it,no,no2,slot) + s1*zw
       enddo
       !$omp target teams distribute parallel do private(w,slot,zw,no,I,i1,zi,nf,zs0) OMP_TARGET_TL
       do m = 0, Norb*nw - 1
          no=1+mod(m,Norb)
          w=1+m/Norb
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          zs0 = (0.d0, 0.d0)
          do I = 1, N
             i1 = inv(I,no); zi = (0.d0, 0.d0)
             do nf = 1, NFL
                zi = zi + ((1.d0, 0.d0) - GTT(i1,i1,nf,w))
             enddo
             zs0 = zs0 + zi*ns
          enddo
          tacc0(no,slot) = tacc0(no,slot) + zs0*zw
       enddo
    else                             ! SpinMz (N_FL = 2): k = SpinZ, k+1 = SpinXY, k+2 = SpinT
       !$omp target teams distribute private(w,slot,zw,imj,no,no2,s1,s2,s3) OMP_TARGET_TL
       do m = 0, N*Norb*Norb*nw - 1
          imj = mod(m,N) + 1; no = mod(m/N,Norb) + 1; no2 = mod(m/(N*Norb),Norb) + 1
          w=1+m/(N*Norb*Norb)
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          s1 = (0.d0, 0.d0); s2 = (0.d0, 0.d0); s3 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,i1,j1,zxy,zz) reduction(+:s1,s2,s3)
          do I = 1, N
             J = o_jc(I,imj); i1 = inv(I,no); j1 = inv(J,no2)
             zz  = (GTT(i1,i1,1,w) - GTT(i1,i1,2,w))*(G00(j1,j1,1,w) - G00(j1,j1,2,w)) &
                  &  - G0T(j1,i1,1,w)*GT0(i1,j1,1,w) - G0T(j1,i1,2,w)*GT0(i1,j1,2,w)
             zxy = - G0T(j1,i1,1,w)*GT0(i1,j1,2,w) - G0T(j1,i1,2,w)*GT0(i1,j1,1,w)
             s1 = s1 + zz
             s2 = s2 + zxy
             s3 = s3 + (2.d0*zxy + zz)/3.d0
          enddo
          !$omp end parallel do
          tacc(imj,it,no,no2,slot)   = tacc(imj,it,no,no2,slot)   + s1*zw
          tacc(imj,it,no,no2,slot+1) = tacc(imj,it,no,no2,slot+1) + s2*zw
          tacc(imj,it,no,no2,slot+2) = tacc(imj,it,no,no2,slot+2) + s3*zw
       enddo
       !$omp target teams distribute parallel do private(w,slot,zw,no,I,i1,zs0) OMP_TARGET_TL
       do m = 0, Norb*nw - 1
          no=1+mod(m,Norb)
          w=1+m/Norb
          slot=k+(w-1)*stride
          zw=cmplx(wr,wi,kind(0.d0))
          If (step>0) zw=ob_weight_d(step,w)
          zs0 = (0.d0, 0.d0)
          do I = 1, N
             i1 = inv(I,no)
             zs0 = zs0 + (GTT(i1,i1,2,w) - GTT(i1,i1,1,w))
          enddo
          tacc0(no,slot)   = tacc0(no,slot)   + zs0*zw
          tacc0(no,slot+2) = tacc0(no,slot+2) + zs0*zw/sq3
       enddo
    endif
  End Subroutine tcorr_kernel

!> P2.11: Predefined_Obs_dimer_eq(i,m,j,n) for N_FL = 1, N_SUN = 2 on the device (the same expression; GRC(a,b) = delta - G(b,a))
  Complex (Kind=Kind(0.d0)) function dimer_n2(i, m, j, n, nd, Gm)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(4,4)
    Integer :: p(4), a, c
    p(1) = i; p(2) = m; p(3) = j; p(4) = n
    do a = 1, 4
       do c = 1, 4
          if (c >= a) then
             G(a,c) = - Gm(p(c),p(a),1)                 ! grc(p(a),p(c))
             if (p(a) == p(c)) G(a,c) = G(a,c) + 1.d0
          else
             G(a,c) = - Gm(p(c),p(a),1)                 ! -gr(p(c),p(a))
          endif
       enddo
    enddo
    dimer_n2 = dimer_poly(G)
  end function dimer_n2

!> The N_FL = 1, N_SUN = 2 polynomial of Predefined_Obs_dimer_eq and Predefined_Obs_dimer_tau in their 4 x 4 matrix G
  Complex (Kind=Kind(0.d0)) function dimer_poly(G)
    Implicit none
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G(4,4)
    dimer_poly = (1.0 - 2.0*G(1,3)*G(3,1) + G(2,2)*(-2.0 + 4.0*G(1,3)*G(3,1)) - 2.0*G(3,3) -  &
         &  2.0*G(1,4)*G(4,1) + 4.0*G(2,2)*(G(3,3) + G(1,4)*G(4,1)) +                   &
         &  2.0*(2.0*G(1,4)*G(3,3)*G(4,1) - 4.0*G(1,4)*G(2,2)*G(3,3)*G(4,1) -           &
         &  4.0*G(1,4)*G(2,1)*G(4,2) - G(2,4)*G(4,2) +                                  &
         &  8.0*G(1,4)*G(2,1)*G(3,3)*G(4,2) + 2.0*G(2,4)*G(3,3)*G(4,2) +                &
         &  G(2,3)*(G(3,2)*(-1.0 + 8.0*G(1,4)*G(4,1)) -                                 &
         &  4.0*(G(1,4)*G(3,1) + G(3,4))*G(4,2)) -                                      &
         &  4.0*G(1,3)*((G(2,4)*G(3,2) + G(3,4) - 2.0*G(2,2)*G(3,4))*G(4,1) -           &
         &  2.0*G(2,4)*G(3,1)*G(4,2) + G(2,1)*(G(3,2) + 4.0*G(3,4)*G(4,2))) -           &
         &  4.0*(G(2,4)*G(3,2) + G(1,4)*                                                &
         &  (G(3,1) - 2.0*G(2,2)*G(3,1) + 4.0*G(2,1)*G(3,2)) + G(3,4) -                 &
         &  2.0*G(2,2)*G(3,4))*G(4,3)) - 2.0*G(4,4) +                                   &
         &  4.0*(G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 4.0*G(2,1)*G(3,2)) +                  &
         &  G(2,2)*(1.0 - 2*G(1,3)*G(3,1) - 2.0*G(3,3)) + G(3,3))*G(4,4) -              &
         &  8.0*G(1,2)*(G(2,4)*(G(4,1) - 2.0*G(3,3)*G(4,1) + 4.0*G(3,1)*G(4,3)) +       &
         &  G(2,3)*(G(3,1) + 4.0*G(3,4)*G(4,1) - 2.0*G(3,1)*G(4,4)) +                     &
         &  G(2,1)*(1.0 - 8.0*G(3,4)*G(4,3) - 2.0*G(4,4) + G(3,3)*(-2.0+4.0*G(4,4))))  +  &
         &  2.0*G(1,1)*(-((-1.0 + 2.0*G(3,3))*(-1.0 + 2.0*G(2,4)*G(4,2))) + 2.0*G(4,4)  + &
         &  2.0*G(2,2)*(1.0 - 8.0*G(3,4)*G(4,3) - 2.0*G(4,4) + G(3,3)*(-2.0+4.0*G(4,4)))+ &
         &  2.0*(4.0*(G(2,4)*G(3,2) + G(3,4))*G(4,3) - 2.0*G(3,3)*G(4,4) +                &
         &  G(2,3)*(G(3,2) + 4.0*G(3,4)*G(4,2) - 2.0*G(3,2)*G(4,4)))))/4.0
  end function dimer_poly

!> Predefined_Obs_dimer_tau(i,m,j,n) for N_FL = 1, N_SUN = 2 on the device (the G of that routine, then dimer_poly)
  Complex (Kind=Kind(0.d0)) function dimer_tau_n2(i, m, j, n, nd, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(4,4), zmi, zjn
    zmi = (0.d0, 0.d0); if (m == i) zmi = (1.d0, 0.d0)
    zjn = (0.d0, 0.d0); if (j == n) zjn = (1.d0, 0.d0)
    G(1,1) = 1.d0 - GTT(i,i,1); G(1,2) = zmi - GTT(m,i,1);  G(1,3) = - G0T(j,i,1);       G(1,4) = - G0T(n,i,1)
    G(2,1) = - GTT(i,m,1);      G(2,2) = 1.d0 - GTT(m,m,1); G(2,3) = - G0T(j,m,1);       G(2,4) = - G0T(n,m,1)
    G(3,1) = - GT0(i,j,1);      G(3,2) = - GT0(m,j,1);      G(3,3) = 1.d0 - G00(j,j,1); G(3,4) = zjn - G00(n,j,1)
    G(4,1) = - GT0(i,n,1);      G(4,2) = - GT0(m,n,1);      G(4,3) = - G00(j,n,1);      G(4,4) = 1.d0 - G00(n,n,1)
    dimer_tau_n2 = dimer_poly(G)
  end function dimer_tau_n2

!> Predefined_Obs_Cotunneling(i_c, i_f, j_c, j_f) for N_FL = 1, N_SUN = 2 on the device (the same expression)
  Complex (Kind=Kind(0.d0)) function cotun_n2(i_c, i_f, j_c, j_f, nd, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i_c, i_f, j_c, j_f, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(3,3)
    G(1,1) = 1.d0 - GTT(i_f,i_f,1); G(1,2) = - G0T(j_c,i_f,1); G(1,3) = - G0T(j_f,i_f,1)
    G(2,1) = - GTT(i_f,i_c,1);      G(2,2) = - G0T(j_c,i_c,1); G(2,3) = - G0T(j_f,i_c,1)
    G(3,1) = - GT0(i_f,j_f,1);      G(3,2) = - G00(j_c,j_f,1); G(3,3) = 1.d0 - G00(j_f,j_f,1)
    cotun_n2 = (32.0*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))  + &
         &    2.0*((-25.*G(1,3)*G(2,2) - 20.*G(1,2)*G(2,3))*G(3,1)  + &
         &       (-48.*G(1,3)*G(2,1) - 95.*G(1,1)*G(2,3))*G(3,2)    + &
         &       (-84.*G(1,2)*G(2,1) - 21.5*G(1,1)*G(2,2))*G(3,3))  + &
         &    8.0*(2*(-4.*G(1,3)*G(2,1) - 10.*G(1,1)*G(2,3))*G(3,2) + &
         &       (-19.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))   + &
         &    2.0*(9.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)  + &
         &       (9.*G(1,3)*G(2,1) + 21.*G(1,1)*G(2,3))*G(3,2)      + &
         &       (18.*G(1,2)*G(2,1) + 7.5*G(1,1)*G(2,2))*G(3,3))    + &
         &    4.0*((5.*G(1,3)*G(2,2) + 4.*G(1,2)*G(2,3))*G(3,1)     + &
         &       (40.*G(1,3)*G(2,1) + 69.*G(1,1)*G(2,3))*G(3,2)     + &
         &       (63.*G(1,2)*G(2,1) + 10.*G(1,1)*G(2,2))*G(3,3)))/4.
  end function cotun_n2

!> #44: the polynomials of Predefined_Obs_dimer_eq / _dimer_tau (one per case; both routines share it) in their 4 x 4
!> matrix G, N_FL = 1, N_SUN = 4, 6, 8 (N_SUN = 2: dimer_poly). Copied from Predefined_Obs_Dimer_mod; any other N_SUN: 0
  Complex (Kind=Kind(0.d0)) function dimer_poly_sun(G, nsun)
    Implicit none
    Integer (Kind=Kind(1_8)) :: nan_bits
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G(4,4)
    Integer, intent(in) :: nsun
       dimer_poly_sun = (0.d0, 0.d0)
    select case (nsun)
    case (4)
       dimer_poly_sun =    +  1.0 - 2.*G(2,2) - G(1,3)*G(3,1) + 2.*G(1,3)*G(2,2)*G(3,1) -  &
         &   8.*G(1,3)*G(2,1)*G(3,2) - G(2,3)*G(3,2) - 2.*G(3,3) + 4.*G(2,2)*G(3,3) - &
         &   G(1,4)*G(4,1) + 2.*G(1,4)*G(2,2)*G(4,1) + 16.*G(1,4)*G(2,3)*G(3,2)*G(4,1) -   &
         &   4.*G(1,3)*G(2,4)*G(3,2)*G(4,1) + 2.*G(1,4)*G(3,3)*G(4,1) -  &
         &   4.*G(1,4)*G(2,2)*G(3,3)*G(4,1) - 8.*G(1,3)*G(3,4)*G(4,1) +  &
         &   16.*G(1,3)*G(2,2)*G(3,4)*G(4,1) - 8.*G(1,4)*G(2,1)*G(4,2) - G(2,4)*G(4,2) -  &
         &   4.*G(1,4)*G(2,3)*G(3,1)*G(4,2) + 16.*G(1,3)*G(2,4)*G(3,1)*G(4,2) + &
         &   16.*G(1,4)*G(2,1)*G(3,3)*G(4,2) + 2.*G(2,4)*G(3,3)*G(4,2) -   &
         &   64.*G(1,3)*G(2,1)*G(3,4)*G(4,2) - 8.*G(2,3)*G(3,4)*G(4,2) -  &
         &   8.*G(1,4)*G(3,1)*G(4,3) + 16.*G(1,4)*G(2,2)*G(3,1)*G(4,3) -  &
         &   64.*G(1,4)*G(2,1)*G(3,2)*G(4,3) - 8.*G(2,4)*G(3,2)*G(4,3) -   &
         &   16.*G(3,4)*G(4,3) + 32.*G(2,2)*G(3,4)*G(4,3) +  &
         &   2.*(-1. + G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 8.*G(2,1)*G(3,2)) + 2.*G(3,3) -  &
         &   2.*G(2,2)*(-1. + G(1,3)*G(3,1) + 2.*G(3,3)))*G(4,4) -   &
         &   8.*G(1,2)*(G(2,4)*(G(4,1) - 2.*G(3,3)*G(4,1) + 8.*G(3,1)*G(4,3)) +  &
         &   G(2,3)*(G(3,1) + 8.*G(3,4)*G(4,1) - 2.*G(3,1)*G(4,4)) +  &
         &   G(2,1)*(2. - 32.*G(3,4)*G(4,3) - 4.*G(4,4) + G(3,3)*(-4. + 8.*G(4,4)))) +  &
         &   2.*G(1,1)*(-((-1. + 2.*G(3,3))*(-1. + G(2,4)*G(4,2))) +   &
         &   8.*(G(2,4)*G(3,2) + 2.*G(3,4))*G(4,3) +   G(2,3)*(8.*G(3,4)*G(4,2) + &
         &   G(3,2)*(1. - 2.*G(4,4))) + 2.*G(4,4) - 4.*G(3,3)*G(4,4) + G(2,2)* &
         &   (2. - 32.*G(3,4)*G(4,3) - 4.*G(4,4) +   G(3,3)*(-4. + 8.*G(4,4))))
    case (6)
       dimer_poly_sun =   (3*(3 - 2*G(1,3)*G(3,1) + G(2,2)*(-6 + 4*G(1,3)*G(3,1)) -  &
         &      2*(12*G(1,3)*G(2,1) + G(2,3))*G(3,2) - 6*G(3,3) - 2*G(1,4)*G(4,1) + &
         &      4*(G(1,4)*(12*G(2,3)*G(3,2) + (1 - 2*G(2,2))*G(3,3)) - &
         &      2*G(1,3)*(G(2,4)*G(3,2) + 3*(1 - 2*G(2,2))*G(3,4)))*G(4,1) + &
         &      4*G(2,2)*(3*G(3,3) + G(1,4)*G(4,1)) + &
         &      2*(-4*G(1,4)*(G(2,3)*G(3,1) + G(2,1)*(3 - 6*G(3,3))) + &
         &      G(2,4)*(-1 + 24*G(1,3)*G(3,1) + 2*G(3,3)) - &
         &      12*(12*G(1,3)*G(2,1) + G(2,3))*G(3,4))*G(4,2) - &
         &      24*(G(2,4)*G(3,2) + G(1,4)* &
         &      ((1 - 2*G(2,2))*G(3,1) + 12*G(2,1)*G(3,2)) + &
         &      3*(1 - 2*G(2,2))*G(3,4))*G(4,3) - 6*G(4,4) + &
         &      4*(G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 12*G(2,1)*G(3,2)) + &
         &      G(2,2)*(3 - 2*G(1,3)*G(3,1) - 6*G(3,3)) + 3*G(3,3))*G(4,4) - &
         &      24*G(1,2)*(G(2,4)*(G(4,1) - 2*G(3,3)*G(4,1) + 12*G(3,1)*G(4,3)) + &
         &      G(2,3)*(G(3,1) + 12*G(3,4)*G(4,1) - 2*G(3,1)*G(4,4)) + &
         &      3*G(2,1)*(1 - 24*G(3,4)*G(4,3) - 2*G(4,4) + &
         &      G(3,3)*(-2 + 4*G(4,4)))) +  &
         &      2*G(1,1)*(-((-1 + 2*G(3,3))*(-3 + 2*G(2,4)*G(4,2))) + &
         &      24*(G(2,4)*G(3,2) + 3*G(3,4))*G(4,3) + &
         &      2*G(2,3)*(12*G(3,4)*G(4,2) + G(3,2)*(1 - 2*G(4,4))) + 6*G(4,4) - &
         &      12*G(3,3)*G(4,4) + 6*G(2,2)*&
         &      (1 - 24*G(3,4)*G(4,3) - 2*G(4,4) + G(3,3)*(-2 + 4*G(4,4))))))/4.
    case (8)
       dimer_poly_sun = 2*(2 - 4*G(2,2) - G(1,3)*G(3,1) + 2*G(1,3)*G(2,2)*G(3,1) - &
         &    16*G(1,3)*G(2,1)*G(3,2) - G(2,3)*G(3,2) - 4*G(3,3) + 8*G(2,2)*G(3,3) - &
         &    G(1,4)*G(4,1) + 2*G(1,4)*G(2,2)*G(4,1) + &
         &    32*G(1,4)*G(2,3)*G(3,2)*G(4,1) - 4*G(1,3)*G(2,4)*G(3,2)*G(4,1) + &
         &    2*G(1,4)*G(3,3)*G(4,1) - 4*G(1,4)*G(2,2)*G(3,3)*G(4,1) - &
         &    16*G(1,3)*G(3,4)*G(4,1) + 32*G(1,3)*G(2,2)*G(3,4)*G(4,1) - &
         &    16*G(1,4)*G(2,1)*G(4,2) - G(2,4)*G(4,2) - &
         &    4*G(1,4)*G(2,3)*G(3,1)*G(4,2) + 32*G(1,3)*G(2,4)*G(3,1)*G(4,2) + &
         &    32*G(1,4)*G(2,1)*G(3,3)*G(4,2) + 2*G(2,4)*G(3,3)*G(4,2) - &
         &    256*G(1,3)*G(2,1)*G(3,4)*G(4,2) - 16*G(2,3)*G(3,4)*G(4,2) - &
         &    16*G(1,4)*G(3,1)*G(4,3) + 32*G(1,4)*G(2,2)*G(3,1)*G(4,3) - &
         &    256*G(1,4)*G(2,1)*G(3,2)*G(4,3) - 16*G(2,4)*G(3,2)*G(4,3) - &
         &    64*G(3,4)*G(4,3) + 128*G(2,2)*G(3,4)*G(4,3) + &
         &    2*(-2 + G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 16*G(2,1)*G(3,2)) + &
         &    4*G(3,3) - 2*G(2,2)*(-2 + G(1,3)*G(3,1) + 4*G(3,3)))*G(4,4) - &
         &    16*G(1,2)*(G(2,4)*(G(4,1) - 2*G(3,3)*G(4,1) + 16*G(3,1)*G(4,3)) + &
         &    G(2,3)*(G(3,1) + 16*G(3,4)*G(4,1) - 2*G(3,1)*G(4,4)) + &
         &    4*G(2,1)*(1 - 32*G(3,4)*G(4,3) - 2*G(4,4) + G(3,3)*(-2 + 4*G(4,4)))) + &
         &    2*G(1,1)*(-((-1 + 2*G(3,3))*(-2 + G(2,4)*G(4,2))) +  &
         &    16*(G(2,4)*G(3,2) + 4*G(3,4))*G(4,3) + &
         &    G(2,3)*(16*G(3,4)*G(4,2) + G(3,2)*(1 - 2*G(4,4))) + 4*G(4,4) - &
         &    8*G(3,3)*G(4,4) + 4*G(2,2)*&
         &    (1 - 32*G(3,4)*G(4,3) - 2*G(4,4) + G(3,3)*(-2 + 4*G(4,4)))))
    case default
       ! device code cannot stop the run: a NaN is unmistakable; eng_corr / eng_tcorr stop the run on the host first
       nan_bits = int(z'7FF8000000000000', kind(1_8))
       dimer_poly_sun = cmplx(transfer(nan_bits, 0.d0), 0.d0, kind(0.d0))
    end select
  end function dimer_poly_sun

!> #44: the N_FL = 2 polynomial of Predefined_Obs_dimer_eq / _dimer_tau in their matrices G1(4,4,flavour) (the host routines
!> use it for every N_SUN). Copied from Predefined_Obs_Dimer_mod
  Complex (Kind=Kind(0.d0)) function dimer_poly_fl2(G1)
    Implicit none
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G1(4,4,2)
    dimer_poly_fl2 =      (-(G1(1,2,2)*G1(2,1,1)) - G1(1,2,1)*G1(2,1,2) -   &
         &    G1(1,2,2)*G1(2,3,1)*G1(3,1,1) - G1(1,2,1)*G1(2,3,2)*G1(3,1,2) -  &
         &    G1(1,3,1)*G1(2,1,2)*G1(3,2,1) - G1(1,3,2)*G1(2,1,1)*G1(3,2,2) +  &
         &    G1(1,2,2)*G1(2,1,1)*G1(3,3,1) + G1(1,2,1)*G1(2,1,2)*G1(3,3,1) +  &
         &    G1(1,2,2)*G1(2,1,1)*G1(3,3,2) + G1(1,2,1)*G1(2,1,2)*G1(3,3,2) -  &
         &    G1(1,2,2)*G1(2,4,1)*G1(4,1,1) +      2*G1(1,4,2)*G1(2,3,1)*G1(3,2,2)*G1(4,1,1) +  &
         &    2*G1(1,2,2)*G1(2,4,1)*G1(3,3,1)*G1(4,1,1) -      2*G1(1,2,2)*G1(2,3,1)*G1(3,4,1)*G1(4,1,1) -  &
         &    ((G1(1,4,1)*(1 - 4*G1(2,3,1)*G1(3,2,1) - 2*G1(3,3,1) +  &
         &            G1(2,2,1)*(-2 + 4*G1(3,3,1))) +  &
         &         2*G1(1,3,1)*(2*G1(2,4,1)*G1(3,2,1) +  &
         &            (1 - 2*G1(2,2,1))*G1(3,4,1)) +  &
         &         2*G1(1,2,1)*(G1(2,4,1)*(1 - 2*G1(3,3,1)) +  &
         &            2*G1(2,3,1)*G1(3,4,1)))*G1(4,1,1))/2. -  &
         &    G1(1,3,1)*G1(3,4,2)*G1(4,1,1) +  &
         &    2*G1(1,3,1)*G1(2,2,1)*G1(3,4,2)*G1(4,1,1) -  &
         &    2*G1(1,2,1)*G1(2,3,1)*G1(3,4,2)*G1(4,1,1) -  &
         &    2*G1(1,2,2)*G1(2,3,1)*G1(3,4,2)*G1(4,1,1) -  &
         &    G1(1,2,1)*G1(2,4,2)*G1(4,1,2) + &
         &    2*G1(1,4,1)*G1(2,3,2)*G1(3,2,1)*G1(4,1,2) +  &
         &    2*G1(1,2,1)*G1(2,4,2)*G1(3,3,2)*G1(4,1,2) -  &
         &    G1(1,3,2)*G1(3,4,1)*G1(4,1,2) +  &
         &    2*G1(1,3,2)*G1(2,2,2)*G1(3,4,1)*G1(4,1,2) -  &
         &    2*G1(1,2,1)*G1(2,3,2)*G1(3,4,1)*G1(4,1,2) -  &
         &    2*G1(1,2,2)*G1(2,3,2)*G1(3,4,1)*G1(4,1,2) -  &
         &    2*G1(1,2,1)*G1(2,3,2)*G1(3,4,2)*G1(4,1,2) -  &
         &    ((G1(1,4,2)*(1 - 4*G1(2,3,2)*G1(3,2,2) - 2*G1(3,3,2) +  &
         &            G1(2,2,2)*(-2 + 4*G1(3,3,2))) +  &
         &         2*G1(1,3,2)*(2*G1(2,4,2)*G1(3,2,2) +  &
         &            (1 - 2*G1(2,2,2))*G1(3,4,2)) +  &
         &         2*G1(1,2,2)*(G1(2,4,2)*(1 - 2*G1(3,3,2)) +  &
         &            2*G1(2,3,2)*G1(3,4,2)))*G1(4,1,2))/2. -  &
         &    G1(1,4,1)*G1(2,1,2)*G1(4,2,1) +  &
         &    2*G1(1,3,1)*G1(2,4,2)*G1(3,1,2)*G1(4,2,1) +  &
         &    2*G1(1,4,1)*G1(2,1,2)*G1(3,3,1)*G1(4,2,1) -    2*G1(1,3,1)*G1(2,1,2)*G1(3,4,1)*G1(4,2,1) +  &
         &    ((G1(2,4,1)*(-1 + 4*G1(1,3,1)*G1(3,1,1) +             G1(1,1,1)*(2 - 4*G1(3,3,1)) + 2*G1(3,3,1)) +  &
         &         G1(1,4,1)*(-4*G1(2,3,1)*G1(3,1,1) +             G1(2,1,1)*(-2 + 4*G1(3,3,1))) -  &
         &         2*(2*G1(1,3,1)*G1(2,1,1) + (1 - 2*G1(1,1,1))*G1(2,3,1))* &
         &          G1(3,4,1))*G1(4,2,1))/2. -     2*G1(1,3,1)*G1(2,1,1)*G1(3,4,2)*G1(4,2,1) - &
         &    2*G1(1,3,1)*G1(2,1,2)*G1(3,4,2)*G1(4,2,1) -     G1(2,3,1)*G1(3,4,2)*G1(4,2,1) +  &
         &    2*G1(1,1,1)*G1(2,3,1)*G1(3,4,2)*G1(4,2,1) -     G1(1,4,2)*G1(2,1,1)*G1(4,2,2) +  &
         &    2*G1(1,3,2)*G1(2,4,1)*G1(3,1,1)*G1(4,2,2) +      2*G1(1,4,2)*G1(2,1,1)*G1(3,3,2)*G1(4,2,2) -  &
         &    2*G1(1,3,2)*G1(2,1,1)*G1(3,4,1)*G1(4,2,2) -      2*G1(1,3,2)*G1(2,1,2)*G1(3,4,1)*G1(4,2,2) - &
         &    G1(2,3,2)*G1(3,4,1)*G1(4,2,2) +     2*G1(1,1,2)*G1(2,3,2)*G1(3,4,1)*G1(4,2,2) - &
         &    2*G1(1,3,2)*G1(2,1,1)*G1(3,4,2)*G1(4,2,2) +     ((G1(2,4,2)*(-1 + 4*G1(1,3,2)*G1(3,1,2) +  &
         &            G1(1,1,2)*(2 - 4*G1(3,3,2)) + 2*G1(3,3,2)) +           G1(1,4,2)*(-4*G1(2,3,2)*G1(3,1,2) + &
         &            G1(2,1,2)*(-2 + 4*G1(3,3,2))) -           2*(2*G1(1,3,2)*G1(2,1,2) + (1 - 2*G1(1,1,2))*G1(2,3,2))*&
         &          G1(3,4,2))*G1(4,2,2))/2. -     2*G1(1,2,2)*G1(2,4,1)*G1(3,1,1)*G1(4,3,1) - &
         &    G1(1,4,2)*G1(3,1,2)*G1(4,3,1) +     2*G1(1,4,2)*G1(2,2,2)*G1(3,1,2)*G1(4,3,1) - &
         &    2*G1(1,2,1)*G1(2,4,2)*G1(3,1,2)*G1(4,3,1) -     2*G1(1,2,2)*G1(2,4,2)*G1(3,1,2)*G1(4,3,1) - &
         &    2*G1(1,4,1)*G1(2,1,2)*G1(3,2,1)*G1(4,3,1) -     2*G1(1,4,2)*G1(2,1,1)*G1(3,2,2)*G1(4,3,1) - &
         &    2*G1(1,4,2)*G1(2,1,2)*G1(3,2,2)*G1(4,3,1) -     G1(2,4,2)*G1(3,2,2)*G1(4,3,1) + &
         &    2*G1(1,1,2)*G1(2,4,2)*G1(3,2,2)*G1(4,3,1) +     2*G1(1,2,2)*G1(2,1,1)*G1(3,4,1)*G1(4,3,1) + &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,4,1)*G1(4,3,1) +     ((-1 + 4*G1(1,2,2)*G1(2,1,2) + G1(1,1,2)*(2 - 4*G1(2,2,2)) + &
         &         2*G1(2,2,2))*G1(3,4,1)*G1(4,3,1))/2. +     ((G1(1,4,1)*((-2 + 4*G1(2,2,1))*G1(3,1,1) - 4*G1(2,1,1)*G1(3,2,1)) + &
         &         G1(1,2,1)*(-4*G1(2,4,1)*G1(3,1,1) + 4*G1(2,1,1)*G1(3,4,1)) +          (-1 + 2*G1(1,1,1))*(2*G1(2,4,1)*G1(3,2,1) + &
         &            (1 - 2*G1(2,2,1))*G1(3,4,1)))*G1(4,3,1))/2. -     G1(3,4,2)*G1(4,3,1) + G1(1,1,1)*G1(3,4,2)*G1(4,3,1) + &
         &    G1(1,1,2)*G1(3,4,2)*G1(4,3,1) +     2*G1(1,2,1)*G1(2,1,1)*G1(3,4,2)*G1(4,3,1) + &
         &    2*G1(1,2,2)*G1(2,1,1)*G1(3,4,2)*G1(4,3,1) +     2*G1(1,2,1)*G1(2,1,2)*G1(3,4,2)*G1(4,3,1) + &
         &    2*G1(1,2,2)*G1(2,1,2)*G1(3,4,2)*G1(4,3,1) +     G1(2,2,1)*G1(3,4,2)*G1(4,3,1) - &
         &    2*G1(1,1,1)*G1(2,2,1)*G1(3,4,2)*G1(4,3,1) +     G1(2,2,2)*G1(3,4,2)*G1(4,3,1) - &
         &    2*G1(1,1,2)*G1(2,2,2)*G1(3,4,2)*G1(4,3,1) -     G1(1,4,1)*G1(3,1,1)*G1(4,3,2) + &
         &    2*G1(1,4,1)*G1(2,2,1)*G1(3,1,1)*G1(4,3,2) -     2*G1(1,2,1)*G1(2,4,1)*G1(3,1,1)*G1(4,3,2) - &
         &    2*G1(1,2,2)*G1(2,4,1)*G1(3,1,1)*G1(4,3,2) -     2*G1(1,2,1)*G1(2,4,2)*G1(3,1,2)*G1(4,3,2) - &
         &    2*G1(1,4,1)*G1(2,1,1)*G1(3,2,1)*G1(4,3,2) -     2*G1(1,4,1)*G1(2,1,2)*G1(3,2,1)*G1(4,3,2) - &
         &    G1(2,4,1)*G1(3,2,1)*G1(4,3,2) +     2*G1(1,1,1)*G1(2,4,1)*G1(3,2,1)*G1(4,3,2) - &
         &    2*G1(1,4,2)*G1(2,1,1)*G1(3,2,2)*G1(4,3,2) - G1(3,4,1)*G1(4,3,2) +   &
         &  G1(1,1,1)*G1(3,4,1)*G1(4,3,2) + G1(1,1,2)*G1(3,4,1)*G1(4,3,2) +     2*G1(1,2,1)*G1(2,1,1)*G1(3,4,1)*G1(4,3,2) + &
         &    2*G1(1,2,2)*G1(2,1,1)*G1(3,4,1)*G1(4,3,2) +     2*G1(1,2,1)*G1(2,1,2)*G1(3,4,1)*G1(4,3,2) + &
         &    2*G1(1,2,2)*G1(2,1,2)*G1(3,4,1)*G1(4,3,2) +     G1(2,2,1)*G1(3,4,1)*G1(4,3,2) - &
         &    2*G1(1,1,1)*G1(2,2,1)*G1(3,4,1)*G1(4,3,2) +     G1(2,2,2)*G1(3,4,1)*G1(4,3,2) - &
         &    2*G1(1,1,2)*G1(2,2,2)*G1(3,4,1)*G1(4,3,2) +     2*G1(1,2,2)*G1(2,1,1)*G1(3,4,2)*G1(4,3,2) + &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,4,2)*G1(4,3,2) +     ((-1 + 4*G1(1,2,1)*G1(2,1,1) + G1(1,1,1)*(2 - 4*G1(2,2,1)) + &
         &         2*G1(2,2,1))*G1(3,4,2)*G1(4,3,2))/2. +     ((G1(1,4,2)*((-2 + 4*G1(2,2,2))*G1(3,1,2) - 4*G1(2,1,2)*G1(3,2,2)) + &
         &         G1(1,2,2)*(-4*G1(2,4,2)*G1(3,1,2) + 4*G1(2,1,2)*G1(3,4,2)) +          (-1 + 2*G1(1,1,2))*(2*G1(2,4,2)*G1(3,2,2) + &
         &            (1 - 2*G1(2,2,2))*G1(3,4,2)))*G1(4,3,2))/2. +     2*((G1(1,3,1)*(0.5 - G1(2,2,1)) + G1(1,2,1)*G1(2,3,1))*G1(3,1,1) + &
         &       ((2*G1(1,3,1)*G1(2,1,1) + (1 - 2*G1(1,1,1))*G1(2,3,1))*G1(3,2,1))/        2. + ((1 - 4*G1(1,2,1)*G1(2,1,1) - 2*G1(2,2,1) + &
         &            G1(1,1,1)*(-2 + 4*G1(2,2,1)))*(-1 + 2*G1(3,3,1)))/8.)*     (-0.5 + G1(4,4,1)) + G1(1,2,2)*G1(2,1,1)*G1(4,4,1) + &
         &    G1(1,2,1)*G1(2,1,2)*G1(4,4,1) +     2*G1(1,2,2)*G1(2,3,1)*G1(3,1,1)*G1(4,4,1) + &
         &    2*G1(1,3,1)*G1(2,1,2)*G1(3,2,1)*G1(4,4,1) -     2*G1(1,2,2)*G1(2,1,1)*G1(3,3,1)*G1(4,4,1) - &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,3,1)*G1(4,4,1) +     ((1 - 4*G1(1,2,2)*G1(2,1,2) - 2*G1(2,2,2) + &
         &         G1(1,1,2)*(-2 + 4*G1(2,2,2)))*(-1 + 2*G1(3,3,1))*       (-1 + 2*G1(4,4,1)))/8. + &
         &    2*((G1(1,3,2)*(0.5 - G1(2,2,2)) + G1(1,2,2)*G1(2,3,2))*G1(3,1,2) + &
         &       ((2*G1(1,3,2)*G1(2,1,2) + (1 - 2*G1(1,1,2))*G1(2,3,2))*G1(3,2,2))/        2. + ((1 - 4*G1(1,2,2)*G1(2,1,2) - 2*G1(2,2,2) + &
         &            G1(1,1,2)*(-2 + 4*G1(2,2,2)))*(-1 + 2*G1(3,3,2)))/8.)*     (-0.5 + G1(4,4,2)) + G1(1,2,2)*G1(2,1,1)*G1(4,4,2) + &
         &    G1(1,2,1)*G1(2,1,2)*G1(4,4,2) +     2*G1(1,2,1)*G1(2,3,2)*G1(3,1,2)*G1(4,4,2) + &
         &    2*G1(1,3,2)*G1(2,1,1)*G1(3,2,2)*G1(4,4,2) -     2*G1(1,2,2)*G1(2,1,1)*G1(3,3,2)*G1(4,4,2) - &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,3,2)*G1(4,4,2) +     ((1 - 4*G1(1,2,1)*G1(2,1,1) - 2*G1(2,2,1) + &
         &         G1(1,1,1)*(-2 + 4*G1(2,2,1)))*(-1 + 2*G1(3,3,2))*       (-1 + 2*G1(4,4,2)))/8.)/2.
  end function dimer_poly_fl2

!> #44: the polynomials of Predefined_Obs_Cotunneling in its 3 x 3 matrix G, N_FL = 1, N_SUN = 4, 6, 8 (N_SUN = 2: cotun_n2).
!> Copied from Predefined_Obs_Dimer_mod; any other N_SUN: 0
  Complex (Kind=Kind(0.d0)) function cotun_poly_sun(G, nsun)
    Implicit none
    Integer (Kind=Kind(1_8)) :: nan_bits
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G(3,3)
    Integer, intent(in) :: nsun
       cotun_poly_sun = (0.d0, 0.d0)
    select case (nsun)
    case (4)
       cotun_poly_sun =  (1024.*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))   + &
         &    4.*((-153.*G(1,3)*G(2,2) - 72.*G(1,2)*G(2,3))*G(3,1)    + &
         &       (-280.*G(1,3)*G(2,1) - 517.*G(1,1)*G(2,3))*G(3,2)    + &
         &       (-459.*G(1,2)*G(2,1) - 70.5*G(1,1)*G(2,2))*G(3,3))   + &
         &    64.*(4.*(-8.*G(1,3)*G(2,1) - 14.*G(1,1)*G(2,3))*G(3,2)  + &
         &       (-54.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))     + &
         &    16.*((17.*G(1,3)*G(2,2) + 8.*G(1,2)*G(2,3))*G(3,1)      + &
         &       (248.*G(1,3)*G(2,1) + 273.*G(1,1)*G(2,3))*G(3,2)     + &
         &       (253.*G(1,2)*G(2,1) + 18.*G(1,1)*G(2,2))*G(3,3))     + &
         &    4.*(25.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)    + &
         &       (25.*G(1,3)*G(2,1) + 65.*G(1,1)*G(2,3))*G(3,2)       + &
         &       (55.*G(1,2)*G(2,1) + 22.5*G(1,1)*G(2,2))*G(3,3)))/16.
    case (6)
       cotun_poly_sun = (7776.*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))    + &
         &    6.*((-481.*G(1,3)*G(2,2) - 156.*G(1,2)*G(2,3))*G(3,1)   + &
         &       (-840.*G(1,3)*G(2,1) - 1507.*G(1,1)*G(2,3))*G(3,2)   + &
         &       (-1342.*G(1,2)*G(2,1) - 147.5*G(1,1)*G(2,2))*G(3,3)) + &
         &    216.*(6*(-12.*G(1,3)*G(2,1) - 18.*G(1,1)*G(2,3))*G(3,2) + &
         &       (-105.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))    + &
         &    36.*((37.*G(1,3)*G(2,2) + 12.*G(1,2)*G(2,3))*G(3,1)     + &
         &       (768.*G(1,3)*G(2,1) + 661.*G(1,1)*G(2,3))*G(3,2)     + &
         &       (619.*G(1,2)*G(2,1) + 26.*G(1,1)*G(2,2))*G(3,3))     + &
         &    6.*(49.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)    + &
         &       (49.*G(1,3)*G(2,1) + 133.*G(1,1)*G(2,3))*G(3,2)      + &
         &       (112.*G(1,2)*G(2,1) + 45.5*G(1,1)*G(2,2))*G(3,3)))/36.
    case (8)
       cotun_poly_sun = (32768*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))    + &
         &    8*((-1105.*G(1,3)*G(2,2) - 272.*G(1,2)*G(2,3))*G(3,1)   + &
         &       (-1872.*G(1,3)*G(2,1) - 3305.*G(1,1)*G(2,3))*G(3,2)  + &
         &       (-2949.*G(1,2)*G(2,1) - 252.5*G(1,1)*G(2,2))*G(3,3)) + &
         &    512*(8*(-16.*G(1,3)*G(2,1) - 22.*G(1,1)*G(2,3))*G(3,2)  + &
         &       (-172.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))    + &
         &    64*((65.*G(1,3)*G(2,2) + 16.*G(1,2)*G(2,3))*G(3,1)      + &
         &       (1744.*G(1,3)*G(2,1) + 1281.*G(1,1)*G(2,3))*G(3,2)   + &
         &       (1209.*G(1,2)*G(2,1) + 34.*G(1,1)*G(2,2))*G(3,3))    + &
         &    8*(81.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)     + &
         &       (81.*G(1,3)*G(2,1) + 225.*G(1,1)*G(2,3))*G(3,2)      + &
         &       (189.*G(1,2)*G(2,1) + 76.5*G(1,1)*G(2,2))*G(3,3)))/64.
    case default
       ! device code cannot stop the run: a NaN is unmistakable; eng_corr / eng_tcorr stop the run on the host first
       nan_bits = int(z'7FF8000000000000', kind(1_8))
       cotun_poly_sun = cmplx(transfer(nan_bits, 0.d0), 0.d0, kind(0.d0))
    end select
  end function cotun_poly_sun


!> #44: the matrices of Predefined_Obs_dimer_eq(i,m,j,n) (GRC(a,b) = delta - G(b,a)) and its value, N_FL = 1 with
!> N_SUN = 4, 6, 8, or N_FL = 2
  Complex (Kind=Kind(0.d0)) function dimer_any(i, m, j, n, nd, nfl, nsun, Gm)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd, nfl, nsun
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)) :: G1(4,4,2)
    Integer :: p(4), a, c, f
    p(1) = i; p(2) = m; p(3) = j; p(4) = n
    do f = 1, min(nfl, 2)
       do a = 1, 4
          do c = 1, 4
             G1(a,c,f) = - Gm(p(c),p(a),f)               ! c >= a: grc(p(a),p(c)); c < a: -gr(p(c),p(a))
             if (c >= a .and. p(a) == p(c)) G1(a,c,f) = G1(a,c,f) + 1.d0
          enddo
       enddo
    enddo
    if (nfl == 1) then
       dimer_any = dimer_poly_sun(G1(:,:,1), nsun)
    else
       dimer_any = dimer_poly_fl2(G1)
    endif
  end function dimer_any

!> #44: Predefined_Obs_dimer_tau(i,m,j,n), N_FL = 1 with N_SUN = 4, 6, 8, or N_FL = 2 (the matrices of that routine)
  Complex (Kind=Kind(0.d0)) function dimer_tau_any(i, m, j, n, nd, nfl, nsun, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd, nfl, nsun
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,nfl), G0T(nd,nd,nfl), G00(nd,nd,nfl), GTT(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)) :: G1(4,4,2), zmi, zjn
    Integer :: f
    zmi = (0.d0, 0.d0); if (m == i) zmi = (1.d0, 0.d0)
    zjn = (0.d0, 0.d0); if (j == n) zjn = (1.d0, 0.d0)
    do f = 1, min(nfl, 2)
       G1(1,1,f) = 1.d0 - GTT(i,i,f); G1(1,2,f) = zmi - GTT(m,i,f);  G1(1,3,f) = - G0T(j,i,f);       G1(1,4,f) = - G0T(n,i,f)
       G1(2,1,f) = - GTT(i,m,f);      G1(2,2,f) = 1.d0 - GTT(m,m,f); G1(2,3,f) = - G0T(j,m,f);       G1(2,4,f) = - G0T(n,m,f)
       G1(3,1,f) = - GT0(i,j,f);      G1(3,2,f) = - GT0(m,j,f);      G1(3,3,f) = 1.d0 - G00(j,j,f); G1(3,4,f) = zjn - G00(n,j,f)
       G1(4,1,f) = - GT0(i,n,f);      G1(4,2,f) = - GT0(m,n,f);      G1(4,3,f) = - G00(j,n,f);      G1(4,4,f) = 1.d0 - G00(n,n,f)
    enddo
    if (nfl == 1) then
       dimer_tau_any = dimer_poly_sun(G1(:,:,1), nsun)
    else
       dimer_tau_any = dimer_poly_fl2(G1)
    endif
  end function dimer_tau_any

!> #44: Predefined_Obs_Cotunneling(i_c, i_f, j_c, j_f), N_FL = 1 with N_SUN = 4, 6, 8 (the matrix of that routine; N_FL = 2 has no
!> device form: plan_ok)
  Complex (Kind=Kind(0.d0)) function cotun_any(i_c, i_f, j_c, j_f, nd, nsun, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i_c, i_f, j_c, j_f, nd, nsun
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(3,3)
    G(1,1) = 1.d0 - GTT(i_f,i_f,1); G(1,2) = - G0T(j_c,i_f,1); G(1,3) = - G0T(j_f,i_f,1)
    G(2,1) = - GTT(i_f,i_c,1);      G(2,2) = - G0T(j_c,i_c,1); G(2,3) = - G0T(j_f,i_c,1)
    G(3,1) = - GT0(i_f,j_f,1);      G(3,2) = - G00(j_c,j_f,1); G(3,3) = 1.d0 - G00(j_f,j_f,1)
    cotun_any = cotun_poly_sun(G, nsun)
  end function cotun_any

!> #44: Predefined_Obs_dimer0_eq(i, m) of G, N_FL = 1 (any N_SUN) or N_FL = 2
  Complex (Kind=Kind(0.d0)) function dimer0_any(i, m, nd, nfl, ns, Gm)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, nd, nfl
    Real (Kind=Kind(0.d0)), intent(in) :: ns
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)) :: zk, zn
    zk = (0.d0, 0.d0); if (i == m) zk = (1.d0, 0.d0)
    zn = cmplx(ns, 0.d0, kind(0.d0))
    if (nfl == 1) then
       dimer0_any = zn*(0.5d0 - Gm(i,i,1))*(0.5d0 - Gm(m,m,1)) + zn*zn*(zk - Gm(m,i,1))*Gm(i,m,1)
    else
       dimer0_any = (0.5d0 - Gm(i,i,1))*(0.5d0 - Gm(m,m,1)) + (0.5d0 - Gm(i,i,2))*(0.5d0 - Gm(m,m,2)) + &
            &       (2.d0*zk - Gm(m,i,1) - Gm(m,i,2))*(Gm(i,m,1) + Gm(i,m,2))
    endif
  end function dimer0_any

  !> dimer correlation of the bonds bd(I,nb,1:2) (N_FL = 1, N_SUN = 2) into acc(:,1,:,:,k), acc0(:,k)
  Subroutine k_dimer(k, N, Nb, ns, wr, wi, nd, Gm, bd)
    Implicit none
    Integer, intent(in) :: k, N, Nb, nd
    Real (Kind=Kind(0.d0)), intent(in) :: ns, wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,1)
    Integer, intent(in) :: bd(N,Nb,2)
    Integer :: m, imj, no, no2, I, J, i1, j1
    Complex (Kind=Kind(0.d0)) :: s1, zs0
    !$omp target teams distribute private(imj,no,no2,s1) OMP_TARGET_TL
    do m = 0, N*Nb*Nb - 1
       imj = mod(m,N) + 1; no = mod(m/N,Nb) + 1; no2 = m/(N*Nb) + 1
       s1 = (0.d0, 0.d0)
       !$omp parallel do private(I,J) reduction(+:s1)
       do I = 1, N
          J = o_jc(I,imj)
          s1 = s1 + dimer_n2(bd(I,no,1), bd(I,no,2), bd(J,no2,1), bd(J,no2,2), nd, Gm)
       enddo
       !$omp end parallel do
       acc(imj,1,no,no2,k) = acc(imj,1,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
    enddo
    !$omp target teams distribute private(I,i1,j1,zs0) OMP_TARGET_TL
    do no = 1, Nb
       zs0 = (0.d0, 0.d0)
       !$omp parallel do private(I,i1,j1) reduction(+:zs0)
       do I = 1, N
          i1 = bd(I,no,1); j1 = bd(I,no,2)
          ! Predefined_Obs_dimer0_eq, N_FL = 1, I /= M
          zs0 = zs0 + ns*((0.5d0 - Gm(i1,i1,1))*(0.5d0 - Gm(j1,j1,1))) + (ns*ns)*((0.d0,0.d0) - Gm(j1,i1,1))*Gm(i1,j1,1)
       enddo
       !$omp end parallel do
       acc0(no,k) = acc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
    enddo
  End Subroutine k_dimer

  !> time-displaced bond correlation (dimer or cotunneling, N_FL = 1, N_SUN = 2) of the bonds bd(I,nb,1:2) at slice nt into
  !> tacc(:,nt+1,:,:,k); the dimer also its background (Predefined_Obs_dimer0_eq of GTT) into tacc0(:,k)
  Subroutine k_tbond(k, sub, nt, wr, wi, N, Nb, nd, GT0, G0T, G00, GTT, bd)
    Implicit none
    Integer, intent(in) :: k, sub, nt, N, Nb, nd
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Integer, intent(in) :: bd(N,Nb,2)
    Integer :: m, imj, no, no2, I, J, i1, j1, it
    Complex (Kind=Kind(0.d0)) :: s1, zs0
    Real (Kind=Kind(0.d0)) :: ns
    it = nt + 1
    ns = 2.d0
    !$omp target teams distribute private(imj,no,no2,s1) OMP_TARGET_TL
    do m = 0, N*Nb*Nb - 1
       imj = mod(m,N) + 1; no = mod(m/N,Nb) + 1; no2 = m/(N*Nb) + 1
       s1 = (0.d0, 0.d0)
       !$omp parallel do private(I,J) reduction(+:s1)
       do I = 1, N
          J = o_jc(I,imj)
          if (sub == OBS_TDIMER) then
             s1 = s1 + dimer_tau_n2(bd(I,no,1), bd(I,no,2), bd(J,no2,1), bd(J,no2,2), nd, GT0, G0T, G00, GTT)
          else
             s1 = s1 + cotun_n2(bd(I,no,1), bd(I,no,2), bd(J,no2,1), bd(J,no2,2), nd, GT0, G0T, G00, GTT)
          endif
       enddo
       !$omp end parallel do
       tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
    enddo
    if (sub /= OBS_TDIMER) return
    !$omp target teams distribute private(I,i1,j1,zs0) OMP_TARGET_TL
    do no = 1, Nb
       zs0 = (0.d0, 0.d0)
       !$omp parallel do private(I,i1,j1) reduction(+:zs0)
       do I = 1, N
          i1 = bd(I,no,1); j1 = bd(I,no,2)
          ! Predefined_Obs_dimer0_eq of GTT, N_FL = 1, I /= M
          zs0 = zs0 + ns*((0.5d0 - GTT(i1,i1,1))*(0.5d0 - GTT(j1,j1,1))) + (ns*ns)*((0.d0,0.d0) - GTT(j1,i1,1))*GTT(i1,j1,1)
       enddo
       !$omp end parallel do
       tacc0(no,k) = tacc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
    enddo
  End Subroutine k_tbond

  !> #44: k_dimer for N_FL = 1 with N_SUN = 4, 6, 8, or N_FL = 2 (dimer_any, dimer0_any)
  Subroutine k_dimer_any(k, N, Nb, nfl, nsun, wr, wi, nd, Gm, bd)
    Implicit none
    Integer, intent(in) :: k, N, Nb, nfl, nsun, nd
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Integer, intent(in) :: bd(N,Nb,2)
    Integer :: m, imj, no, no2, I, J
    Complex (Kind=Kind(0.d0)) :: s1, zs0
    !$omp target teams distribute private(imj,no,no2,s1) OMP_TARGET_TL
    do m = 0, N*Nb*Nb - 1
       imj = mod(m,N) + 1; no = mod(m/N,Nb) + 1; no2 = m/(N*Nb) + 1
       s1 = (0.d0, 0.d0)
       !$omp parallel do private(I,J) reduction(+:s1)
       do I = 1, N
          J = o_jc(I,imj)
          s1 = s1 + dimer_any(bd(I,no,1), bd(I,no,2), bd(J,no2,1), bd(J,no2,2), nd, nfl, nsun, Gm)
       enddo
       !$omp end parallel do
       acc(imj,1,no,no2,k) = acc(imj,1,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
    enddo
    !$omp target teams distribute private(I,zs0) OMP_TARGET_TL
    do no = 1, Nb
       zs0 = (0.d0, 0.d0)
       !$omp parallel do private(I) reduction(+:zs0)
       do I = 1, N
          zs0 = zs0 + dimer0_any(bd(I,no,1), bd(I,no,2), nd, nfl, dble(nsun), Gm)
       enddo
       !$omp end parallel do
       acc0(no,k) = acc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
    enddo
  End Subroutine k_dimer_any

  !> #44: k_tbond for N_FL = 1 with N_SUN = 4, 6, 8, or N_FL = 2 (dimer only) (dimer_tau_any, cotun_any, dimer0_any of GTT)
  Subroutine k_tbond_any(k, sub, nt, wr, wi, N, Nb, nfl, nsun, nd, GT0, G0T, G00, GTT, bd)
    Implicit none
    Integer, intent(in) :: k, sub, nt, N, Nb, nfl, nsun, nd
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,nfl), G0T(nd,nd,nfl), G00(nd,nd,nfl), GTT(nd,nd,nfl)
    Integer, intent(in) :: bd(N,Nb,2)
    Integer :: m, imj, no, no2, I, J, it
    Complex (Kind=Kind(0.d0)) :: s1, zs0
    it = nt + 1
    !$omp target teams distribute private(imj,no,no2,s1) OMP_TARGET_TL
    do m = 0, N*Nb*Nb - 1
       imj = mod(m,N) + 1; no = mod(m/N,Nb) + 1; no2 = m/(N*Nb) + 1
       s1 = (0.d0, 0.d0)
       !$omp parallel do private(I,J) reduction(+:s1)
       do I = 1, N
          J = o_jc(I,imj)
          if (sub == OBS_TDIMER) then
             s1 = s1 + dimer_tau_any(bd(I,no,1), bd(I,no,2), bd(J,no2,1), bd(J,no2,2), nd, nfl, nsun, GT0, G0T, G00, GTT)
          else
             s1 = s1 + cotun_any(bd(I,no,1), bd(I,no,2), bd(J,no2,1), bd(J,no2,2), nd, nsun, GT0, G0T, G00, GTT)
          endif
       enddo
       !$omp end parallel do
       tacc(imj,it,no,no2,k) = tacc(imj,it,no,no2,k) + s1*cmplx(wr,wi,kind(0.d0))
    enddo
    if (sub /= OBS_TDIMER) return
    !$omp target teams distribute private(I,zs0) OMP_TARGET_TL
    do no = 1, Nb
       zs0 = (0.d0, 0.d0)
       !$omp parallel do private(I) reduction(+:zs0)
       do I = 1, N
          zs0 = zs0 + dimer0_any(bd(I,no,1), bd(I,no,2), nd, nfl, dble(nsun), GTT)
       enddo
       !$omp end parallel do
       tacc0(no,k) = tacc0(no,k) + zs0*cmplx(wr,wi,kind(0.d0))
    enddo
  End Subroutine k_tbond_any

  !> the run-time weights of a step to the device (ob_w(1:nw)), per measurement
  Subroutine put_weights(w, nw)
    Integer, intent(in) :: nw
    Real (Kind=Kind(0.d0)), intent(in) :: w(nw)
    ob_w(1:nw) = w
    ! H->D: weights of the bosonic fields of this slice (N or N^2 + N reals)
    call Sync_to_device_r('field weights of the measurement', nw, ob_w)
  End Subroutine put_weights

  Subroutine eng_wsum(k, w, nw, Z)
    Integer, intent(in) :: k, nw
    Real (Kind=Kind(0.d0)), intent(in) :: w(nw)
    Complex (Kind=Kind(0.d0)), intent(out) :: Z
    Complex (Kind=Kind(0.d0)) :: s
    call put_weights(w, nw)
    if (m_symm) then
       call k_wsum(obs_steps(k)%n, obs_steps(k)%nsun, m_nd, m_nfl, Gw, s)
    else
       call k_wsum(obs_steps(k)%n, obs_steps(k)%nsun, m_nd, m_nfl, G_d, s)
    endif
    ! D->H: one complex number per helper call (the reduction)
    Z = s*m_ff
  End Subroutine eng_wsum

  !> s = sum_i (1 - 2 GRC(i,i,1))^nsun w(i), i = 1..N (Predefined_Obs_parity_sum)
  Subroutine k_wsum(N, nsun, nd, nfl, Gm, s)
    Integer, intent(in) :: N, nsun, nd, nfl
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)), intent(out) :: s
    Integer :: I
    Complex (Kind=Kind(0.d0)) :: z
    s = (0.d0, 0.d0)
    !$omp target teams distribute parallel do private(z) reduction(+:s) map(tofrom: s) OMP_TARGET_TL
    do I = 1, N
       z = (1.d0, 0.d0) - 2.d0*((1.d0, 0.d0) - Gm(I,I,1))
       s = s + z**nsun*real(ob_w(I), kind(0.d0))
    enddo
  End Subroutine k_wsum

  Subroutine eng_wcorr(k, slot, ZW, w, nw)
    Integer, intent(in) :: k, slot, nw
    Complex (Kind=Kind(0.d0)), intent(in) :: ZW
    Real (Kind=Kind(0.d0)), intent(in) :: w(nw)
    Real (Kind=Kind(0.d0)) :: wr, wi
    Integer :: offset
    offset = pool_offset(slot, m_neslot)
    wr = real(ZW)*m_ff; wi = aimag(ZW)*m_ff
    call put_weights(w, nw)
    associate (s => obs_steps(k))
      if (m_symm) then
         call k_wcorr(offset+m_eslot(s%ref(1)), s%sub, s%n, s%nsun, wr, wi, m_nd, m_nfl, Gw)
      else
         call k_wcorr(offset+m_eslot(s%ref(1)), s%sub, s%n, s%nsun, wr, wi, m_nd, m_nfl, G_d)
      endif
    end associate
  End Subroutine eng_wcorr

  !> correlations with field weights on the sites 1..N (= G indices): OBS_PARITY (ob_w = facc(N,N), fac(N);
  !> Predefined_Obs_eq_parity_measure), OBS_GSIGN (ob_w = site signs; Predefined_Obs_eq_Green_sign_measure)
  Subroutine k_wcorr(k, sub, N, nsun, wr, wi, nd, nfl, Gm)
    Integer :: ser_i
    Integer, intent(in) :: k, sub, N, nsun, nd, nfl
    Real (Kind=Kind(0.d0)), intent(in) :: wr, wi
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Integer :: imj, I, J
    Complex (Kind=Kind(0.d0)) :: s1, z, a, b, zs0
    Real (Kind=Kind(0.d0)) :: zr, zim
    if (sub == OBS_GSIGN) then
       !$omp target teams distribute private(s1) OMP_TARGET_TL
       do imj = 1, N
          s1 = (0.d0, 0.d0)
          !$omp parallel do private(I,J,a) reduction(+:s1)
          do I = 1, N
             J = o_jc(I,imj)
             a = -Gm(J,I,1); if (I == J) a = a + (1.d0, 0.d0)            ! GRC(I,J,1)
             s1 = s1 + dble(nsun)*(real(ob_w(I), kind(0.d0))*real(ob_w(J), kind(0.d0)))*a
          enddo
          !$omp end parallel do
          acc(imj,1,1,1,k) = acc(imj,1,1,1,k) + s1*cmplx(wr,wi,kind(0.d0))
       enddo
       return
    endif
    !$omp target teams distribute private(s1) OMP_TARGET_TL
    do imj = 1, N
       s1 = (0.d0, 0.d0)
       !$omp parallel do private(I,J,a,b,z) reduction(+:s1)
       do I = 1, N
          J = o_jc(I,imj)
          if (I == J) then
             z = (1.d0, 0.d0)
          else
             a = (1.d0, 0.d0) - 2.d0*((1.d0, 0.d0) - Gm(I,I,1))
             b = (1.d0, 0.d0) - 2.d0*((1.d0, 0.d0) - Gm(J,J,1))
             z = a*b + 4.d0*((-Gm(J,I,1))*Gm(I,J,1))                    ! 4 GRC(I,J,1) GR(I,J,1), I /= J
             z = z**nsun*real(ob_w(I + N*(J-1)), kind(0.d0))
          endif
          s1 = s1 + z
       enddo
       !$omp end parallel do
       acc(imj,1,1,1,k) = acc(imj,1,1,1,k) + s1*cmplx(wr,wi,kind(0.d0))
    enddo
    zs0 = (0.d0, 0.d0)
    !$omp target teams distribute parallel do private(a) reduction(+:zs0) map(tofrom: zs0) OMP_TARGET_TL
    do I = 1, N
       a = (1.d0, 0.d0) - 2.d0*((1.d0, 0.d0) - Gm(I,I,1))
       zs0 = zs0 + a**nsun*real(ob_w(N*N + I), kind(0.d0))
    enddo
    ! the background term (real and imaginary part as reals: no complex scalar enters a target region)
    zr = real(zs0, kind(0.d0)); zim = aimag(zs0)
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    acc0(1,k) = acc0(1,k) + cmplx(zr,zim,kind(0.d0))*cmplx(wr,wi,kind(0.d0))
    enddo
  End Subroutine k_wcorr

  Subroutine eng_recon(k, G, nd, nfl)
    Integer, intent(in) :: k, nd, nfl
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(nd, nd, nfl)
    If (residence%shape%measure_steps>0) Return
    Call reconstruct_group(k,nd,nfl,1,G)
  End Subroutine eng_recon

  Subroutine reconstruct_group(k,nd,nfl,nw,G)
    Integer, intent(in) :: k, nd, nfl, nw
    Complex(Kind=Kind(0.d0)), intent(inout) :: G(nd,nd,nfl*nw)
    If (residence%shape%measure_steps>0) m_counts%recon=m_counts%recon+1
    associate (s => obs_steps(k))
      if (s%sub == OBS_RC_PH) then
         call k_recon(.true., s%conj, s%nfr, s%nfc, s%n, nd, nfl, nw, G, s%n*s%n, ob_tx(s%x0+1))
      else
         call k_recon(.false., s%conj, s%nfr, s%nfc, nd, nd, nfl, nw, G, 1, ob_tx(1))
      endif
    end associate
  End Subroutine reconstruct_group

  !> flavour nfr of G from nfc on i, j = 1..n: ph: delta_ij - X(i,j) op(G(j,i,nfc,w)), else op(G(i,j,nfc,w)); op = conjg if cj
  Subroutine k_recon(ph, cj, nfr, nfc, n, nd, nfl, nw, Gm, nx, X)
    Logical, intent(in) :: ph, cj
    Integer, intent(in) :: nfr, nfc, n, nd, nfl, nw, nx
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gm(nd,nd,nfl,nw)
    Real (Kind=Kind(0.d0)), intent(in) :: X(nx)             ! sign table X(n,n) (ph), else unused
    Integer :: i, j, w
    Complex (Kind=Kind(0.d0)) :: z
    !$omp target teams distribute parallel do collapse(3) private(z) OMP_TARGET_TL
    do w=1,nw
       do j = 1, n
          do i = 1, n
             if (ph) then
                z = Gm(j,i,nfc,w)
                if (cj) z = conjg(z)
                z = -real(X(i + n*(j-1)), kind(0.d0))*z
                if (i == j) z = z + (1.d0, 0.d0)
             else
                z = Gm(i,j,nfc,w)
                if (cj) z = conjg(z)
             endif
             Gm(i,j,nfr,w) = z
          enddo
       enddo
    enddo
  End Subroutine k_recon

  Subroutine eng_trecon(k, GT0, G0T, nd, nfl)
    Integer, intent(in) :: k, nd, nfl
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(nd, nd, nfl), G0T(nd, nd, nfl)
    If (residence%shape%measure_steps>0) Return
    Call reconstruct_pair(k,nd,nfl,1,GT0,G0T)
  End Subroutine eng_trecon

  Subroutine reconstruct_pair(k,nd,nfl,nw,GT0,G0T)
    Integer, intent(in) :: k, nd, nfl, nw
    Complex(Kind=Kind(0.d0)), intent(inout) :: GT0(nd,nd,nfl*nw),G0T(nd,nd,nfl*nw)
    If (residence%shape%measure_steps>0) m_counts%recon=m_counts%recon+1
    associate (s => obs_steps(k))
      if (s%sub == OBS_RC_PH) then
         call k_trecon(.true., s%conj, s%nfr, s%nfc, s%n, nd, nfl, nw, GT0, G0T, s%n*s%n, ob_tx(s%x0+1))
      else
         call k_trecon(.false., s%conj, s%nfr, s%nfc, nd, nd, nfl, nw, GT0, G0T, 1, ob_tx(1))
      endif
    end associate
  End Subroutine reconstruct_pair

  !> GT0, G0T of flavour nfr from nfc on i, j = 1..n: ph: G0T_r(i,j) = -X(i,j) op(GT0_c(j,i)), GT0_r(i,j) = -X(i,j) op(G0T_c(j,i));
  !> else GT0_r = op(GT0_c), G0T_r = op(G0T_c)
  Subroutine k_trecon(ph, cj, nfr, nfc, n, nd, nfl, nw, GT0, G0T, nx, X)
    Logical, intent(in) :: ph, cj
    Integer, intent(in) :: nfr, nfc, n, nd, nfl, nw, nx
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(nd,nd,nfl,nw), G0T(nd,nd,nfl,nw)
    Real (Kind=Kind(0.d0)), intent(in) :: X(nx)             ! sign table X(n,n) (ph), else unused
    Integer :: i, j, w
    Complex (Kind=Kind(0.d0)) :: a, b
    Real (Kind=Kind(0.d0)) :: x1
    !$omp target teams distribute parallel do collapse(3) private(a, b, x1) OMP_TARGET_TL
    do w=1,nw
       do j = 1, n
          do i = 1, n
             if (ph) then
                a = GT0(j,i,nfc,w); b = G0T(j,i,nfc,w); x1 = -real(X(i + n*(j-1)), kind(0.d0))
             else
                a = G0T(i,j,nfc,w); b = GT0(i,j,nfc,w); x1 = 1.d0
             endif
             if (cj) then
                a = conjg(a); b = conjg(b)
             endif
             G0T(i,j,nfr,w) = x1*a
             GT0(i,j,nfr,w) = x1*b
          enddo
       enddo
    enddo
  End Subroutine k_trecon

!--------------------------------------------------------------------
!> @brief Named synchronisation point 'observables, end of bin' (hook Device_obs_flush, before Pr_obs): adds the device
!> accumulators into the host observables of the plan and zeroes them.
!--------------------------------------------------------------------
  Subroutine gpu_measure_flush()
    Implicit none
    Type(observable_set), pointer :: dest
    Integer :: slot

    If (residence%shape%measure_steps>0) Then
       Call Dev_resident_idle()
       If (m_counts%eq==m_flushed_eq.and.m_counts%tau==m_flushed_tau) Return
       m_flushed_eq=m_counts%eq
       m_flushed_tau=m_counts%tau
       m_counts%flush=m_counts%flush+1
       m_counts%bin_bytes=m_counts%bin_bytes+2*gpu_measure_pool_bytes()
    Endif
    if (m_tdev) then
       call Sync_to_host('tau observables, end of bin', size(tacc), tacc)
       call Sync_to_host('tau observables, end of bin', size(tacc0), tacc0)
       If (residence%shape%measure_steps>0) Call check_measure_sync()
       do slot = 1, m_owners
          dest => Observable_destination(m_first + (slot-1))
          if (associated(dest)) then
             call flush_tau(dest%tau, (slot-1)*m_ntslot)
          else
             call flush_tau(Obs_tau, 0)
          endif
       enddo
       tacc = (0.d0, 0.d0); tacc0 = (0.d0, 0.d0)
       ! H->D: zero the device accumulators again
       call Sync_to_device('tau observables, end of bin', size(tacc), tacc)
       call Sync_to_device('tau observables, end of bin', size(tacc0), tacc0)
    endif
    if (.not. m_dev) return
    call Sync_to_host('observables, end of bin', size(acc), acc)
    call Sync_to_host('observables, end of bin', size(acc0), acc0)
    call Sync_to_host('observables, end of bin', size(ob_vacc), ob_vacc)
    If (residence%shape%measure_steps>0) Call check_measure_sync()
    do slot = 1, m_owners
       dest => Observable_destination(m_first + (slot-1))
       if (associated(dest)) then
          call flush_eq(dest%eq, dest%local, (slot-1)*m_neslot, (slot-1)*obs_ntarget)
       else
          call flush_eq(Obs_eq, Obs_local, 0, 0)
       endif
    enddo
    acc = (0.d0, 0.d0); acc0 = (0.d0, 0.d0); ob_vacc = (0.d0, 0.d0)
    call Sync_to_device('observables, end of bin', size(acc), acc)
    call Sync_to_device('observables, end of bin', size(acc0), acc0)
    call Sync_to_device('observables, end of bin', size(ob_vacc), ob_vacc)
    If (residence%shape%measure_steps>0) Call check_measure_sync()
  contains
    Subroutine flush_tau(Obs_tau, offset)
      Type(Obser_Latt), allocatable, intent(inout) :: Obs_tau(:)
      Integer, intent(in) :: offset
      Integer :: r, k, n3, n4, nt
      do r = 1, obs_nref
         if (m_tslot(r) == 0) cycle
         k = offset + m_tslot(r)
         associate (o => Obs_tau(obs_refs(r)%channel))
           nt = size(o%Obs_Latt,2); n3 = size(o%Obs_Latt,3); n4 = size(o%Obs_Latt,4)
           o%Obs_Latt = o%Obs_Latt + tacc(:,1:nt,1:n3,1:n4,k)
           if (obs_refs(r)%with_latt0) o%Obs_Latt0 = o%Obs_Latt0 + tacc0(1:size(o%Obs_Latt0),k)
         end associate
      enddo
    End Subroutine flush_tau

    Subroutine flush_eq(Obs_eq, Obs_local, offset, voffset)
      Type(Obser_Latt), allocatable, intent(inout) :: Obs_eq(:)
      Type(Obser_Latt_local), allocatable, intent(inout) :: Obs_local(:)
      Integer, intent(in) :: offset, voffset
      Integer :: r, g, k, n3, n4
      do r = 1, obs_nref
         if (m_eslot(r) == 0) cycle
         k = offset + m_eslot(r)
         associate (o => Obs_eq(obs_refs(r)%channel))
           n3 = size(o%Obs_Latt,3); n4 = size(o%Obs_Latt,4)
           o%Obs_Latt = o%Obs_Latt + acc(:,:,1:n3,1:n4,k)
           if (obs_refs(r)%with_latt0) o%Obs_Latt0 = o%Obs_Latt0 + acc0(1:size(o%Obs_Latt0),k)
         end associate
      enddo
      do g = 1, obs_ntarget
         r = obs_tg(1,g)
         call add_at(Obs_local(obs_refs(r)%channel)%Obs_Latt, obs_tg(2,g), ob_vacc(voffset+g))
      enddo
    End Subroutine flush_eq

    Subroutine add_at(x, e, v)
      Complex (Kind=Kind(0.d0)), intent(inout) :: x(*)
      Integer, intent(in) :: e
      Complex (Kind=Kind(0.d0)), intent(in) :: v
      x(e) = x(e) + v
    End Subroutine add_at
  End Subroutine gpu_measure_flush

!> @brief Releases the device arrays, the tables and the plans.
  Subroutine gpu_measure_finalize()
    Implicit none
    Obs_FT_hook => null()
    call ft_free()
    If (residence%shape%measure_steps>0) Then
       Call Dev_resident_idle()
       If (m_counts%eq/=m_flushed_eq.or.m_counts%tau/=m_flushed_tau) Call Resident_error('unflushed measurements')
       Call Dev_unmap_obs()
       m_tdev=.false.
       m_dev=.false.
    Endif
    if (allocated(Gw).and.residence%shape%measure_steps==0) then
       call Dev_unmap_obs_gw()
       deallocate(Gw)
    endif
    if (allocated(Ts).and.residence%shape%measure_steps==0) then
       call Dev_unmap_obs_ts()
       deallocate(Ts)
    endif
    if (symm_built) then
       call Dev_unmap_symm()
       deallocate(Asy, Bsy, Tmp)
       symm_built = .false.
    endif
    if (m_tdev) then
       call Dev_unmap_obs_tau()
       deallocate(tacc, tacc0)
       m_tdev = .false.
    endif
    if (m_dev) then
       call Dev_unmap_obs()
       deallocate(acc, acc0, ob_vacc)
       m_dev = .false.
    endif
    if (allocated(o_jc)) deallocate(o_jc)
    if (allocated(ob_ti)) deallocate(ob_ti, ob_te, ob_tc, ob_tg, ob_tx, ob_w)
    if (allocated(m_eslot)) deallocate(m_eslot, m_tslot)
    m_eq = .false.; m_tau = .false.; m_fetch = .false.
    m_first = 0; m_owners = 1
    call Obs_dev_reset()
  End Subroutine gpu_measure_finalize

!--------------------------------------------------------------------
  Subroutine gpu_ft_latt(X, Y, Latt, ns, m)
    Implicit none
    Integer, Intent(In) :: ns, m
    Complex (Kind=Kind(0.d0)), Intent(In)    :: X(ns, m)
    Complex (Kind=Kind(0.d0)), Intent(Inout) :: Y(ns, m)
    Type (Lattice), Intent(In) :: Latt
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), czero = (0.d0,0.d0)
    Real (Kind=Kind(0.d0)) :: XK_p(2), IR_p(2), ang, vec(8)
    Integer :: nr, nk
    Logical :: same

    vec = [Latt%a1_p, Latt%a2_p, Latt%b1_p, Latt%b2_p]
    same = allocated(ft_P)
    if (same) same = (size(ft_P,1) == ns)
    if (same) same = all(ft_vec == vec) .and. all(ft_list == Latt%list(1:ns,:)) .and. all(ft_listk == Latt%listk(1:ns,:))
    if (.not. same) then
       call ft_free()
       allocate(ft_P(ns,ns), ft_list(ns,2), ft_listk(ns,2))
       ft_vec = vec; ft_list = Latt%list(1:ns,:); ft_listk = Latt%listk(1:ns,:)
       do nk = 1, ns
          XK_p = dble(Latt%listk(nk,1))*Latt%b1_p + dble(Latt%listk(nk,2))*Latt%b2_p
          do nr = 1, ns
             IR_p = dble(Latt%list(nr,1))*Latt%a1_p + dble(Latt%list(nr,2))*Latt%a2_p
             ang = -Iscalar(XK_p, IR_p)
             ft_P(nr,nk) = cmplx(cos(ang), sin(ang), kind(0.d0))
          enddo
       enddo
       ! one-time upload of the phase table
       call Dev_map_ft_phase()
    endif
    if (allocated(ft_X)) then
       if (size(ft_X,2) /= m .or. size(ft_X,1) /= ns) then
          call Dev_unmap_ft_work()
          deallocate(ft_X, ft_Y)
       endif
    endif
    if (.not. allocated(ft_X)) then
       allocate(ft_X(ns,m), ft_Y(ns,m))
       call Dev_map_ft_work()
    endif
    ft_X = X
    ! H->D of the observable, GEMM, D->H of the transform (once per observable and bin)
    call Sync_to_device('Fourier transform input', size(ft_X), ft_X)
    call la_zgemm('T', 'N', ns, m, ns, cone, ft_P, ns, ft_X, ns, czero, ft_Y, ns)
    call Sync_to_host('Fourier transform output', size(ft_Y), ft_Y)
    Y = ft_Y/dble(ns)
  End Subroutine gpu_ft_latt

!> Releases the buffers of gpu_ft_latt.
  Subroutine ft_free()
    Implicit none
    if (allocated(ft_P)) then
       call Dev_unmap_ft_phase()
       deallocate(ft_P, ft_list, ft_listk)
    endif
    if (allocated(ft_X)) then
       call Dev_unmap_ft_work()
       deallocate(ft_X, ft_Y)
    endif
  End Subroutine ft_free

End Module gpu_measure_mod
#endif
