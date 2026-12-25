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

!> @brief Householder stabilisation on a group of resident walkers.
!> @details All flavours share temporary arrays in succession. A single
!> factorisation or product spans all members of the locked group. Persistent
!> matrices use physical owner indices, while temporary matrices start at one.
#include "omp_capabilities.inc"
Module gpu_stab_group_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use accelerate_mod, only: Accel_backend
  Use accel_config_mod, only: Accel_get_log, Accel_get_str
  Use debug_config_mod, only: Debug_is
  Use accel_coverage_mod, only: Coverage_add, COV_ASSISTED
  Use resident_layout_mod, only: resident_shape_t, Resident_add, Resident_error, Resident_product
  Use device_memory_mod, only: residence, G_d, &
       & udw_U, udw_V, udw_D, udw_det, udv_U, udv_V, udv_D, udv_det, Dev_resident_active, Dev_resident_member, &
       & Sync_to_device_i, Sync_to_host_r, Sync_skipped, Sync_to_host, Sync_to_device
  Use linalg_mod, only: la_decompose_q_members, la_qrpp_order, la_not_finite, la_zgeqrf_batch, la_zgemm_batch, la_ztrsm_batch, &
       & la_zgetrf_batch, la_device_sync, la_batch_workspace, la_batch_available, LA_BATCH_GROUP, LA_BATCH_HOST, LA_BATCH_SINGLE
  Use QDRP_mod, only: Pivot_phase
  Use UDV_State_mod, only: UDV_LAYOUT, UDV_State
  Use qmc_walker_mod, only: qmc_walker_t
  Use stabilisation_mod, only: g_check_t, stab_op_t, STAB_RESET, STAB_RESET_STORED, STAB_ADVANCE, STAB_STORE, STAB_GREEN
  Use qmc_group_mod, only: walker_group_t
  Use group_work_mod, only: stab_work_t
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Ltrot, Projector
  Use Control, only: Control_Check_Phase, Control_Is_Finite, Control_All_Finite_Mat
  Use gpu_wrap_mod, only: gpu_wrapur_group, gpu_wrapul_group
  Use gpu_stab_mod, only: gpu_column_norm, is_nonfinite, div_re, gpu_scale_guard, gpu_qr_phase, &
       & gpu_tracked_phase, gpu_cgr_factor_phase, gpu_lu_products, gpu_lu_phase_select, PH_ABORT, gpu_column_deviation, &
       & h2_overflow_stop, gpu_tpup_entry
  Implicit none
  Private
  Public :: gpu_stab_group_plan, gpu_stab_group_setup, gpu_stab_group_finalize, gpu_stab_group_stats
  Public :: gpu_qrpp_group, gpu_apply_q_group
  Public :: gpu_stab_group_pack, gpu_stab_group_apply
  Public :: gpu_stab_group_tau_reset, gpu_stab_group_tau_wrap

  Integer, parameter :: dp=kind(0.d0), left=1, right=2
  Complex(dp), parameter :: one=(1.d0,0.d0), zero=(0.d0,0.d0)

  !> @brief Completed group operations per process, including calls by tau.
  !> @details Method distinguishes individual calls, host loops and device batches.
  Type, public :: group_stab_stats_t
     Integer :: width=0, method=0
     Integer(int64) :: qr=0, apply_q=0, member_q=0, gemm=0, trsm=0, lu=0
     Integer(int64) :: steps=0, exchange=0, decompose=0, cgr=0, tau_wrap=0
     Integer(int64) :: phase_checks=0
     Real(dp) :: phase_max=0.d0
  End type
  Type(group_stab_stats_t) :: counts
  Logical :: use_lu, compare_phase
  Type(stab_work_t), public :: stab_work      !< scratch of the group in work, shared with the tau solve (gpu_tau_mod)

Contains
  !> @brief Reserve the work of the chosen Householder variant before any mapping.
  !> @details The same backend address lists serve all slots. Resident_plan
  !> checks the individual matrix extents, their products and the byte total.
  Subroutine gpu_stab_group_plan(s)
    Type(resident_shape_t), intent(inout) :: s
    If (UDV_LAYOUT/='default') Call Resident_error('grouped stabilisation requires default storage')
    If (Projector) Call Resident_error('grouped stabilisation requires finite temperature')
    If (s%with_stab) Call Resident_error('repeated stabilisation reservation')
    If (Accel_get_log('gpu_stab_bgs') .or. Accel_get_log('gpu_stab_bgs_cgr')) &
         & Call Resident_error('grouped stabilisation requires Householder QR')
    If (.not.la_batch_available() .and. Accel_backend()/='host') Call Resident_error('grouped QR unavailable')
    ! Bound the largest leading dimension and stride before a backend workspace query.
    If (Resident_product([s%n,s%n,s%width],1_int64)>huge(0)/merge(4,1,s%with_tau)) &
         & Call Resident_error('size overflow in array index')
    s%with_stab=.true.
    Call Resident_add(s%backend_bytes,la_batch_workspace(s%width,s%n,s%with_tau))
    Call Coverage_add('stab_scheme','resident Householder QR',COV_ASSISTED, &
         & 'host stable sort of column norms, permutation sign, scale and precision checks, field phase and reconstruction')
    If (Accel_get_str('cgr_phase')=='lu' .or. Debug_is('cgr_phase_check','.true.')) &
         & Call Coverage_add('cgr_phase','resident LU determinant',COV_ASSISTED,'host selection and check of LU phases')
  End Subroutine gpu_stab_group_plan

  !> @brief Open the shared work arrays for a newly mapped group.
  !> @details All persistent state belongs to the individual owners.
  Subroutine gpu_stab_group_setup()
    If (.not.residence%shape%with_stab) Call Resident_error('unreserved QR workspace')
    Associate(s=>residence%shape)
      Call stab_work%alloc(s%n,s%n*merge(2,1,s%with_tau),s%width)
    End Associate
    counts=group_stab_stats_t()
    counts%width=residence%shape%width
    compare_phase=Debug_is('cgr_phase_check','.true.')
    use_lu=Accel_get_str('cgr_phase')=='lu' .or. compare_phase
  End Subroutine gpu_stab_group_setup

  !> @brief Return execution evidence for the stabilisation slot.
  !> @details The counters advance only after a checked numerical call.
  Function gpu_stab_group_stats() Result(result)
    Type(group_stab_stats_t) :: result
    result=counts
  End Function gpu_stab_group_stats

  !> @brief Complete the numerical work before the owner releases the mapping.
  Subroutine gpu_stab_group_finalize()
    Call la_device_sync()
    Call stab_work%free()
  End Subroutine gpu_stab_group_finalize

  Subroutine require_method(method,nw)
    Integer, intent(in) :: method,nw
    Integer :: expected
    expected=merge(LA_BATCH_GROUP,LA_BATCH_HOST,la_batch_available())
    If (nw==1) expected=LA_BATCH_SINGLE
    If (method/=expected) Call Resident_error('unavailable stabilisation operation')
    counts%method=method
  End Subroutine require_method

  Subroutine check_work(n,nw)
    Integer, intent(in) :: n,nw
    If (stab_work%nw/=nw .or. counts%width/=nw) Call Resident_error('wrong QR workspace')
    If (n<1 .or. n>stab_work%m) Call Resident_error('wrong QR dimensions')
  End Subroutine check_work

  Subroutine member_error(reason,pos,nf)
    Character(*), intent(in) :: reason
    Integer, intent(in) :: pos,nf
    Character(96) :: suffix
    Write(suffix,'(a,i0,a,i0)') ', walker=',residence%shape%first_id+(pos-1),' flavour=',nf
    Call Resident_error(reason//trim(suffix))
  End Subroutine member_error

  Subroutine check_transfers(before)
    Integer(int64), intent(in) :: before
    If (before/=Sync_skipped()) Call Resident_error('missing stabilisation transfer')
  End Subroutine check_transfers

  !> @brief Factorise the matrices of one flavour with independent pre-pivots.
  !> @details Input A, temporary T, output A(:,perm)=Q D R in GEQRF storage
  !> with D=abs(diag(R_raw)) separated from R. The caller maps all arrays
  !> contiguously, also for the 2N by 2N system of the time-displaced pass.
  !> The optional effective flavour selects the H2 diagnostic of the CGR.
  Subroutine gpu_qrpp_group(n,nw,first,nf,A,T,tau,perm,D,cgr_fe)
    Integer, intent(in) :: n,nw,first,nf
    Integer, optional, intent(in) :: cgr_fe
    Complex(dp), intent(inout) :: A(n,n,nw),T(n,n,nw),tau(n,nw),D(n,nw)
    Integer, intent(inout) :: perm(n,nw)
    Call check_work(n,nw)
    Call qrpp(n,nw,first,nf,A,T,tau,perm,D,stab_work%norm,stab_work%check,stab_work%sign,cgr_fe)
  End Subroutine gpu_qrpp_group

  Subroutine qrpp(n,nw,first,nf,A,T,tau,perm,D,gs_norm,gs_check,gs_sign,cgr_fe)
    Integer, intent(in) :: n,nw,first,nf
    Integer, optional, intent(in) :: cgr_fe
    Complex(dp), intent(inout) :: A(n,n,nw),T(n,n,nw),tau(n,nw),D(n,nw)
    Integer, intent(inout) :: perm(n,nw),gs_sign(nw)
    Real(dp), intent(inout) :: gs_norm(n,nw),gs_check(4,nw)
    Integer :: w,i,j,method,info(nw),bad
    Integer(int64) :: before
    Real(dp) :: scale,largest,smallest

    Call Dev_resident_active(first,nw)
    If (nf<1 .or. nf>residence%shape%nfl) Call Resident_error('wrong QR flavour')
    If (present(cgr_fe)) Then
       If (cgr_fe<1 .or. cgr_fe>residence%shape%nfe) Call Resident_error('wrong CGR flavour')
    Endif
    Call pivot_order(n,nw,first,nf,A,perm,gs_norm,gs_sign,cgr_fe)
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC:A,T,perm) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             T(i,j,w)=A(i,perm(j,w),w)
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC:A,T) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             A(i,j,w)=T(i,j,w)
          Enddo
       Enddo
    Enddo
    Call la_zgeqrf_batch(n,A,n,int(n,int64)*n,tau,int(n,int64),nw,info,method)
    Call require_method(method,nw)
    Do w=1,nw
       If (info(w)/=0) Call member_error('QR factorisation failed',first+(w-1),nf)
    Enddo

    ! GEQRF reports argument errors only. Check every diagonal and tau
    ! before using any reciprocal or giving a factor to a dependent solve.
    !$omp target teams distribute parallel do private(i,bad,scale,largest,smallest) map(OMP_DEV_ALLOC:A,tau,D) OMP_TARGET_TL
    Do w=1,nw
       largest=0.d0
       smallest=huge(smallest)
       bad=0
       Do i=1,n
          ! Squaring a finite complex diagonal in ABS can overflow or
          ! underflow under fast math. Use the same scaled norm as the pivot.
          scale=gpu_column_norm(1,A(i,i,w))
          D(i,w)=cmplx(scale,0.d0,dp)
          If (is_nonfinite(scale) .or. scale<=0.d0 .or. is_nonfinite(real(tau(i,w))) .or. &
               & is_nonfinite(aimag(tau(i,w)))) bad=bad+1
          largest=max(largest,scale)
          smallest=min(smallest,scale)
       Enddo
       gs_check(1,w)=real(bad,dp)
       gs_check(2,w)=largest
       gs_check(3,w)=smallest
       gs_check(4,w)=0.d0
    Enddo
    before=Sync_skipped()
    Call Sync_to_host_r('resident QR scale checks',4*nw,gs_check)
    Call check_transfers(before)
    Do w=1,nw
       If (gs_check(1,w)>0.d0) Call member_error('invalid QR scale',first+(w-1),nf)
       Call gpu_scale_guard(gs_check(1,w),gs_check(2,w),gs_check(3,w))
    Enddo
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC:A,D) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             If (i<=j) A(i,j,w)=div_re(A(i,j,w),D(i,w))
          Enddo
       Enddo
    Enddo
    counts%qr=counts%qr+1
  End Subroutine qrpp

  Subroutine pivot_order(n,nw,first,nf,A,perm,norm,gs_sign,cgr_fe)
    Integer, intent(in) :: n,nw,first,nf
    Integer, optional, intent(in) :: cgr_fe
    Complex(dp), intent(in) :: A(n,n,nw)
    Integer, intent(inout) :: perm(n,nw),gs_sign(nw)
    Real(dp), intent(inout) :: norm(n,nw)
    Integer :: j,w
    Complex(dp) :: ph
    Integer(int64) :: before

    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC:A,norm) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          norm(j,w)=gpu_column_norm(n,A(1,j,w))
       Enddo
    Enddo
    before=Sync_skipped()
    Call Sync_to_host_r('resident QR column norms',n*nw,norm)
    Call check_transfers(before)
    Do w=1,nw
       Do j=1,n
          If (la_not_finite(norm(j,w))) Then
             If (present(cgr_fe)) Call cgr_overflow(first+(w-1),nf,cgr_fe)
             Call member_error('non-finite QR input',first+(w-1),nf)
          Endif
       Enddo
       Call la_qrpp_order(n,norm(:,w),perm(:,w))
       ph=one
       Call Pivot_phase(ph,perm(:,w),n)
       gs_sign(w)=nint(real(ph))
    Enddo
    Call Sync_to_device_i('resident QR pivot order',n*nw,perm)
    Call Sync_to_device_i('resident QR permutation sign',nw,gs_sign)
    Call check_transfers(before)
  End Subroutine pivot_order

  Subroutine cgr_overflow(position,nf,fe)
    Integer, intent(in) :: position,nf,fe
    Associate(s=>residence%shape)
      Call h2_overflow_stop((position-1)*s%nfe+fe,s%first_id+(position-1),nf)
    End Associate
  End Subroutine cgr_overflow

  !> @brief Apply the Householder factors of every member to its right hand side.
  !> @details Use the compact block reflector Q = I - V S^(-1) V^H.
  !> S is upper triangular with S(i,i)=1/tau(i), S(i,j)=v_i^H v_j for i<j.
  !> This follows by appending each I-tau*v*v^H on the right. A zero tau
  !> has a zero column and a unit diagonal in S. No inverse is formed.
  Subroutine gpu_apply_q_group(side,trans,n,nw,A,tau,B)
    Character, intent(in) :: side,trans
    Integer, intent(in) :: n,nw
    Complex(dp), intent(in) :: A(n,n,nw),tau(n,nw)
    Complex(dp), intent(inout) :: B(n,n,nw)
    Call check_work(n,nw)
    If (index('LR',side)==0 .or. index('NC',trans)==0) Call Resident_error('wrong Q application')
    Call apply_block(side,trans,n,nw,A,tau,B,stab_work%vectors,stab_work%gram,stab_work%work)
    counts%apply_q=counts%apply_q+1
  End Subroutine gpu_apply_q_group

  ! The first n*n*nw elements also serve the smaller order when tau is on.
  Subroutine apply_block(side,trans,n,nw,A,tau,B,V,S,Y)
    Character, intent(in) :: side,trans
    Integer, intent(in) :: n,nw
    Complex(dp), intent(in) :: A(n,n,nw),tau(n,nw)
    Complex(dp), intent(inout) :: B(n,n,nw),V(n,n,nw),S(n,n,nw),Y(n,n,nw)
    Integer :: i,j,w

    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC:A,tau,V) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             V(i,j,w)=zero
             If (tau(j,w)/=zero) Then
                If (i==j) V(i,j,w)=one
                If (i>j) V(i,j,w)=A(i,j,w)
             Endif
          Enddo
       Enddo
    Enddo
    Call product_group('C','N',n,nw,V,V,S)
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC:tau,S) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          S(j,j,w)=one
          If (tau(j,w)/=zero) S(j,j,w)=one/tau(j,w)
       Enddo
    Enddo
    If (side=='L') Then
       Call product_group('C','N',n,nw,V,B,Y)
       Call solve_group(side,trans,n,nw,S,Y)
       Call product_group('N','N',n,nw,V,Y,B,subtract=.true.)
    Else
       Call product_group('N','N',n,nw,B,V,Y)
       Call solve_group(side,trans,n,nw,S,Y)
       Call product_group('N','C',n,nw,Y,V,B,subtract=.true.)
    Endif
  End Subroutine apply_block

  Subroutine product_group(ta,tb,n,nw,A,B,C,subtract,ga,gb,gc)
    Character, intent(in) :: ta,tb
    Integer, intent(in) :: n,nw
    Complex(dp), intent(in) :: A(:,:,:),B(:,:,:)
    Complex(dp), intent(inout) :: C(:,:,:)
    Logical, optional, intent(in) :: subtract
    Integer, optional, intent(in) :: ga,gb,gc
    Integer :: method
    Integer(int64) :: pitch,sa,sb,sc
    Complex(dp) :: alpha,beta

    pitch=int(n,int64)*n
    sa=pitch
    sb=pitch
    sc=pitch
    If (present(ga)) sa=ga*pitch
    If (present(gb)) sb=gb*pitch
    If (present(gc)) sc=gc*pitch
    alpha=one
    beta=zero
    If (present(subtract)) Then
       If (subtract) Then
          alpha=-one
          beta=one
       Endif
    Endif
    Call la_zgemm_batch(ta,tb,n,n,n,alpha,A,n,sa,B,n,sb,beta,C,n,sc,nw,method)
    Call require_method(method,nw)
    counts%gemm=counts%gemm+1
  End Subroutine product_group

  Subroutine solve_group(side,trans,n,nw,A,B)
    Character, intent(in) :: side,trans
    Integer, intent(in) :: n,nw
    Complex(dp), intent(in) :: A(:,:,:)
    Complex(dp), intent(inout) :: B(:,:,:)
    Integer :: method
    Integer(int64) :: pitch
    pitch=int(n,int64)*n
    Call la_ztrsm_batch(side,trans,n,A,n,pitch,B,n,pitch,nw,method)
    Call require_method(method,nw)
    counts%trsm=counts%trsm+1
  End Subroutine solve_group

  !> @brief Stage the initial left storage and both working factors of one owner.
  !> @details Walker_init_stack has tracked det(U) for every slot. Publish
  !> these arrays with the fields and G in the single Dev_resident_publish.
  Subroutine gpu_stab_group_pack(walker,position)
    Type(qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: position
    Integer :: fe,nf,e,k,stat
    Character(192) :: reason

    Call check_work(Ndim,residence%shape%width)
    Call check_owner(walker,position,.true.)
    If (allocated(walker%device%w_det_ok) .or. allocated(walker%device%st_det_ok)) &
         & Call Resident_error('repeated stabilisation setup')
    If (.not.allocated(walker%udvl) .or. .not.allocated(walker%udvr) .or. .not.allocated(walker%udvst)) &
         & Call Resident_error('missing initial storage')
    If (size(walker%udvl)/=N_FL_eff .or. size(walker%udvr)/=N_FL_eff .or. &
         & any(shape(walker%udvst)/=[walker%NSTM,N_FL_eff])) Call Resident_error('wrong initial storage')
    If (walker%Stab_nt(0)/=0 .or. walker%Stab_nt(walker%NSTM)/=Ltrot .or. &
         & any(walker%Stab_nt(1:)<=walker%Stab_nt(:walker%NSTM-1))) Call Resident_error('invalid stack intervals')
    Allocate(walker%device%w_det_ok(2,N_FL_eff),walker%device%st_det_ok(walker%NSTM,N_FL_eff),stat=stat,errmsg=reason)
    If (stat/=0) Call Resident_error('determinant allocation failed '//trim(reason))
    Do fe=1,N_FL_eff
       nf=Calc_Fl_map(fe)
       e=(position-1)*N_FL_eff+fe
       Call stage(walker%udvl(fe),'l',udw_U(:,:,left,e),udw_V(:,:,left,e),udw_D(:,left,e),udw_det(left,e))
       Call stage(walker%udvr(fe),'r',udw_U(:,:,right,e),udw_V(:,:,right,e),udw_D(:,right,e),udw_det(right,e))
       Do k=1,walker%NSTM
          Call stage(walker%udvst(k,fe),'l',udv_U(:,:,k,e),udv_V(:,:,k,e),udv_D(:,k,e),udv_det(k,e))
       Enddo
    Enddo
    walker%device%w_det_ok=.true.
    walker%device%st_det_ok=.true.
    walker%device%stack_on_device=.true.

  Contains
    Subroutine stage(state,side,U,V,D,det)
      Class(UDV_State), intent(in) :: state
      Character, intent(in) :: side
      Complex(dp), intent(out) :: U(:,:),V(:,:),D(:),det
      Integer :: i
      If (.not.state%det_ok .or. state%side/=side .or. state%ndim/=Ndim .or. state%n_part/=Ndim .or. &
           & .not.allocated(state%U) .or. .not.allocated(state%V)) Call member_error('invalid initial UDV',position,nf)
      If (any(shape(state%U)/=[Ndim,Ndim]) .or. any(shape(state%V)/=[Ndim,Ndim])) &
           & Call member_error('invalid initial UDV',position,nf)
      If (.not.Control_All_Finite_Mat(state%U,Ndim) .or. .not.Control_All_Finite_Mat(state%V,Ndim)) &
           & Call member_error('invalid initial UDV',position,nf)
      det=state%det_U
      Call Control_Check_Phase(det)
      Do i=1,Ndim
         Call state%getscale(D(i),i)
         If (.not.Control_Is_Finite(real(D(i))) .or. .not.Control_Is_Finite(aimag(D(i))) .or. &
              & real(D(i))<=0.d0 .or. aimag(D(i))/=0.d0) &
              & Call member_error('invalid initial scale',position,nf)
      Enddo
      U=state%U
      V=state%V
    End Subroutine stage
  End Subroutine gpu_stab_group_pack

  Subroutine check_owner(walker,position,staging)
    Type(qmc_walker_t), intent(in) :: walker
    Integer, intent(in) :: position
    Logical, intent(in) :: staging
    Associate(s=>residence%shape)
      If (Projector .or. s%n/=Ndim .or. s%nfl/=N_FL .or. s%nfe/=N_FL_eff .or. s%ltrot/=Ltrot .or. &
           & s%nstm/=walker%NSTM .or. .not.allocated(walker%Stab_nt)) Call Resident_error('wrong stabilisation layout')
      If (position<1 .or. position>s%owners) Call Resident_error('invalid range')
      If (walker%logical_id/=s%first_id+(position-1) .or. walker%parameter_group/=s%parameter_group) &
           & Call Resident_error('wrong stabilisation owner')
      Call Dev_resident_member(walker%device%range,position,staging)
      If (lbound(walker%Stab_nt,1)/=0 .or. ubound(walker%Stab_nt,1)/=s%nstm) Call Resident_error('wrong stack layout')
    End Associate
  End Subroutine check_owner

  Subroutine check_group(group,first)
    Type(qmc_walker_t), intent(in) :: group(:)
    Integer, intent(in) :: first
    Integer :: w

    Call Dev_resident_active(first,size(group))
    Call check_work(Ndim,size(group))
    Do w=1,size(group)
       Call check_owner(group(w),first+(w-1),.false.)
       If (.not.group(w)%device%stack_on_device .or. group(w)%device%host_sweep) &
            & Call Resident_error('inactive stabilisation storage')
    Enddo
  End Subroutine check_group

  Subroutine require_storage(group,first,nst)
    Type(qmc_walker_t), intent(in) :: group(:)
    Integer, intent(in) :: first,nst
    Integer :: w,fe
    Do w=1,size(group)
       Do fe=1,N_FL_eff
          If (.not.group(w)%device%st_det_ok(nst,fe)) Call member_error('untracked stack entry',first+(w-1),Calc_Fl_map(fe))
       Enddo
    Enddo
  End Subroutine require_storage

  !> @brief The slot procedure (stab_apply_if) for a resident group: every operation acts on all walkers at once.
  !> @details The order comes from the caller (Stab_step_ops, Stab_begin_ops). This routine only refuses an operation
  !> that does not fit to the state of the stack: stack_front is the interval end the last advance has reached.
  Subroutine gpu_stab_group_apply(group,ops,chk)
    Type(walker_group_t), intent(inout) :: group
    Type(stab_op_t), intent(in) :: ops(:)
    Type(g_check_t), intent(inout) :: chk(:,:)
    Integer :: first,k,slot

    first=1+(group%walkers(1)%logical_id-residence%shape%first_id)
    Call check_group(group%walkers,first)
    If (any(group%walkers%device%tau_active)) Call Resident_error('stabilisation during a tau pass')
    Do k=1,size(ops)
       slot=merge(right,left,ops(k)%side=='r')
       Select Case(ops(k)%what)
       Case(STAB_RESET)
          If (any(group%walkers%device%stack_front/=merge(0,group%walkers(1)%NSTM,slot==right))) &
               & Call Resident_error('wrong stack boundary')
          Call reset_group(group%walkers,first,slot)
       Case(STAB_RESET_STORED)
          Call reset_group(group%walkers,first,left,storage=.true.)
       Case(STAB_ADVANCE)
          Call advance_op(group%walkers,first,slot,ops(k)%from,ops(k)%to)
       Case(STAB_STORE)
          If (any(group%walkers%device%stack_front/=ops(k)%to)) Call Resident_error('wrong stabilisation interval')
          Call require_storage(group%walkers,first,ops(k)%to)
          Call exchange_group(group%walkers,first,slot,ops(k)%to)
       Case(STAB_GREEN)
          If (any(group%walkers%device%stack_front/=ops(k)%to)) Call Resident_error('wrong stabilisation interval')
          Call green_op(group%walkers,first,ops(k)%nvar,chk)
       Case Default
          Call Resident_error('unknown stabilisation operation')
       End Select
    Enddo
  End Subroutine gpu_stab_group_apply

  ! From one interval end to its neighbour. The direction is open at both ends of the stack only.
  Subroutine advance_op(group,first,slot,from,to)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first,slot,from,to
    Integer :: dir,nstm
    nstm=group(1)%NSTM
    dir=to-from
    If (dir/=merge(1,-1,slot==right) .or. min(from,to)<0 .or. max(from,to)>nstm) Call Resident_error('wrong sweep direction')
    If (any(group%device%stack_front/=from) .or. any(group%device%stack_direction/=merge(0,dir,from==0.or.from==nstm))) &
         & Call Resident_error('wrong stabilisation interval')
    Call advance_group(group,first,slot,max(from,to),group(1)%Stab_nt(min(from,to)),group(1)%Stab_nt(max(from,to)))
    group%device%stack_front=to
    group%device%stack_direction=merge(0,dir,to==0.or.to==nstm)
  End Subroutine advance_op

  ! G of every computed flavour from both working factors.
  Subroutine green_op(group,first,nvar,chk)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first,nvar
    Type(g_check_t), intent(inout) :: chk(:,:)
    Integer :: fe,nf,w
    Do fe=1,N_FL_eff
       nf=Calc_Fl_map(fe)
       Do w=1,size(group)
          If (.not.all(group(w)%device%w_det_ok(:,fe))) Call member_error('untracked U in CGR',first+(w-1),nf)
       Enddo
       Call cgr_group(Ndim,size(group),first,nf,fe,nvar)
       Associate(ph=>stab_work%result,c=>stab_work%check)
         Do w=1,size(group)
            If (.not.Control_Is_Finite(real(ph(w))) .or. .not.Control_Is_Finite(aimag(ph(w)))) &
                 & Call cgr_overflow(first+(w-1),nf,fe)
            Call Control_Check_Phase(ph(w))
            group(w)%Phase_array(nf)=ph(w)
            chk(nf,w)=g_check_t(c(1,w),c(2,w),nint(c(3,w)),nint(c(4,w)))
         Enddo
       End Associate
    Enddo
    counts%steps=counts%steps+1
  End Subroutine green_op

  !> @brief Open or close a complete tau pass by restoring the right identity.
  !> @details The left storage is read only throughout this pass.
  Subroutine gpu_stab_group_tau_reset(group,first)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first
    Logical :: closing
    Call check_group(group,first)
    If (.not.residence%shape%with_tau) Call Resident_error('tau workspace absent')
    If (any(group%device%stack_direction/=0) .or. any(group%device%stack_front/=0)) &
         & Call Resident_error('incomplete sweep before tau')
    closing=group(1)%device%tau_active
    If (any(group%device%tau_active.neqv.closing) .or. &
         & any(group%device%tau_interval/=merge(group(1)%NSTM,0,closing))) Call Resident_error('incomplete tau pass')
    Call reset_group(group,first,right)
    group%device%tau_active=.not.closing
    group%device%tau_interval=0
  End Subroutine gpu_stab_group_tau_reset

  !> @brief Build the next set of right UDV factors for the tau solve.
  !> @details Validate both ends of the interval and the matching left factors.
  Subroutine gpu_stab_group_tau_wrap(group,first,ntau,ntau1)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first,ntau,ntau1
    Integer :: k
    Call check_group(group,first)
    k=group(1)%device%tau_interval
    If (.not.all(group%device%tau_active) .or. any(group%device%tau_interval/=k) .or. &
         & k<0 .or. k>=group(1)%NSTM) Call Resident_error('wrong tau interval')
    If (ntau/=group(1)%Stab_nt(k) .or. ntau1/=group(1)%Stab_nt(k+1)) Call Resident_error('wrong tau interval')
    Call require_storage(group,first,k+1)
    Call advance_group(group,first,right,k+1,ntau,ntau1)
    group%device%tau_interval=k+1
    counts%tau_wrap=counts%tau_wrap+1
  End Subroutine gpu_stab_group_tau_wrap

  Subroutine reset_group(group,first,slot,storage)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first,slot
    Logical, optional, intent(in) :: storage
    Integer :: n,nst,e0,e1,e,i,j,w
    Complex(dp) :: x
    Logical :: top

    n=Ndim
    nst=group(1)%NSTM
    top=.false.
    If (present(storage)) top=storage
    e0=1+(first-1)*N_FL_eff
    e1=(first-1+size(group))*N_FL_eff
    !$omp target teams distribute parallel do collapse(3) private(x) OMP_TARGET_TL
    Do e=e0,e1
       Do j=1,n
          Do i=1,n
             ! Keep complex selections explicit here and in decompose_group.
             ! Some offload compilers omit the kernel for complex MERGE.
             If (i==j) Then
                x=one
             Else
                x=zero
             Endif
             If (top) Then
                udv_U(i,j,nst,e)=x
                udv_V(i,j,nst,e)=x
                If (i==1) udv_D(j,nst,e)=one
                If (i==1 .and. j==1) udv_det(nst,e)=one
             Else
                udw_U(i,j,slot,e)=x
                udw_V(i,j,slot,e)=x
                If (i==1) udw_D(j,slot,e)=one
                If (i==1 .and. j==1) udw_det(slot,e)=one
             Endif
          Enddo
       Enddo
    Enddo
    Do w=1,size(group)
       If (top) Then
          group(w)%device%st_det_ok(nst,:)=.true.
       Else
          group(w)%device%w_det_ok(slot,:)=.true.
       Endif
    Enddo
  End Subroutine reset_group

  Subroutine exchange_group(group,first,slot,nst)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first,slot,nst
    Integer :: n,e0,e1,e,i,j,other,w

    n=Ndim
    e0=1+(first-1)*N_FL_eff
    e1=(first-1+size(group))*N_FL_eff
    other=3-slot
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL
    Do e=e0,e1
       Do j=1,n
          Do i=1,n
             udw_U(i,j,other,e)=udv_U(i,j,nst,e)
             udw_V(i,j,other,e)=udv_V(i,j,nst,e)
             udv_U(i,j,nst,e)=udw_U(i,j,slot,e)
             udv_V(i,j,nst,e)=udw_V(i,j,slot,e)
             If (i==1) Then
                udw_D(j,other,e)=udv_D(j,nst,e)
                udv_D(j,nst,e)=udw_D(j,slot,e)
                If (j==1) Then
                   udw_det(other,e)=udv_det(nst,e)
                   udv_det(nst,e)=udw_det(slot,e)
                Endif
             Endif
          Enddo
       Enddo
    Enddo
    Do w=1,size(group)
       Associate(d=>group(w)%device)
         d%w_det_ok(other,:)=d%st_det_ok(nst,:)
         d%st_det_ok(nst,:)=d%w_det_ok(slot,:)
       End Associate
    Enddo
    counts%exchange=counts%exchange+1
  End Subroutine exchange_group

  Subroutine advance_group(group,first,slot,k,t0,t1)
    Type(qmc_walker_t), intent(inout) :: group(:)
    Integer, intent(in) :: first,slot,k,t0,t1
    Integer :: fe,nf,nw,gap,e0,w

    gap=2*N_FL_eff
    nw=size(group)
    Do w=1,nw
       If (group(w)%Stab_nt(k-1)/=t0 .or. group(w)%Stab_nt(k)/=t1) Call Resident_error('inconsistent stack intervals')
    Enddo
    Do fe=1,N_FL_eff
       nf=Calc_Fl_map(fe)
       e0=(first-1)*N_FL_eff+fe
       Do w=1,nw
          If (.not.group(w)%device%w_det_ok(slot,fe)) Call member_error('untracked working factor',first+(w-1),nf)
          group(w)%device%w_det_ok(slot,fe)=.false.
       Enddo
       If (slot==right) Then
          Call gpu_wrapur_group(udw_U(1,1,slot,e0),Ndim,gap,nw,nf,first,t0,t1)
       Else
          Call gpu_wrapul_group(udw_U(1,1,slot,e0),Ndim,gap,nw,nf,first,t0,t1)
       Endif
       Associate(k=>stab_work)
         Call decompose_group(Ndim,nw,first,nf,e0,slot,gap,udw_V(1,1,slot,e0), &
              & k%a,k%b,k%c,k%work,k%tau,k%d,k%phase,k%perm,k%sign)
       End Associate
       Do w=1,nw
          group(w)%device%w_det_ok(slot,fe)=.true.
       Enddo
    Enddo
  End Subroutine advance_group

  ! As in dev_decompose, front-load the scales, apply the pre-pivot to
  ! the corresponding side of V, then move the R phase to column one of Q.
  Subroutine decompose_group(n,nw,first,nf,e0,slot,gap,V,gs_a,gs_b,gs_c,gs_work,gs_tau,gs_d,gs_phase,gs_perm,gs_sign)
    Integer, intent(in) :: n,nw,first,nf,e0,slot,gap
    Complex(dp), intent(inout) :: V(n,n,1+(nw-1)*gap)
    Complex(dp), intent(inout) :: gs_a(n,n,nw),gs_b(n,n,nw),gs_c(n,n,nw),gs_work(n,n,nw)
    Complex(dp), intent(inout) :: gs_tau(n,nw),gs_d(n,nw),gs_phase(8,nw)
    Integer, intent(inout) :: gs_perm(n,nw),gs_sign(nw)
    Integer :: w,i,j,e,ne,k,failed
    Logical :: individual_q

    ne=gap/2
    !$omp target teams distribute parallel do collapse(3) private(e) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             e=e0+(w-1)*ne
             gs_a(i,j,w)=udw_U(i,j,slot,e)*udw_D(j,slot,e)
          Enddo
       Enddo
    Enddo
    Call gpu_qrpp_group(n,nw,first,nf,gs_a,gs_b,gs_tau,gs_perm,gs_d)
    !$omp target teams distribute parallel do OMP_TARGET_TL
    Do w=1,nw
       Call gpu_qr_phase(n,gs_a(1,1,w),n,gs_sign(w),slot==left,gs_phase(1,w),gs_tau(1,w))
       udw_det(slot,e0+(w-1)*ne)=gs_phase(6,w)
    Enddo
    !$omp target teams distribute parallel do collapse(3) private(k) map(OMP_DEV_ALLOC:V) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             k=1+(w-1)*gap
             If (slot==right) Then
                gs_b(i,j,w)=V(gs_perm(i,w),j,k)
             Else
                gs_b(i,j,w)=V(i,gs_perm(j,w),k)
             Endif
             If (i<=j) Then
                gs_c(i,j,w)=gs_a(i,j,w)
             Else
                gs_c(i,j,w)=zero
             Endif
             If (i==1) Then
                gs_c(i,j,w)=gs_c(i,j,w)*gs_phase(2,w)
                udw_D(j,slot,e0+(w-1)*ne)=gs_d(j,w)
             Endif
          Enddo
       Enddo
    Enddo
    If (slot==right) Then
       Call product_group('N','N',n,nw,gs_c,gs_b,V,gc=gap)
    Else
       Call product_group('N','C',n,nw,gs_b,gs_c,V,gc=gap)
    Endif
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             If (i==j) Then
                gs_c(i,j,w)=one
             Else
                gs_c(i,j,w)=zero
             Endif
          Enddo
       Enddo
    Enddo
    ! A small change in U can be amplified over a full stabilisation interval.
    ! Use the width-one device operation where requested, with no host copies.
    Call la_decompose_q_members(n,nw,gs_a,gs_tau,gs_c,gs_work,individual_q,failed)
    If (failed/=0) Call member_error('device UNMQR failed',first+(failed-1),nf)
    If (individual_q) Then
       counts%member_q=counts%member_q+nw
    Else
       Call gpu_apply_q_group('L','N',n,nw,gs_a,gs_tau,gs_c)
    Endif
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             If (j==1) gs_c(i,j,w)=gs_c(i,j,w)*gs_phase(1,w)
             udw_U(i,j,slot,e0+(w-1)*ne)=gs_c(i,j,w)
          Enddo
       Enddo
    Enddo
    counts%decompose=counts%decompose+1
  End Subroutine decompose_group

  ! Use the two solve orientations of dev_cgr. Only the working factors
  ! have gaps between walkers, all intermediates use consecutive matrices.
  Subroutine cgr_group(n,nw,first,nf,fe,nvar)
    Integer, intent(in) :: n,nw,first,nf,fe,nvar
    Integer :: e0,gap
    e0=(first-1)*N_FL_eff+fe
    gap=2*N_FL_eff
    Associate(k=>stab_work)
      Call solve_cgr(n,nw,first,nf,nvar,e0,gap,udw_U(1,1,left,e0),udw_U(1,1,right,e0), &
           & udw_V(1,1,left,e0),udw_V(1,1,right,e0),k%a,k%b,k%c,k%tau,k%d,k%phase,k%result,k%check,k%perm,k%sign)
      Call finish_cgr(n,nw,first,nf,k%a,k%b,k%c,k%result,k%check)
    End Associate
    counts%cgr=counts%cgr+1
  End Subroutine cgr_group

  Subroutine solve_cgr(n,nw,first,nf,nvar,e0,gap,UL,UR,VL,VR,gs_a,gs_b,gs_c,gs_tau,gs_d,gs_phase,gs_result,gs_check, &
       & gs_perm,gs_sign)
    Integer, intent(in) :: n,nw,first,nf,nvar,e0,gap
    Complex(dp), intent(in) :: UL(n,n,1+(nw-1)*gap),UR(n,n,1+(nw-1)*gap),VL(n,n,1+(nw-1)*gap),VR(n,n,1+(nw-1)*gap)
    Complex(dp), intent(inout) :: gs_a(n,n,nw),gs_b(n,n,nw),gs_c(n,n,nw),gs_tau(n,nw),gs_d(n,nw),gs_phase(8,nw),gs_result(nw)
    Real(dp), intent(inout) :: gs_check(4,nw)
    Integer, intent(inout) :: gs_perm(n,nw),gs_sign(nw)
    Integer :: w,i,j,e,ne
    Complex(dp) :: x

    ! T = D_R V_R V_L D_L + U_R^H U_L. Keep U_R^H U_L until the
    ! optional LU comparison, which checks the phase before the QR.
    ne=gap/2
    Call product_group('C','N',n,nw,UR,UL,gs_b,ga=gap,gb=gap)
    Call product_group('N','N',n,nw,VR,VL,gs_c,ga=gap,gb=gap)
    !$omp target teams distribute parallel do collapse(3) private(e,x) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             e=e0+(w-1)*ne
             x=gpu_tpup_entry(udw_D(i,right,e),gs_c(i,j,w),udw_D(j,left,e),gs_b(i,j,w))
             If (nvar==1) Then
                gs_a(i,j,w)=x
             Else
                gs_a(j,i,w)=conjg(x)
             Endif
             If (i==1 .and. j==1) gs_result(w)=gpu_tracked_phase(udw_det(1,e))
          Enddo
       Enddo
    Enddo
    If (use_lu) Call lu_group(n,nw,first,nf,gs_b,gs_phase,gs_result,gs_check,gs_perm)
    Call gpu_qrpp_group(n,nw,first,nf,gs_a,gs_c,gs_tau,gs_perm,gs_d,cgr_fe=e0-(first-1)*ne)
    !$omp target teams distribute parallel do private(x) OMP_TARGET_TL
    Do w=1,nw
       x=gs_result(w)
       gs_result(w)=gpu_cgr_factor_phase(n,gs_a(1,1,w),n,gs_tau(1,w),nvar,gs_sign(w),x)
    Enddo

    ! G = U_L T^(-1) U_R^H. For nvar=1 factor T and solve from
    ! the left. Otherwise factor T^H and solve from the right.
    !$omp target teams distribute parallel do collapse(3) private(e) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             e=e0+(w-1)*ne
             If (nvar==1) Then
                gs_b(i,j,w)=conjg(udw_U(j,i,right,e))
             Else
                gs_b(i,j,w)=udw_U(i,j,left,e)
             Endif
          Enddo
       Enddo
    Enddo
    Call gpu_apply_q_group(merge('L','R',nvar==1),merge('C','N',nvar==1),n,nw,gs_a,gs_tau,gs_b)
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             If (nvar==1) Then
                gs_b(i,j,w)=gs_b(i,j,w)/gs_d(i,w)
             Else
                gs_b(i,j,w)=gs_b(i,j,w)*(1.d0/real(gs_d(j,w)))
             Endif
          Enddo
       Enddo
    Enddo
    Call solve_group(merge('L','R',nvar==1),merge('N','C',nvar==1),n,nw,gs_a,gs_b)
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             If (nvar==1) Then
                gs_c(gs_perm(i,w),j,w)=gs_b(i,j,w)
             Else
                gs_c(i,gs_perm(j,w),w)=gs_b(i,j,w)
             Endif
          Enddo
       Enddo
    Enddo
    If (nvar==1) Then
       Call product_group('N','N',n,nw,UL,gs_c,gs_a,ga=gap)
    Else
       Call product_group('N','C',n,nw,gs_c,UR,gs_a,gb=gap)
    Endif
  End Subroutine solve_cgr

  ! cgr_phase=lu selects the same safe product as the scalar variant.
  ! With cgr_phase_check the selected phase is an independent control.
  Subroutine lu_group(n,nw,first,nf,gs_b,gs_phase,gs_result,gs_check,gs_perm)
    Integer, intent(in) :: n,nw,first,nf
    Complex(dp), intent(inout) :: gs_b(n,n,nw),gs_phase(8,nw),gs_result(nw)
    Real(dp), intent(inout) :: gs_check(4,nw)
    Integer, intent(inout) :: gs_perm(n,nw)
    Integer :: w,method,info(nw)
    Complex(dp) :: raw,unit,ph
    Real(dp) :: diff
    Integer(int64) :: before

    Call la_zgetrf_batch(n,gs_b,n,int(n,int64)*n,gs_perm,nw,info,method)
    Call require_method(method,nw)
    Do w=1,nw
       If (info(w)/=0) Call member_error('LU factorisation failed',first+(w-1),nf)
    Enddo
    !$omp target teams distribute parallel do OMP_TARGET_TL
    Do w=1,nw
       Call gpu_lu_products(n,gs_b(1,1,w),n,gs_perm(1,w),gs_phase(1,w))
       gs_check(1,w)=real(gs_phase(5,w))
       gs_check(2,w)=aimag(gs_phase(5,w))
       gs_check(3,w)=real(gs_phase(4,w))
       gs_check(4,w)=aimag(gs_phase(4,w))
    Enddo
    before=Sync_skipped()
    Call Sync_to_host_r('resident LU products',4*nw,gs_check)
    If (compare_phase) Call Sync_to_host('resident tracked phases',nw,gs_result)
    Call check_transfers(before)
    Do w=1,nw
       raw=cmplx(gs_check(1,w),gs_check(2,w),dp)
       unit=cmplx(gs_check(3,w),gs_check(4,w),dp)
       ph=conjg(gpu_lu_phase_select(raw,unit))
       ph=ph/abs(ph)
       Call Control_Check_Phase(ph)
       If (compare_phase) Then
          diff=abs(ph-gs_result(w))
          If (.not.Control_Is_Finite(diff) .or. diff>PH_ABORT) &
               & Call member_error('tracked phase differs from LU',first+(w-1),nf)
          counts%phase_checks=counts%phase_checks+1
          counts%phase_max=max(counts%phase_max,diff)
       Else
          gs_result(w)=ph
       Endif
    Enddo
    If (.not.compare_phase) Call Sync_to_device('resident LU phases',nw,gs_result)
    Call check_transfers(before)
    counts%lu=counts%lu+1
  End Subroutine lu_group

  ! Compare before replacing the wrapped G. Use the same column order as
  ! the scalar precision check and return four numbers per owner.
  Subroutine finish_cgr(n,nw,first,nf,gs_a,gs_b,gs_c,gs_result,gs_check)
    Integer, intent(in) :: n,nw,first,nf
    Complex(dp), intent(inout) :: gs_a(n,n,nw),gs_b(n,n,nw),gs_c(n,n,nw),gs_result(nw)
    Real(dp), intent(inout) :: gs_check(4,nw)
    Integer :: w,i,j,p,nfl,na,nb
    Real(dp) :: xmax,xsum
    Integer(int64) :: before

    nfl=N_FL
    !$omp target teams distribute parallel do collapse(2) private(p,xmax,xsum,na,nb) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          p=((first-1)+(w-1))*nfl+nf
          xmax=0.d0
          na=0
          nb=0
          Call gpu_column_deviation(n,gs_a(1,j,w),G_d(1,j,p),xmax,xsum,na,nb)
          gs_b(1,j,w)=cmplx(xmax,xsum,dp)
          gs_c(1,j,w)=cmplx(na,nb,dp)
       Enddo
    Enddo
    !$omp target teams distribute parallel do private(j,xmax,xsum,na,nb) OMP_TARGET_TL
    Do w=1,nw
       xmax=0.d0
       xsum=0.d0
       na=0
       nb=0
       Do j=1,n
          xmax=max(xmax,real(gs_b(1,j,w)))
          xsum=xsum+aimag(gs_b(1,j,w))
          na=na+nint(real(gs_c(1,j,w)))
          nb=nb+nint(aimag(gs_c(1,j,w)))
       Enddo
       gs_check(1,w)=xmax
       gs_check(2,w)=xsum
       gs_check(3,w)=real(na,dp)
       gs_check(4,w)=real(nb,dp)
    Enddo
    !$omp target teams distribute parallel do collapse(3) OMP_TARGET_TL
    Do w=1,nw
       Do j=1,n
          Do i=1,n
             G_d(i,j,((first-1)+(w-1))*nfl+nf)=gs_a(i,j,w)
          Enddo
       Enddo
    Enddo
    Call la_device_sync()
    before=Sync_skipped()
    Call Sync_to_host('resident CGR phases',nw,gs_result)
    Call Sync_to_host_r('resident precision',4*nw,gs_check)
    Call check_transfers(before)
  End Subroutine finish_cgr
End Module gpu_stab_group_mod
