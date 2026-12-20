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
  Use accel_config_mod, only: Accel_get_log
  Use accel_coverage_mod, only: Coverage_add, COV_ASSISTED
  Use resident_layout_mod, only: resident_shape_t, Resident_add, Resident_error
  Use device_memory_mod, only: residence, gs_norm, gs_sign, gs_check, gs_vectors, gs_gram, gs_work, &
       & Sync_to_device_i, Sync_to_host_r, Sync_skipped
  Use linalg_mod, only: la_qrpp_order, la_not_finite, la_zgeqrf_batch, la_zgemm_batch, la_ztrsm_batch, &
       & la_device_sync, la_batch_workspace, la_batch_available, LA_BATCH_GROUP, LA_BATCH_HOST, LA_BATCH_SINGLE
  Use QDRP_mod, only: Pivot_phase
  Use UDV_State_mod, only: UDV_LAYOUT
  Use gpu_stab_mod, only: gpu_column_norm, is_nonfinite, div_re, gpu_scale_guard
  Implicit none
  Private
  Public :: gpu_stab_group_plan, gpu_stab_group_setup, gpu_stab_group_finalize, gpu_stab_group_stats
  Public :: gpu_qrpp_group, gpu_apply_q_group

  Integer, parameter :: dp=kind(0.d0)
  Complex(dp), parameter :: one=(1.d0,0.d0), zero=(0.d0,0.d0)

  !> @brief Completed group operations per process, including calls by tau.
  !> @details Method distinguishes individual calls, host loops and device batches.
  Type, public :: group_stab_stats_t
     Integer :: width=0, method=0
     Integer(int64) :: qr=0, apply_q=0, gemm=0, trsm=0
  End type
  Type(group_stab_stats_t) :: counts

Contains
  !> @brief Reserve the work of the chosen Householder variant before any mapping.
  !> @details The same backend address lists serve all slots. Resident_plan
  !> checks the individual matrix extents, their products and the byte total.
  Subroutine gpu_stab_group_plan(s)
    Type(resident_shape_t), intent(inout) :: s
    If (UDV_LAYOUT/='default') Call Resident_error('grouped stabilisation requires default storage')
    If (s%with_stab) Call Resident_error('repeated stabilisation reservation')
    If (Accel_get_log('gpu_stab_bgs') .or. Accel_get_log('gpu_stab_bgs_cgr')) &
         & Call Resident_error('grouped stabilisation requires Householder QR')
    If (.not.la_batch_available() .and. Accel_backend()/='host') Call Resident_error('grouped QR unavailable')
    s%with_stab=.true.
    Call Resident_add(s%backend_bytes,la_batch_workspace(s%width))
    Call Coverage_add('stab_scheme','resident Householder QR',COV_ASSISTED, &
         & 'host stable sort of column norms, permutation sign and checks of each matrix')
  End Subroutine gpu_stab_group_plan

  !> @brief Open the shared work arrays for a newly mapped group.
  !> @details All persistent state belongs to the individual owners.
  Subroutine gpu_stab_group_setup()
    If (.not.residence%shape%with_stab .or. .not.allocated(gs_norm)) Call Resident_error('unreserved QR workspace')
    counts=group_stab_stats_t()
    counts%width=residence%shape%width
  End Subroutine gpu_stab_group_setup

  !> @brief Return execution evidence for the stabilisation slot.
  !> @details The counters advance only after a checked numerical call.
  Function gpu_stab_group_stats() Result(result)
    Type(group_stab_stats_t) :: result
    result=counts
  End Function gpu_stab_group_stats

  !> @brief Complete the numerical work before the owner releases the mapping.
  !> @details Dev_resident_unmap checks each range and frees the work arrays.
  Subroutine gpu_stab_group_finalize()
    Call la_device_sync()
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
    If (.not.allocated(gs_norm) .or. counts%width/=nw) Call Resident_error('wrong QR workspace')
    If (nw/=size(gs_norm,2) .or. n<1 .or. n>size(gs_norm,1)) Call Resident_error('wrong QR dimensions')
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
  Subroutine gpu_qrpp_group(n,nw,first,nf,A,T,tau,perm,D)
    Integer, intent(in) :: n,nw,first,nf
    Complex(dp), intent(inout) :: A(n,n,nw),T(n,n,nw),tau(n,nw),D(n,nw)
    Integer, intent(inout) :: perm(n,nw)
    Integer :: w,i,j,method,info(nw),bad
    Integer(int64) :: before
    Real(dp) :: scale,largest,smallest

    Call check_work(n,nw)
    If (first<1 .or. first>residence%shape%owners-nw+1) Call Resident_error('wrong QR group')
    If (nf<1 .or. nf>residence%shape%nfl) Call Resident_error('wrong QR flavour')
    Call pivot_order(n,nw,first,nf,A,perm,gs_norm)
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
          scale=abs(A(i,i,w))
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
  End Subroutine gpu_qrpp_group

  Subroutine pivot_order(n,nw,first,nf,A,perm,norm)
    Integer, intent(in) :: n,nw,first,nf
    Complex(dp), intent(in) :: A(n,n,nw)
    Integer, intent(inout) :: perm(n,nw)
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
          If (la_not_finite(norm(j,w))) Call member_error('non-finite QR input',first+(w-1),nf)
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
    Call apply_block(side,trans,n,nw,A,tau,B,gs_vectors,gs_gram,gs_work)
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
End Module gpu_stab_group_mod
