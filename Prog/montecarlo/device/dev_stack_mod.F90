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

!--------------------------------------------------------------------
!> @author
!> ALF-project
!> @brief
!> The UDV stack of a walker group on the device and the Green functions it gives.
!> @details
!> B_R = U_R D_R V_R and B_L = V_L D_L U_L^H, scales as logarithms. A step propagates U through the slices, orders the columns
!> by their scaled norm and does one Householder QR of the unscaled columns. The device has this one scheme for every STAB
!> build; the STAB flags choose the storage of the CPU only. Finite temperature: one LU of
!>   T = D_R< V_R V_L D_L< + 1/D_R> U_R^H U_L 1/D_L>,  D< = min(D,1), D> = max(D,1)
!> gives G(t,t) = U_L/D_L> T^-1 /D_R> U_R^H, G(t,0) = U_L/D_L> T^-1 D_R< V_R, G(0,t) = -V_L D_L< T^-1 /D_R> U_R^H,
!> G(0,0) = 1 - V_L D_L< T^-1 D_R< V_R, and det(1+B_R B_L) = det U_R conjg(det U_L) prod D_R> D_L> det T.
!> Projector: U has n_part columns, G = 1 - U_R (U_L^H U_R)^-1 U_L^H, of V only the phase of its determinant is kept.
#ifdef ALF_GPU
Module dev_stack_mod
  Use, intrinsic :: iso_fortran_env, only: int64
  Use dev_group_mod, only: AT_CORE, AT_GREEN, AT_QR, AT_RV, AT_SOLVE, AT_STACK, Dev_error, Dev_get_d, Dev_get_z, Dev_hop, &
       &                   Dev_site_factors, Dev_slice_fields, Dev_stage, Dev_vertex_left, Dev_vertices, HOP, HOP_ADJ, SL, SR, ST, &
       &                   dev_group_t, model
  Use dev_kernels_mod, only: Ker_compare, Ker_copy, Ker_copy_real, Ker_core, Ker_core_rhs, Ker_det_u, Ker_det_v, Ker_lu_det, Ker_new_v, &
       &                   Ker_one_minus, Ker_permute, Ker_pivot, Ker_scale_rows, Ker_scales, Ker_store_green, Ker_trial, Ker_unit
  Use field_state_mod, only: field_view_t
  Use linalg_mod, only: la_zgemm_batch, la_zgeqrf_batch, la_zungqr_batch, la_zgetrf_batch, la_zgetrs_batch, LA_BATCH_GROUP, &
       & LA_BATCH_HOST, LA_BATCH_SINGLE
  Implicit none
  Private
  Public :: Dev_reset, Dev_reset_stored, Dev_advance, Dev_exchange, Dev_green, Dev_rebuild_left, Dev_fetch_green
  Public :: Dev_tau_solve, Dev_gemm, Dev_copy_side

  Integer, parameter :: dp = kind(0.d0)
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)

Contains

  !> C = alpha op(A) op(B) + beta C for nw walkers, distances sa, sb, sc in matrices of the given leading dimension and columns.
  Subroutine Dev_gemm(d, ta, tb, m, n, k, alpha, A, lda, sa, B, ldb, sb, beta, C, ldc, sc, nw)
    Type (dev_group_t), intent(inout) :: d
    Character, intent(in) :: ta, tb
    Integer, intent(in) :: m, n, k, lda, ldb, ldc, nw
    Integer (int64), intent(in) :: sa, sb, sc
    Complex (dp), intent(in) :: alpha, beta
    Complex (dp), intent(in) :: A(sa,1,nw), B(sb,1,nw)
    Complex (dp), intent(inout) :: C(sc,1,nw)
    Integer :: method
    Call la_zgemm_batch(ta, tb, m, n, k, alpha, A, lda, sa, B, ldb, sb, beta, C, ldc, sc, nw, method)
    Call check_method(method, 'gemm')
    d%launches = d%launches+1
  End Subroutine Dev_gemm

  Subroutine check_method(method, what)
    Integer, intent(in) :: method
    Character (len=*), intent(in) :: what
    If (method /= LA_BATCH_GROUP .and. method /= LA_BATCH_HOST .and. method /= LA_BATCH_SINGLE) Call Dev_error('no batched '//what)
  End Subroutine check_method

  !> The working state of a side back to its start.
  Subroutine Dev_reset(d, w0, nw, side)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, side
    Integer :: fe
    Do fe = 1, d%nfe
       If (model%projector) then
          Call Ker_trial(d%n, model%npart(fe), d%m, nw, model%trial(1,1,fe,merge(SL,SR,side==SL)), d%U(1,1,w0,fe,side), d%L(1,w0,fe,side), d%det(w0,fe,side))
       else
          Call Ker_unit(d%n, nw, d%U(1,1,w0,fe,side), d%V(1,1,w0,fe,side), d%L(1,w0,fe,side), d%det(w0,fe,side))
       Endif
    Enddo
  End Subroutine Dev_reset

  !> The top of the storage back to the start of the left side.
  Subroutine Dev_reset_stored(d, w0, nw)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw
    Integer :: fe
    Do fe = 1, d%nfe
       If (model%projector) then
          Call Ker_trial(d%n, model%npart(fe), d%m, nw, model%trial(1,1,fe,SL), d%SU(1,1,w0,fe,d%nstm), d%SL(1,w0,fe,d%nstm), d%Sdet(w0,fe,d%nstm))
       else
          Call Ker_unit(d%n, nw, d%SU(1,1,w0,fe,d%nstm), d%SV(1,1,w0,fe,d%nstm), d%SL(1,w0,fe,d%nstm), d%Sdet(w0,fe,d%nstm))
       Endif
    Enddo
  End Subroutine Dev_reset_stored

  !> A working side through the slices between two stabilisation slices, then its decomposition.
  !> Right: t0+1, ..., t1. Left: t1, ..., t0+1 with the adjoint factors.
  Subroutine Dev_advance(d, w0, lanes, side, t0, t1)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, side, t0, t1
    Type (field_view_t), intent(in) :: lanes(:)
    Integer :: fe, was, nw
    Call Dev_stage(d, AT_STACK, was)
    nw = size(lanes)
    Do fe = 1, d%nfe
       Call columns(d, w0, lanes, side, t0, t1, nw, fe, d%U(1,1,w0,fe,side), d%b)
    Enddo
    Do fe = 1, d%nfe
       Call decompose(d, d%n, model%npart(fe), d%m, nw, side /= SL, d%U(1,1,w0,fe,side), d%V(1,1,w0,fe,side), &
            & d%L(1,w0,fe,side), d%det(w0,fe,side), d%a, d%b, d%c, d%tau, d%norm, d%bad, d%perm)
    Enddo
    d%stabs = d%stabs+1
    Call Dev_stage(d, was)
  End Subroutine Dev_advance

  !> All d%m columns of U (flavours with fewer particles carry zeros) through the slices of Dev_advance. The passes go to and fro
  !> between U and Y; vertices that are one factor per site are multiplied in the last pass of a hopping.
  Subroutine columns(d, w0, lanes, side, t0, t1, nw, fe, U, Y)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, side, t0, t1, nw, fe
    Type (field_view_t), intent(in) :: lanes(:)
    Complex (dp), intent(inout) :: U(d%n,d%m,nw), Y(d%n,d%m,nw)
    Integer :: k, t
    Logical :: in_y, fuse
    in_y = .false.
    fuse = model%onsite(fe) .and. model%nhop > 0 .and. model%nop > 0
    If (side == SL) Call vertices(t1)
    Do k = 1, t1-t0
       t = merge(t1+1-k, t0+k, side == SL)
       If (side /= SL) then
          If (fuse) Call factors(t)
          Call hopping(HOP, fuse)
          If (.not. fuse) Call vertices(t)
       elseif (k == t1-t0) then
          Call hopping(HOP_ADJ, .false.)
       else
          If (fuse) Call factors(t-1)
          Call hopping(HOP_ADJ, fuse)
          If (.not. fuse) Call vertices(t-1)
       Endif
    Enddo
    If (in_y) Call Ker_copy(d%n*d%m*nw, Y, U)
  Contains
    Subroutine factors(s)
      Integer, intent(in) :: s
      Call Dev_slice_fields(d, w0, lanes, s)
      Call Dev_site_factors(d, w0, nw, fe, s, side == SL)
    End Subroutine factors

    Subroutine vertices(s)
      Integer, intent(in) :: s
      Integer :: v1, v2
      If (model%nop == 0) Return
      Call Dev_slice_fields(d, w0, lanes, s)
      Call Dev_vertices(d, w0, nw, fe, s, merge(2, 1, side == SL))
      v1 = merge(model%nop, 1, side == SL)
      v2 = model%nop+1-v1
      If (in_y) then
         Call Dev_vertex_left(d, nw, fe, v1, v2, d%m, 1, Y, d%c)
      else
         Call Dev_vertex_left(d, nw, fe, v1, v2, d%m, 1, U, d%c)
      Endif
    End Subroutine vertices

    Subroutine hopping(kind_, scale)
      Integer, intent(in) :: kind_
      Logical, intent(in) :: scale
      Logical :: moved
      If (in_y) then
         Call Dev_hop(d, nw, fe, kind_, t, 0, t, d%m, 1, Y, U, scale, moved)
      else
         Call Dev_hop(d, nw, fe, kind_, t, 0, t, d%m, 1, U, Y, scale, moved)
      Endif
      in_y = in_y .neqv. moved
    End Subroutine hopping
  End Subroutine columns

  Subroutine decompose(dd, n, m, mmax, nw, right, U, V, L, det, A, B, C, tau, norm, bad, perm)
    Type (dev_group_t), intent(inout) :: dd
    Integer, intent(in) :: n, m, mmax, nw
    Logical, intent(in) :: right
    Complex (dp), intent(inout) :: U(n,mmax,nw), V(n,n,nw), det(nw), A(n,n,nw), B(n,n,nw), C(n,n,nw), tau(n,nw)
    Real (dp), intent(inout) :: L(mmax,nw), norm(mmax,nw), bad(nw)
    Integer, intent(inout) :: perm(mmax,nw)
    Integer :: info(nw), method, w, i, k, step
    Integer (int64) :: nn
    nn = int(n,int64)*n
    step = max(128, (n+3)/4)
    Call Dev_stage(dd, AT_QR)
    Call Ker_pivot(n, m, mmax, nw, U, L, norm, perm)
    Call Ker_permute(n, m, mmax, nw, U, perm, A)
    Call la_zgeqrf_batch(n, A, n, nn, tau, int(n,int64), nw, info, method, columns=m)
    Call check_method(method, 'geqrf')
    If (any(info /= 0)) Call Dev_error('QR failed')
    Call Dev_stage(dd, AT_RV)
    If (model%projector) then
       Call Ker_det_v(n, m, mmax, nw, right, A, perm, det)
       Call Ker_scales(n, m, mmax, nw, A, L, perm, C, norm, bad)
    else
       Call Ker_det_u(n, nw, tau, det)
       Call Ker_scales(n, m, mmax, nw, A, L, perm, C, norm, bad)
       Call Ker_new_v(n, nw, right, V, perm, B)
       If (right) then
          Do i = 1, n, step                                  ! C is upper triangular: only its blocks on and above the diagonal
             k = min(step, n-i+1)
             Call Dev_gemm(dd, 'N', 'N', k, n, n-i+1, one, C(i,i,1), n, nn, B(i,1,1), n, nn, zero, V(i,1,1), n, nn, nw)
          Enddo
       else
          Do i = 1, n, step
             k = min(step, n-i+1)
             Call Dev_gemm(dd, 'N', 'C', n, k, n-i+1, one, B(1,i,1), n, nn, C(i,i,1), n, nn, zero, V(1,i,1), n, nn, nw)
          Enddo
       Endif
    Endif
    Call Dev_get_d(nw, bad)
    Do w = 1, nw
       If (bad(w) > 0.d0) Call Dev_error('a scale of the stack is zero or not finite')
    Enddo
    Call Ker_copy_real(mmax*nw, norm, L)
    Call Dev_stage(dd, AT_QR)
    Call la_zungqr_batch(n, m, A, n, nn, tau, int(n,int64), U, n, int(n,int64)*mmax, nw, method)
    Call check_method(method, 'ungqr')
    dd%launches = dd%launches+10
  End Subroutine decompose

  !> The working state of one side on another one.
  Subroutine Dev_copy_side(d, w0, nw, from, to)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, from, to
    Integer :: fe
    Do fe = 1, d%nfe
       Call Ker_copy(d%n*d%m*nw, d%U(1,1,w0,fe,from), d%U(1,1,w0,fe,to))
       Call Ker_copy_real(d%m*nw, d%L(1,w0,fe,from), d%L(1,w0,fe,to))
       Call Ker_copy(nw, d%det(w0,fe,from), d%det(w0,fe,to))
       If (.not. model%projector) Call Ker_copy(d%n*d%n*nw, d%V(1,1,w0,fe,from), d%V(1,1,w0,fe,to))
    Enddo
  End Subroutine Dev_copy_side

  !> At the stored slice nst: the other side takes what is stored there, then side is stored.
  Subroutine Dev_exchange(d, w0, nw, side, nst)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, side, nst
    Integer :: fe, other
    other = merge(SR, SL, side == SL)
    Do fe = 1, d%nfe
       Call Ker_copy(d%n*d%m*nw, d%SU(1,1,w0,fe,nst), d%U(1,1,w0,fe,other))
       Call Ker_copy(d%n*d%m*nw, d%U(1,1,w0,fe,side), d%SU(1,1,w0,fe,nst))
       Call Ker_copy_real(d%m*nw, d%SL(1,w0,fe,nst), d%L(1,w0,fe,other))
       Call Ker_copy_real(d%m*nw, d%L(1,w0,fe,side), d%SL(1,w0,fe,nst))
       Call Ker_copy(nw, d%Sdet(w0,fe,nst), d%det(w0,fe,other))
       Call Ker_copy(nw, d%det(w0,fe,side), d%Sdet(w0,fe,nst))
       If (model%projector) cycle
       Call Ker_copy(d%n*d%n*nw, d%SV(1,1,w0,fe,nst), d%V(1,1,w0,fe,other))
       Call Ker_copy(d%n*d%n*nw, d%V(1,1,w0,fe,side), d%SV(1,1,w0,fe,nst))
    Enddo
  End Subroutine Dev_exchange

  !> The left stack of the lanes from their fields: storage at every stabilisation slice, working state at slice 0,
  !> the right side at its start.
  Subroutine Dev_rebuild_left(d, w0, lanes)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0
    Type (field_view_t), intent(in) :: lanes(:)
    Integer :: nst, nw, fe
    nw = size(lanes)
    Call Dev_reset(d, w0, nw, SL)
    Call Dev_reset_stored(d, w0, nw)
    Do nst = d%nstm-1, 0, -1
       Call Dev_advance(d, w0, lanes, SL, d%stab_nt(nst), d%stab_nt(nst+1))
       If (nst == 0) exit
       Do fe = 1, d%nfe
          Call Ker_copy(d%n*d%m*nw, d%U(1,1,w0,fe,SL), d%SU(1,1,w0,fe,nst))
          Call Ker_copy_real(d%m*nw, d%L(1,w0,fe,SL), d%SL(1,w0,fe,nst))
          Call Ker_copy(nw, d%det(w0,fe,SL), d%Sdet(w0,fe,nst))
          If (.not. model%projector) Call Ker_copy(d%n*d%n*nw, d%V(1,1,w0,fe,SL), d%SV(1,1,w0,fe,nst))
       Enddo
    Enddo
    Call Dev_reset(d, w0, nw, SR)
    d%rebuilds = d%rebuilds+1
  End Subroutine Dev_rebuild_left

  !> LU of the core matrix (finite T: T, projector: U_L^H U_R) in A, phase and log modulus of the determinant.
  Subroutine core(d, nw, fe, UL, VL, LL, detl, UR, VR, LR, detr, A, C, S, ipiv, phase, logdet)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: nw, fe
    Complex (dp), intent(in) :: UL(d%n,d%m,nw), VL(d%n,d%n,nw), detl(nw), UR(d%n,d%m,nw), VR(d%n,d%n,nw), detr(nw)
    Real (dp), intent(in) :: LL(d%m,nw), LR(d%m,nw)
    Complex (dp), intent(inout) :: A(d%n,d%n,nw), C(d%n,d%n,nw), S(d%n,d%n,nw), phase(nw)
    Real (dp), intent(inout) :: logdet(nw)
    Integer, intent(inout) :: ipiv(d%n,nw)
    Integer :: n, m
    Integer (int64) :: nn, nm
    n = d%n
    m = model%npart(fe)
    nn = int(n,int64)*n
    nm = int(n,int64)*d%m
    Call Dev_stage(d, AT_CORE)
    If (model%projector) then
       Call Dev_gemm(d, 'C', 'N', m, m, n, one, UL, n, nm, UR, n, nm, zero, A, n, nn, nw)
    else
       Call Dev_gemm(d, 'C', 'N', n, n, n, one, UR, n, nm, UL, n, nm, zero, C, n, nn, nw)
       Call Dev_gemm(d, 'N', 'N', n, n, n, one, VR, n, nn, VL, n, nn, zero, S, n, nn, nw)
       Call Ker_core(n, nw, S, C, LR, LL, A)
    Endif
    Call Dev_stage(d, AT_SOLVE)
    Call lu(d, m, nw, A, ipiv)
    Call Ker_lu_det(n, m, d%m, nw, A, ipiv, .not. model%projector, LR, LL, detr, detl, phase, logdet)
    d%launches = d%launches+3
  End Subroutine core

  Subroutine lu(d, m, nw, A, ipiv)
    Type (dev_group_t), intent(in) :: d
    Integer, intent(in) :: m, nw
    Complex (dp), intent(inout) :: A(d%n,d%n,nw)
    Integer, intent(inout) :: ipiv(m,nw)
    Integer :: info(nw), method
    Call la_zgetrf_batch(m, A, d%n, int(d%n,int64)*d%n, ipiv, nw, info, method)
    Call check_method(method, 'getrf')
    If (any(info /= 0)) Call Dev_error('LU failed')
  End Subroutine lu

  !> X = A^-1 f(L) op(Y) from the LU of the core matrix; k: see Ker_core_rhs. B: work.
  Subroutine core_solve(d, m, nw, k, L, Y, A, ipiv, B, X)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: m, nw, k
    Real (dp), intent(in) :: L(d%m,nw)
    Complex (dp), intent(in) :: Y(d%n,d%m,nw), A(d%n,d%n,nw)
    Integer, intent(in) :: ipiv(m,nw)
    Complex (dp), intent(inout) :: B(d%n,d%n,nw), X(d%n,d%n,nw)
    Integer :: info(nw), method
    Integer (int64) :: nn
    nn = int(d%n,int64)*d%n
    Call Dev_stage(d, AT_SOLVE)
    Call Ker_core_rhs(d%n, m, d%m, nw, k, L, Y, B)
    Call la_zgetrs_batch(m, d%n, A, d%n, nn, ipiv, B, d%n, nn, X, d%n, nn, nw, info, method)
    Call check_method(method, 'getrs')
    If (any(info /= 0)) Call Dev_error('the matrix of the Green function is singular')
    d%launches = d%launches+2
  End Subroutine core_solve

  !> The Green functions G(t,t) of all computed flavours of nw lanes from the left state (l) and the right state (r).
  !> stored > 0: the left state is the stored one of that slice. G = null: only phase and log|det|.
  !> phase(fe,w), logdet(fe,w), check(1:4,fe,w) (largest and summed deviation from the old G, entries not finite) on the host.
  Subroutine Dev_green(d, w0, nw, right, stored, want, G, phase, logdet, check)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, right, stored
    Logical, intent(in) :: want
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,nw)
    Complex (dp), intent(out) :: phase(d%nfe,nw)
    Real (dp), intent(out) :: logdet(d%nfe,nw), check(4,d%nfe,nw)
    Integer :: fe, was
    check = 0.d0
    Call Dev_stage(d, AT_CORE, was)
    Do fe = 1, d%nfe
       If (stored > 0) then
          Call green_flavour(d, w0, nw, fe, right, want, d%SU(1,1,w0,fe,stored), d%SV(1,1,w0,fe,stored), d%SL(1,w0,fe,stored), &
               & d%Sdet(w0,fe,stored))
       else
          Call green_flavour(d, w0, nw, fe, right, want, d%U(1,1,w0,fe,SL), d%V(1,1,w0,fe,SL), d%L(1,w0,fe,SL), d%det(w0,fe,SL))
       Endif
       Call Dev_get_z(nw, d%phase)
       Call Dev_get_d(nw, d%logdet)
       phase(fe,:) = d%phase(1:nw)
       logdet(fe,:) = d%logdet(1:nw)
       If (.not. want) cycle
       Call Ker_compare(d%n, nw, d%nfl, d%a, G(1,1,model%fl(fe),1), d%col, d%check)
       Call Ker_store_green(d%n, nw, d%nfl, d%a, G(1,1,model%fl(fe),1))
       Call Dev_get_d(4*nw, d%check)
       check(:,fe,:) = d%check(:,1:nw)
    Enddo
    Call Dev_stage(d, was)
  End Subroutine Dev_green

  Subroutine green_flavour(d, w0, nw, fe, right, want, UL, VL, LL, detl)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, fe, right
    Logical, intent(in) :: want
    Complex (dp), intent(in) :: UL(d%n,d%m,nw), VL(d%n,d%n,nw), detl(nw)
    Real (dp), intent(in) :: LL(d%m,nw)
    Integer (int64) :: nn, nm
    Integer :: n, m
    n = d%n
    m = model%npart(fe)
    nn = int(n,int64)*n
    nm = int(n,int64)*d%m
    Call core(d, nw, fe, UL, VL, LL, detl, d%U(1,1,w0,fe,right), d%V(1,1,w0,fe,right), d%L(1,w0,fe,right), d%det(w0,fe,right), &
         & d%a, d%c, d%d, d%ipiv, d%phase, d%logdet)
    If (.not. want) Return
    If (model%projector) then
       Call core_solve(d, m, nw, 0, LL, UL, d%a, d%ipiv, d%b, d%c)
       Call Dev_stage(d, AT_GREEN)
       Call Dev_gemm(d, 'N', 'N', n, n, m, one, d%U(1,1,w0,fe,right), n, nm, d%c, n, nn, zero, d%a, n, nn, nw)
       Call Ker_one_minus(n, nw, d%a)
    else
       Call core_solve(d, n, nw, 1, d%L(1,w0,fe,right), d%U(1,1,w0,fe,right), d%a, d%ipiv, d%b, d%c)
       Call Dev_stage(d, AT_GREEN)
       Call Ker_scale_rows(n, nw, 1, LL, d%c, d%b)
       Call Dev_gemm(d, 'N', 'N', n, n, n, one, UL, n, nm, d%b, n, nn, zero, d%a, n, nn, nw)
    Endif
  End Subroutine green_flavour

  !> The four time-displaced functions of all lanes at the stored slice nst (finite temperature), right state side ST.
  !> check(1:2,k,fe,w): largest and summed deviation of G00, GTT, GT0, G0T from the propagated ones.
  Subroutine Dev_tau_solve(d, w0, nw, nst, check)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: w0, nw, nst
    Real (dp), intent(out) :: check(2,4,d%nfe,nw)
    Integer :: fe, n, k, ka, kb
    Integer (int64) :: nn
    n = d%n
    nn = int(n,int64)*n
    Do fe = 1, d%nfe
       Call core(d, nw, fe, d%SU(1,1,w0,fe,nst), d%SV(1,1,w0,fe,nst), d%SL(1,w0,fe,nst), d%Sdet(w0,fe,nst), d%U(1,1,w0,fe,ST), &
            & d%V(1,1,w0,fe,ST), d%L(1,w0,fe,ST), d%det(w0,fe,ST), d%a, d%c, d%d, d%ipiv, d%phase, d%logdet)
       Call core_solve(d, n, nw, 1, d%L(1,w0,fe,ST), d%U(1,1,w0,fe,ST), d%a, d%ipiv, d%c, d%b)
       Call core_solve(d, n, nw, 2, d%L(1,w0,fe,ST), d%V(1,1,w0,fe,ST), d%a, d%ipiv, d%c, d%d)
       Call Dev_stage(d, AT_GREEN)
       Do k = 1, 4
          ka = merge(1, 2, k == 2 .or. k == 3)               ! GTT, GT0 start with U_L/D_L>, G00, G0T with V_L D_L<
          kb = merge(1, 2, k == 2 .or. k == 4)               ! GTT, G0T end with /D_R> U_R^H, G00, GT0 with D_R< V_R
          If (kb == 1) then
             Call Ker_scale_rows(n, nw, ka, d%SL(1,w0,fe,nst), d%b, d%c)
          else
             Call Ker_scale_rows(n, nw, ka, d%SL(1,w0,fe,nst), d%d, d%c)
          Endif
          If (ka == 1) then
             Call Dev_gemm(d, 'N', 'N', n, n, n, one, d%SU(1,1,w0,fe,nst), n, nn, d%c, n, nn, zero, d%a, n, nn, nw)
          else
             Call Dev_gemm(d, 'N', 'N', n, n, n, merge(-one, one, k == 4), d%SV(1,1,w0,fe,nst), n, nn, d%c, n, nn, zero, d%a, n, nn, nw)
          Endif
          Select case (k)
          case (1)
             Call Ker_one_minus(n, nw, d%a)
             Call finish(d%G00(1,1,1,w0))
          case (2)
             Call finish(d%GTT(1,1,1,w0))
          case (3)
             Call finish(d%GT0(1,1,1,w0))
          case (4)
             Call finish(d%G0T(1,1,1,w0))
          case default
             Call Dev_error('a displaced Green function that does not exist')
          End select
       Enddo
    Enddo
  Contains
    Subroutine finish(G)
      Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,nw)
      Call Ker_compare(n, nw, d%nfl, d%a, G(1,1,model%fl(fe),1), d%col, d%check)
      Call Ker_store_green(n, nw, d%nfl, d%a, G(1,1,model%fl(fe),1))
      Call Dev_get_d(4*nw, d%check)
      check(:,k,fe,:) = d%check(1:2,1:nw)
    End Subroutine finish
  End Subroutine Dev_tau_solve

  !> G of nw lanes to the host, for a model procedure that only exists there.
  Subroutine Dev_fetch_green(d, nw, G)
    Type (dev_group_t), intent(inout) :: d
    Integer, intent(in) :: nw
    Complex (dp), intent(inout) :: G(d%n,d%n,d%nfl,nw)
    Call Dev_get_z(size(G), G)
  End Subroutine Dev_fetch_green

End Module dev_stack_mod
#endif
