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
!> Kernels of the device engine: small factors applied to matrices of a walker group, the pieces of the UDV stack, the
!> solve for the Green functions, one vertex visit.
!> @details
!> Every kernel is an OpenMP target region on explicit-shape arguments that the caller has mapped. The module has no
!> state, so several walker groups may use it at the same time. Leading dimensions are arguments; w runs over the walkers.
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module dev_kernels_mod
  Implicit none
  Private
  Public :: Ker_chain_left, Ker_chain_right, Ker_big_left, Ker_big_right, Ker_vertex_matrices, Ker_copy, Ker_copy_some, Ker_unit, Ker_trial
  Public :: Ker_pivot, Ker_permute, Ker_scales, Ker_new_v, Ker_det_u
  Public :: Ker_core, Ker_lu_det, Ker_core_rhs, Ker_scale_rows, Ker_compare, Ker_store_green, Ker_add_green, Ker_one_minus
  Public :: Ker_visit_scale, Ker_visit_gather, Ker_visit_det, Ker_visit_solve, Ker_visit_columns, Ker_visit_update, Ker_force, Ker_det_v
  Public :: Ker_copy_flavours, Ker_shift_diagonal, Ker_site_factors, Ker_copy_out, Ker_copy_real
  Integer, parameter :: dp = kind(0.d0)
  Integer, parameter, public :: NP_SMALL = 8      !< largest factor that a private array holds; larger ones use a scratch matrix
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)

Contains

  !> A <- F(nk) ... F(1) A for every walker. Factor k: order np(k), sites sites(ps(k)+1:), matrix mats(ms(k)+(w-1)*mw(k)+1:).
  !> A(:,:,1+(w-1)*sa): sa is the distance of two walkers.
  Subroutine Ker_chain_left(n, m, nw, sa, A, nk, np, ps, ms, mw, ns, sites, nm, mats)
    Integer, intent(in) :: n, m, nw, sa, nk, ns, np(nk), ps(nk), ms(nk), mw(nk), sites(ns)
    Integer, intent(in) :: nm
    Complex (dp), intent(inout) :: A(n,m,1+(nw-1)*sa)
    Complex (dp), intent(in) :: mats(nm)
    Integer :: w, j
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: A,sites,mats) &
    !$omp& map(to: np,ps,ms,mw) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, m
          Call chain_left(w, j, n, m, nw, sa, A, nk, np, ps, ms, mw, ns, sites, nm, mats)
       Enddo
    Enddo
  End Subroutine Ker_chain_left

  !> One vector of Ker_chain_left; a routine because amdflang (23.0) gives wrong values for private arrays of a target region.
  Subroutine chain_left(w, j, n, m, nw, sa, A, nk, np, ps, ms, mw, ns, sites, nm, mats)
    !$omp declare target
    Integer, intent(in) :: w, j
    Integer, intent(in) :: n, m, nw, sa, nk, ns, np(nk), ps(nk), ms(nk), mw(nk), sites(ns)
    Integer, intent(in) :: nm
    Complex (dp), intent(inout) :: A(n,m,1+(nw-1)*sa)
    Complex (dp), intent(in) :: mats(nm)
    Complex (dp) :: x(NP_SMALL), y
    Integer :: k, i, l, q, o, e
    e = 1+(w-1)*sa
    Do k = 1, nk
       q = np(k)
       o = ms(k)+(w-1)*mw(k)
       Do i = 1, q
          x(i) = A(sites(ps(k)+i),j,e)
       Enddo
       Do i = 1, q
          y = zero
          Do l = 1, q
             y = y + mats(o+i+(l-1)*q)*x(l)
          Enddo
          A(sites(ps(k)+i),j,e) = y
       Enddo
    Enddo
  End Subroutine chain_left

  !> A <- A F(1) ... F(nk) for every walker.
  Subroutine Ker_chain_right(n, m, nw, sa, A, nk, np, ps, ms, mw, ns, sites, nm, mats)
    Integer, intent(in) :: n, m, nw, sa, nk, ns, np(nk), ps(nk), ms(nk), mw(nk), sites(ns)
    Integer, intent(in) :: nm
    Complex (dp), intent(inout) :: A(n,m,1+(nw-1)*sa)
    Complex (dp), intent(in) :: mats(nm)
    Integer :: w, j
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: A,sites,mats) &
    !$omp& map(to: np,ps,ms,mw) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Call chain_right(w, j, n, m, nw, sa, A, nk, np, ps, ms, mw, ns, sites, nm, mats)
       Enddo
    Enddo
  End Subroutine Ker_chain_right

  !> One vector of Ker_chain_right; a routine because amdflang (23.0) gives wrong values for private arrays of a target region.
  Subroutine chain_right(w, j, n, m, nw, sa, A, nk, np, ps, ms, mw, ns, sites, nm, mats)
    !$omp declare target
    Integer, intent(in) :: w, j
    Integer, intent(in) :: n, m, nw, sa, nk, ns, np(nk), ps(nk), ms(nk), mw(nk), sites(ns)
    Integer, intent(in) :: nm
    Complex (dp), intent(inout) :: A(n,m,1+(nw-1)*sa)
    Complex (dp), intent(in) :: mats(nm)
    Complex (dp) :: x(NP_SMALL), y
    Integer :: k, i, l, q, o, e
    e = 1+(w-1)*sa
    Do k = 1, nk
       q = np(k)
       o = ms(k)+(w-1)*mw(k)
       Do i = 1, q
          x(i) = A(j,sites(ps(k)+i),e)
       Enddo
       Do i = 1, q
          y = zero
          Do l = 1, q
             y = y + x(l)*mats(o+l+(i-1)*q)
          Enddo
          A(j,sites(ps(k)+i),e) = y
       Enddo
    Enddo
  End Subroutine chain_right

  !> One factor of any order through the scratch matrix Y: every element of the product is one iteration.
  Subroutine Ker_big_left(n, m, nw, sa, A, q, ps, ms, mw, ns, sites, nm, mats, Y)
    Integer, intent(in) :: n, m, nw, sa, q, ps, ms, mw, ns, sites(ns), nm
    Complex (dp), intent(inout) :: A(n,m,1+(nw-1)*sa), Y(n,m,nw)
    Complex (dp), intent(in) :: mats(nm)
    Complex (dp) :: s
    Integer :: w, j, i, l
    !$omp target teams distribute parallel do collapse(3) private(s,l) map(OMP_DEV_ALLOC: A,sites,mats,Y) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, m
          Do i = 1, q
             s = zero
             Do l = 1, q
                s = s + mats(ms+(w-1)*mw+i+(l-1)*q)*A(sites(ps+l),j,1+(w-1)*sa)
             Enddo
             Y(i,j,w) = s
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: A,sites,Y) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, m
          Do i = 1, q
             A(sites(ps+i),j,1+(w-1)*sa) = Y(i,j,w)
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_big_left

  Subroutine Ker_big_right(n, m, nw, sa, A, q, ps, ms, mw, ns, sites, nm, mats, Y)
    Integer, intent(in) :: n, m, nw, sa, q, ps, ms, mw, ns, sites(ns), nm
    Complex (dp), intent(inout) :: A(n,m,1+(nw-1)*sa), Y(n,m,nw)
    Complex (dp), intent(in) :: mats(nm)
    Complex (dp) :: s
    Integer :: w, j, i, l
    !$omp target teams distribute parallel do collapse(3) private(s,l) map(OMP_DEV_ALLOC: A,sites,mats,Y) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, q
          Do j = 1, n
             s = zero
             Do l = 1, q
                s = s + A(j,sites(ps+l),1+(w-1)*sa)*mats(ms+(w-1)*mw+l+(i-1)*q)
             Enddo
             Y(j,i,w) = s
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: A,sites,Y) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, q
          Do j = 1, n
             A(j,sites(ps+i),1+(w-1)*sa) = Y(j,i,w)
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_big_right

  !> The matrices of nk vertices for every walker from the fields phi(vert(k),w).
  !> kind 1: U e^x U^H, 2: U e^conjg(x) U^H (= kind 1, conjugate transposed), 3: U e^-x U^H,
  !> 4: e^x U^H, 5: U e^-x, 6: U, 7: U^H, 8: U e^-x (= 5), 9: e^x U^H (= 4) with x = phi*g*E.
  Subroutine Ker_vertex_matrices(nk, nw, nop, vert, kind_, np, us, es, ms, g, phi, nu, umat, ne, eval, nm, mats)
    Integer, intent(in) :: nk, nw, nop, vert(nk), kind_, np(nk), us(nk), es(nk), ms(nk), nu, ne, nm
    Complex (dp), intent(in) :: g(nk), phi(nop,nw), umat(nu)
    Real (dp), intent(in) :: eval(ne)
    Complex (dp), intent(inout) :: mats(nm)
    Complex (dp) :: s, x
    Integer :: w, k, a, b, c, q, o
    !$omp target teams distribute parallel do collapse(2) private(s,x,a,b,c,q,o) map(OMP_DEV_ALLOC: phi,umat,eval,mats) &
    !$omp& map(to: vert,np,us,es,ms,g) OMP_TARGET_TL
    Do w = 1, nw
       Do k = 1, nk
          q = np(k)
          o = ms(k)+(w-1)*q*q
          Do b = 1, q
             Do a = 1, q
                s = zero
                If (kind_ <= 3) then
                   Do c = 1, q
                      x = phi(vert(k),w)*g(k)*eval(es(k)+c)
                      If (kind_ == 2) x = conjg(x)
                      If (kind_ == 3) x = -x
                      s = s + umat(us(k)+a+(c-1)*q)*exp(x)*conjg(umat(us(k)+b+(c-1)*q))
                   Enddo
                else if (kind_ == 4) then
                   s = exp(phi(vert(k),w)*g(k)*eval(es(k)+a))*conjg(umat(us(k)+b+(a-1)*q))
                else if (kind_ == 5) then
                   s = umat(us(k)+a+(b-1)*q)*exp(-phi(vert(k),w)*g(k)*eval(es(k)+b))
                else if (kind_ == 6) then
                   s = umat(us(k)+a+(b-1)*q)
                else
                   s = conjg(umat(us(k)+b+(a-1)*q))
                Endif
                mats(o+a+(b-1)*q) = s
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_vertex_matrices

  Subroutine Ker_copy(n, A, B)                     !< B = A
    Integer, intent(in) :: n
    Complex (dp), intent(in) :: A(n)
    Complex (dp), intent(inout) :: B(n)
    Integer :: i
    !$omp target teams distribute parallel do map(OMP_DEV_ALLOC: A,B) OMP_TARGET_TL
    Do i = 1, n
       B(i) = A(i)
    Enddo
  End Subroutine Ker_copy

  Subroutine Ker_copy_some(n, nw, which, A, B)      !< B(:,w) = A(:,w) where which(w) = 1
    Integer, intent(in) :: n, nw, which(nw)
    Complex (dp), intent(in) :: A(n,nw)
    Complex (dp), intent(inout) :: B(n,nw)
    Integer :: i, w
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: A,B) map(to: which) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, n
          If (which(w) == 1) B(i,w) = A(i,w)
       Enddo
    Enddo
  End Subroutine Ker_copy_some

  !> B(:,:,f,w) = alpha*A(:,:,f,w) for all flavours and walkers of a group.
  Subroutine Ker_copy_flavours(n, nn, alpha, A, B)
    Integer, intent(in) :: n, nn
    Complex (dp), intent(in) :: alpha, A(n,n,nn)
    Complex (dp), intent(inout) :: B(n,n,nn)
    Real (dp) :: re, im                            ! nvfortran: a complex scalar does not reach the device (KNOWN_ISSUES G5)
    Integer :: i, j, k
    re = real(alpha,dp)
    im = aimag(alpha)
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: A,B) OMP_TARGET_TL
    Do k = 1, nn
       Do j = 1, n
          Do i = 1, n
             B(i,j,k) = cmplx(re,im,dp)*A(i,j,k)
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_copy_flavours

  Subroutine Ker_shift_diagonal(n, nn, x, A)       !< A <- A + x
    Integer, intent(in) :: n, nn
    Complex (dp), intent(in) :: x
    Complex (dp), intent(inout) :: A(n,n,nn)
    Real (dp) :: re, im                            ! as in Ker_copy_flavours
    Integer :: i, k
    re = real(x,dp)
    im = aimag(x)
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: A) OMP_TARGET_TL
    Do k = 1, nn
       Do i = 1, n
          A(i,i,k) = A(i,i,k)+cmplx(re,im,dp)
       Enddo
    Enddo
  End Subroutine Ker_shift_diagonal

  !> Start of a stack side at finite temperature: U = V = 1, log scales 0, det = 1.
  Subroutine Ker_unit(n, nw, U, V, L, det)
    Integer, intent(in) :: n, nw
    Complex (dp), intent(inout) :: U(n,n,nw), V(n,n,nw), det(nw)
    Real (dp), intent(inout) :: L(n,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: U,V,L,det) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             U(i,j,w) = zero
             V(i,j,w) = zero
             If (i == j) then
                U(i,j,w) = one
                V(i,j,w) = one
                L(j,w) = 0.d0
                If (j == 1) det(w) = one
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_unit

  !> Start of a stack side of the projector: U = trial wave function (n sites, m particles).
  Subroutine Ker_trial(n, m, lm, nw, P, U, L, det)
    Integer, intent(in) :: n, m, lm, nw
    Complex (dp), intent(in) :: P(n,lm)
    Complex (dp), intent(inout) :: U(n,lm,nw), det(nw)
    Real (dp), intent(inout) :: L(lm,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: P,U,L,det) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, m
          Do i = 1, n
             U(i,j,w) = P(i,j)
             If (i == 1) then
                L(j,w) = 0.d0
                If (j == 1) det(w) = one
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_trial

  !> The order of the columns of U e^L by falling norm (stable). norm: scratch.
  Subroutine Ker_pivot(n, m, lm, nw, U, L, norm, perm)
    Integer, intent(in) :: n, m, lm, nw
    Complex (dp), intent(in) :: U(n,lm,nw)
    Real (dp), intent(in) :: L(lm,nw)
    Real (dp), intent(inout) :: norm(lm,nw)
    Integer, intent(inout) :: perm(lm,nw)
    Integer :: i, j, w, r
    Real (dp) :: s
    !$omp target teams distribute parallel do collapse(2) private(i,s) map(OMP_DEV_ALLOC: U,L,norm) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, m
          s = 0.d0
          Do i = 1, n
             s = s + real(U(i,j,w))**2+aimag(U(i,j,w))**2
          Enddo
          norm(j,w) = 0.5d0*log(max(s,tiny(1.d0)))+L(j,w)
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(2) private(i,r) map(OMP_DEV_ALLOC: norm,perm) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, m
          r = 1
          Do i = 1, m
             If (norm(i,w) > norm(j,w) .or. (norm(i,w) == norm(j,w) .and. i < j)) r = r+1
          Enddo
          perm(r,w) = j
       Enddo
    Enddo
  End Subroutine Ker_pivot

  !> A(:,1:m) = U(:,perm), A(:,m+1:n) = 0: the square matrix of the QR.
  Subroutine Ker_permute(n, m, lm, nw, U, perm, A)
    Integer, intent(in) :: n, m, lm, nw, perm(lm,nw)
    Complex (dp), intent(in) :: U(n,lm,nw)
    Complex (dp), intent(inout) :: A(n,n,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: U,perm,A) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             If (j <= m) then
                A(i,j,w) = U(i,perm(j,w),w)
             else
                A(i,j,w) = zero
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_permute

  !> R(i,j) = unit scaled factor of the new V, Lnew = new log scales. bad(w) > 0: a scale is zero or not finite.
  Subroutine Ker_scales(n, m, lm, nw, A, L, perm, R, Lnew, bad)
    Integer, intent(in) :: n, m, lm, nw, perm(lm,nw)
    Complex (dp), intent(in) :: A(n,n,nw)
    Real (dp), intent(in) :: L(lm,nw)
    Complex (dp), intent(inout) :: R(m,m,nw)
    Real (dp), intent(inout) :: Lnew(lm,nw), bad(nw)
    Integer :: i, j, w
    Real (dp) :: d, b
    !$omp target teams distribute parallel do collapse(3) private(d) map(OMP_DEV_ALLOC: A,L,perm,R,Lnew) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, m
          Do i = 1, m
             d = max(abs(A(i,i,w)),tiny(1.d0))
             If (i <= j) then
                R(i,j,w) = A(i,j,w)*(exp(L(perm(j,w),w)-L(perm(i,w),w))/d)
             else
                R(i,j,w) = zero
             Endif
             If (i == j) Lnew(i,w) = log(d)+L(perm(i,w),w)
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do private(i,b,d) map(OMP_DEV_ALLOC: A,bad) OMP_TARGET_TL
    Do w = 1, nw
       b = 0.d0
       Do i = 1, m
          d = abs(A(i,i,w))
          If (.not. (d > 0.d0 .and. d < huge(1.d0))) b = b+1.d0
       Enddo
       bad(w) = b
    Enddo
  End Subroutine Ker_scales

  !> W = V with its rows (right side) or columns (left side) in the order perm.
  Subroutine Ker_new_v(n, nw, right, V, perm, W_)
    Integer, intent(in) :: n, nw, perm(n,nw)
    Logical, intent(in) :: right
    Complex (dp), intent(in) :: V(n,n,nw)
    Complex (dp), intent(inout) :: W_(n,n,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: V,perm,W_) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             If (right) then
                W_(i,j,w) = V(perm(i,w),j,w)
             else
                W_(i,j,w) = V(i,perm(j,w),w)
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_new_v

  !> det Q of the QR: a reflector has the determinant -tau/conjg(tau).
  Subroutine Ker_det_u(n, nw, tau, det)
    Integer, intent(in) :: n, nw
    Complex (dp), intent(in) :: tau(n,nw)
    Complex (dp), intent(inout) :: det(nw)
    Integer :: i, w
    Complex (dp) :: z
    !$omp target teams distribute parallel do private(i,z) map(OMP_DEV_ALLOC: tau,det) OMP_TARGET_TL
    Do w = 1, nw
       z = one
       Do i = 1, n
          If (tau(i,w) /= zero) z = -z*(tau(i,w)/conjg(tau(i,w)))
       Enddo
       det(w) = z/abs(z)
    Enddo
  End Subroutine Ker_det_u

  !> Projector: phase of det V. The factor is det(perm) prod R_ii/|R_ii|, conjugated on the left side (B = V D U^H).
  Subroutine Ker_det_v(n, m, lm, nw, right, A, perm, det)
    Integer, intent(in) :: n, m, lm, nw, perm(lm,nw)
    Logical, intent(in) :: right
    Complex (dp), intent(in) :: A(n,n,nw)
    Complex (dp), intent(inout) :: det(nw)
    Integer :: i, j, w, c
    Complex (dp) :: z
    !$omp target teams distribute parallel do private(i,j,c,z) map(OMP_DEV_ALLOC: A,perm,det) OMP_TARGET_TL
    Do w = 1, nw
       z = one
       c = 0
       Do i = 1, m
          z = z*A(i,i,w)/abs(A(i,i,w))
          Do j = i+1, m
             If (perm(i,w) > perm(j,w)) c = c+1
          Enddo
       Enddo
       If (mod(c,2) == 1) z = -z
       If (.not. right) z = conjg(z)
       z = z*det(w)
       det(w) = z/abs(z)
    Enddo
  End Subroutine Ker_det_v

  !> T = D_R< (V_R V_L) D_L< + 1/D_R> (U_R^H U_L) 1/D_L>, D< = min(D,1), D> = max(D,1).
  Subroutine Ker_core(n, nw, VV, UU, LR, LL, T)
    Integer, intent(in) :: n, nw
    Complex (dp), intent(in) :: VV(n,n,nw), UU(n,n,nw)
    Real (dp), intent(in) :: LR(n,nw), LL(n,nw)
    Complex (dp), intent(inout) :: T(n,n,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: VV,UU,LR,LL,T) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             T(i,j,w) = VV(i,j,w)*exp(min(LR(i,w),0.d0)+min(LL(j,w),0.d0)) &
                  &    +UU(i,j,w)*exp(-max(LR(i,w),0.d0)-max(LL(j,w),0.d0))
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_core

  !> Phase and log modulus of the determinant from the LU factors of T and the scales outside it.
  !> split: the scales D> are outside of T (finite temperature), else all scales are (projector).
  Subroutine Ker_lu_det(n, m, lm, nw, T, ipiv, split, LR, LL, detr, detl, phase, logdet)
    Integer, intent(in) :: n, m, lm, nw, ipiv(m,nw)
    Logical, intent(in) :: split
    Complex (dp), intent(in) :: T(n,n,nw), detr(nw), detl(nw)
    Real (dp), intent(in) :: LR(lm,nw), LL(lm,nw)
    Complex (dp), intent(inout) :: phase(nw)
    Real (dp), intent(inout) :: logdet(nw)
    Integer :: i, w
    Complex (dp) :: z
    Real (dp) :: s, a
    !$omp target teams distribute parallel do private(i,z,s,a) map(OMP_DEV_ALLOC: T,ipiv,LR,LL,detr,detl,phase,logdet) OMP_TARGET_TL
    Do w = 1, nw
       z = one
       s = 0.d0
       Do i = 1, m
          a = abs(T(i,i,w))
          s = s+log(a)
          z = z*(T(i,i,w)/a)
          If (ipiv(i,w) /= i) z = -z
          If (split) then
             s = s+max(LR(i,w),0.d0)+max(LL(i,w),0.d0)
          else
             s = s+LR(i,w)+LL(i,w)
          Endif
       Enddo
       If (split) then
          z = z*detr(w)*conjg(detl(w))
       else
          z = z*detr(w)*detl(w)
       Endif
       phase(w) = z/abs(z)
       logdet(w) = s
    Enddo
  End Subroutine Ker_lu_det

  !> Right-hand side of the core matrix: X = f(L) op(Y), k = 1: Y^H /max(D,1), k = 2: min(D,1) Y, k = 0: Y^H (projector).
  Subroutine Ker_core_rhs(n, m, mmax, nw, k, L, Y, X)
    Integer, intent(in) :: n, m, mmax, nw, k
    Real (dp), intent(in) :: L(mmax,nw)
    Complex (dp), intent(in) :: Y(n,mmax,nw)
    Complex (dp), intent(inout) :: X(n,n,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: X,L,Y) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, m
             If (k == 0) then
                X(i,j,w) = conjg(Y(j,i,w))
             elseif (k == 1) then
                X(i,j,w) = conjg(Y(j,i,w))*exp(-max(L(i,w),0.d0))
             else
                X(i,j,w) = Y(i,j,w)*exp(min(L(i,w),0.d0))
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_core_rhs

  !> B = X/max(D,1) (k = 1) or min(D,1) X (k = 2), D by rows
  Subroutine Ker_scale_rows(n, nw, k, L, X, B)
    Integer, intent(in) :: n, nw, k
    Real (dp), intent(in) :: L(n,nw)
    Complex (dp), intent(in) :: X(n,n,nw)
    Complex (dp), intent(inout) :: B(n,n,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: X,L,B) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             If (k == 1) then
                B(i,j,w) = X(i,j,w)*exp(-max(L(i,w),0.d0))
             else
                B(i,j,w) = X(i,j,w)*exp(min(L(i,w),0.d0))
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_scale_rows

  Subroutine Ker_one_minus(n, nw, A)               !< A <- 1 - A
    Integer, intent(in) :: n, nw
    Complex (dp), intent(inout) :: A(n,n,nw)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: A) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             A(i,j,w) = -A(i,j,w)
             If (i == j) A(i,j,w) = A(i,j,w)+one
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_one_minus

  !> Largest and summed deviation of G(:,:,1+(w-1)*sg) from A, number of entries that are not finite in A and in G; G <- A.
  Subroutine Ker_compare(n, nw, sg, A, G, col, check)
    Integer, intent(in) :: n, nw, sg
    Complex (dp), intent(in) :: A(n,n,nw), G(n,n,1+(nw-1)*sg)
    Real (dp), intent(inout) :: col(4,n,nw), check(4,nw)
    Integer :: i, j, w, na, nb
    Real (dp) :: d, x, s, y, z
    !$omp target teams distribute parallel do collapse(2) private(i,d,x,s,y,z,na,nb) map(OMP_DEV_ALLOC: A,G,col) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          x = 0.d0
          s = 0.d0
          na = 0
          nb = 0
          Do i = 1, n
             y = abs(real(A(i,j,w)))+abs(aimag(A(i,j,w)))
             z = abs(real(G(i,j,1+(w-1)*sg)))+abs(aimag(G(i,j,1+(w-1)*sg)))
             If (.not. (y <= 1.d150)) na = na+1
             If (.not. (z <= 1.d150)) nb = nb+1
             d = abs(A(i,j,w)-G(i,j,1+(w-1)*sg))
             x = max(x,d)
             s = s+d
          Enddo
          col(1,j,w) = x
          col(2,j,w) = s
          col(3,j,w) = real(na,dp)
          col(4,j,w) = real(nb,dp)
       Enddo
    Enddo
    !$omp target teams distribute parallel do private(j,x,s,y,z) map(OMP_DEV_ALLOC: col,check) OMP_TARGET_TL
    Do w = 1, nw
       x = 0.d0
       s = 0.d0
       y = 0.d0
       z = 0.d0
       Do j = 1, n
          x = max(x,col(1,j,w))
          s = s+col(2,j,w)
          y = y+col(3,j,w)
          z = z+col(4,j,w)
       Enddo
       check(1,w) = x
       check(2,w) = s
       check(3,w) = y
       check(4,w) = z
    Enddo
  End Subroutine Ker_compare

  Subroutine Ker_store_green(n, nw, sg, A, G)
    Integer, intent(in) :: n, nw, sg
    Complex (dp), intent(in) :: A(n,n,nw)
    Complex (dp), intent(inout) :: G(n,n,1+(nw-1)*sg)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: A,G) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             G(i,j,1+(w-1)*sg) = A(i,j,w)
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_store_green

  !> G <- G + A for the matrices of one flavour.
  Subroutine Ker_add_green(n, nw, sg, A, G)
    Integer, intent(in) :: n, nw, sg
    Complex (dp), intent(in) :: A(n,n,nw)
    Complex (dp), intent(inout) :: G(n,n,1+(nw-1)*sg)
    Integer :: i, j, w
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: A,G) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             G(i,j,1+(w-1)*sg) = G(i,j,1+(w-1)*sg)+A(i,j,w)
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_add_green

  !> G <- D G D^-1 for vertex v with diagonal matrices, D = exp(sg phi g E) on its sites: rows and columns in one kernel.
  Subroutine Ker_visit_scale(n, nfl, nfe, nw, G, q, fl, nop, v, np, ps, es, g_, sg, phi, ns, sites, ne, eval)
    Integer, intent(in) :: n, nfl, nfe, nw, q, fl(nfe), nop, v, np(nop,nfe), ps(nop,nfe), es(nop,nfe), ns, sites(ns), ne
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(in) :: g_(nop,nfe), phi(nw)
    Real (dp), intent(in) :: sg, eval(ne)
    Integer :: w, f, a, i, l, k, s
    Complex (dp) :: x, z
    !$omp target teams distribute parallel do collapse(4) private(l,k,s,x,z) map(OMP_DEV_ALLOC: G,sites,eval,fl,np,ps,es,g_) &
    !$omp& map(to: phi) OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          Do a = 1, q
             Do i = 1, n
                If (a <= np(v,f)) then
                   s = sites(ps(v,f)+a)
                   x = sg*phi(w)*g_(v,f)
                   k = 0                                    ! site i is site k of the vertex
                   Do l = 1, np(v,f)
                      If (sites(ps(v,f)+l) == i) k = l
                   Enddo
                   z = x*eval(es(v,f)+a)
                   If (k > 0) then
                      G(s,i,fl(f),w) = G(s,i,fl(f),w)*exp(z-x*eval(es(v,f)+k))
                   else
                      G(s,i,fl(f),w) = G(s,i,fl(f),w)*exp(z)
                      G(i,s,fl(f),w) = G(i,s,fl(f),w)*exp(-z)
                   Endif
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_visit_scale

  !> One vertex, all computed flavours: K = 1 + (1-G_PP) D, D = diag(e^x - 1), x = dphi g E.
  Subroutine Ker_visit_gather(n, nfl, nfe, nw, G, q, fl, nop, v, np, ps, es, g_, dphi, ns, sites, ne, eval, K, D)
    Integer, intent(in) :: n, nfl, nfe, nw, q, fl(nfe), nop, v, np(nop,nfe), ps(nop,nfe), es(nop,nfe), ns, sites(ns), ne
    Complex (dp), intent(in) :: G(n,n,nfl,nw), g_(nop,nfe), dphi(nw)
    Real (dp), intent(in) :: eval(ne)
    Complex (dp), intent(inout) :: K(q,q,nfe,nw), D(q,nfe,nw)
    Integer :: w, f, a, b
    Complex (dp) :: z
    !$omp target teams distribute parallel do collapse(3) private(a,z) map(OMP_DEV_ALLOC: G,sites,eval,K,D,fl,np,ps,es,g_) &
    !$omp& map(to: dphi) OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          Do b = 1, q
             If (b <= np(v,f)) then
                z = exp(dphi(w)*g_(v,f)*eval(es(v,f)+b))-one
                D(b,f,w) = z
                Do a = 1, np(v,f)
                   K(a,b,f,w) = -G(sites(ps(v,f)+a),sites(ps(v,f)+b),fl(f),w)*z
                Enddo
                K(b,b,f,w) = K(b,b,f,w)+one+z
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_visit_gather

  !> det K of every flavour and walker by elimination with row exchange; W is overwritten with a copy of K.
  Subroutine Ker_visit_det(nfe, nw, q, nop, v, np, K, W_, det)
    Integer, intent(in) :: nfe, nw, q, nop, v, np(nop,nfe)
    Complex (dp), intent(in) :: K(q,q,nfe,nw)
    Complex (dp), intent(inout) :: W_(q,q,nfe,nw), det(nfe,nw)
    Integer :: w, f, i, j, l, p, m
    Complex (dp) :: z, t
    Real (dp) :: x, y
    !$omp target teams distribute parallel do collapse(2) private(i,j,l,p,m,z,t,x,y) map(OMP_DEV_ALLOC: K,W_,det,np) &
    !$omp& OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          m = np(v,f)
          z = one
          Do j = 1, m
             Do i = 1, m
                W_(i,j,f,w) = K(i,j,f,w)
             Enddo
          Enddo
          Do l = 1, m
             p = l
             x = abs(W_(l,l,f,w))
             Do i = l+1, m
                y = abs(W_(i,l,f,w))
                If (y > x) then
                   x = y
                   p = i
                Endif
             Enddo
             If (p /= l) then
                z = -z
                Do j = l, m
                   t = W_(l,j,f,w)
                   W_(l,j,f,w) = W_(p,j,f,w)
                   W_(p,j,f,w) = t
                Enddo
             Endif
             z = z*W_(l,l,f,w)
             If (x > 0.d0) then
                Do i = l+1, m
                   t = W_(i,l,f,w)/W_(l,l,f,w)
                   Do j = l+1, m
                      W_(i,j,f,w) = W_(i,j,f,w)-t*W_(l,j,f,w)
                   Enddo
                Enddo
             Endif
          Enddo
          det(f,w) = z
       Enddo
    Enddo
  End Subroutine Ker_visit_det

  !> C = D K^-1 by Gauss-Jordan elimination (W: copy of K).
  Subroutine Ker_visit_solve(nfe, nw, q, nop, v, np, D, K, W_, C)
    Integer, intent(in) :: nfe, nw, q, nop, v, np(nop,nfe)
    Complex (dp), intent(in) :: D(q,nfe,nw), K(q,q,nfe,nw)
    Complex (dp), intent(inout) :: W_(q,q,nfe,nw), C(q,q,nfe,nw)
    Integer :: w, f, i, j, l, p, m
    Complex (dp) :: t
    Real (dp) :: x, y
    !$omp target teams distribute parallel do collapse(2) private(i,j,l,p,m,t,x,y) map(OMP_DEV_ALLOC: D,K,W_,C,np) &
    !$omp& OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          m = np(v,f)
          Do j = 1, m
             Do i = 1, m
                W_(i,j,f,w) = K(i,j,f,w)
                C(i,j,f,w) = zero
             Enddo
             C(j,j,f,w) = one
          Enddo
          Do l = 1, m
             p = l
             x = abs(W_(l,l,f,w))
             Do i = l+1, m
                y = abs(W_(i,l,f,w))
                If (y > x) then
                   x = y
                   p = i
                Endif
             Enddo
             If (p /= l) then
                Do j = 1, m
                   t = W_(l,j,f,w)
                   W_(l,j,f,w) = W_(p,j,f,w)
                   W_(p,j,f,w) = t
                   t = C(l,j,f,w)
                   C(l,j,f,w) = C(p,j,f,w)
                   C(p,j,f,w) = t
                Enddo
             Endif
             t = one/W_(l,l,f,w)
             Do j = 1, m
                W_(l,j,f,w) = W_(l,j,f,w)*t
                C(l,j,f,w) = C(l,j,f,w)*t
             Enddo
             Do i = 1, m
                If (i /= l) then
                   t = W_(i,l,f,w)
                   Do j = 1, m
                      W_(i,j,f,w) = W_(i,j,f,w)-t*W_(l,j,f,w)
                      C(i,j,f,w) = C(i,j,f,w)-t*C(l,j,f,w)
                   Enddo
                Endif
             Enddo
          Enddo
          Do j = 1, m
             Do i = 1, m
                C(i,j,f,w) = D(i,f,w)*C(i,j,f,w)
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_visit_solve

  !> X = G(:,P) C, Y = (1-G)(P,:).
  Subroutine Ker_visit_columns(n, nfl, nfe, nw, G, q, fl, nop, v, np, ps, ns, sites, C, X, Y)
    Integer, intent(in) :: n, nfl, nfe, nw, q, fl(nfe), nop, v, np(nop,nfe), ps(nop,nfe), ns, sites(ns)
    Complex (dp), intent(in) :: G(n,n,nfl,nw), C(q,q,nfe,nw)
    Complex (dp), intent(inout) :: X(n,q,nfe,nw), Y(q,n,nfe,nw)
    Integer :: w, f, a, i, l
    Complex (dp) :: s
    !$omp target teams distribute parallel do collapse(4) private(l,s) map(OMP_DEV_ALLOC: G,sites,C,X,Y,fl,np,ps) &
    !$omp& OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          Do a = 1, q
             Do i = 1, n
                If (a <= np(v,f)) then
                   s = zero
                   Do l = 1, np(v,f)
                      s = s+G(i,sites(ps(v,f)+l),fl(f),w)*C(l,a,f,w)
                   Enddo
                   X(i,a,f,w) = s
                   s = -G(sites(ps(v,f)+a),i,fl(f),w)
                   If (i == sites(ps(v,f)+a)) s = s+one
                   Y(a,i,f,w) = s
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_visit_columns

  !> G <- G - X Y for the walkers with acc(w) /= 0.
  Subroutine Ker_visit_update(n, nfl, nfe, nw, acc, G, q, fl, nop, v, np, X, Y)
    Integer, intent(in) :: n, nfl, nfe, nw, q, fl(nfe), nop, v, np(nop,nfe), acc(nw)
    Complex (dp), intent(inout) :: G(n,n,nfl,nw)
    Complex (dp), intent(in) :: X(n,q,nfe,nw), Y(q,n,nfe,nw)
    Integer :: w, f, a, i, j
    Complex (dp) :: s
    !$omp target teams distribute parallel do collapse(4) private(a,s) map(OMP_DEV_ALLOC: G,X,Y,fl,np) map(to: acc) OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfe
          Do j = 1, n
             Do i = 1, n
                If (acc(w) /= 0) then
                   s = zero
                   Do a = 1, np(v,f)
                      s = s+X(i,a,f,w)*Y(a,j,f,w)
                   Enddo
                   G(i,j,fl(f),w) = G(i,j,fl(f),w)-s
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_visit_update

  !> F(f,v,w) = sum O(i,j) (delta_ij - G(P_j,P_i)) of the vertices v = v1..v2; F holds the vertices lo..hi.
  Subroutine Ker_force(n, nfl, nfe, nw, G, fl, nop, v1, v2, lo, hi, np, ps, os, ns, sites, no, omat, F_)
    Integer, intent(in) :: n, nfl, nfe, nw, fl(nfe), nop, v1, v2, lo, hi, np(nop,nfe), ps(nop,nfe), os(nop,nfe), ns, sites(ns), no
    Complex (dp), intent(in) :: G(n,n,nfl,nw), omat(no)
    Complex (dp), intent(inout) :: F_(nfe,lo:hi,nw)
    Integer :: w, v, f, i, j
    Complex (dp) :: s, z
    !$omp target teams distribute parallel do collapse(3) private(i,j,s,z) map(OMP_DEV_ALLOC: G,sites,omat,F_,fl,np,ps,os) &
    !$omp& OMP_TARGET_TL
    Do w = 1, nw
       Do v = v1, v2
          Do f = 1, nfe
             s = zero
             Do i = 1, np(v,f)
                Do j = 1, np(v,f)
                   z = -G(sites(ps(v,f)+j),sites(ps(v,f)+i),fl(f),w)
                   If (i == j) z = z+one
                   s = s+omat(os(v,f)+i+(j-1)*np(v,f))*z
                Enddo
             Enddo
             F_(f,v,w) = s
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_force

  !> d(i,w) = the factor e^(phi g E) of site i from diagonal vertices n1..n2 that share no site; 1 elsewhere. adjoint: conjugate.
  Subroutine Ker_site_factors(adjoint, n, nw, nop, n1, n2, np, ps, es, g, ns, sites, ne, eval, phi, d)
    Logical, intent(in) :: adjoint
    Integer, intent(in) :: n, nw, nop, n1, n2, np(nop), ps(nop), es(nop), ns, sites(ns), ne
    Complex (dp), intent(in) :: g(nop), phi(nop,nw)
    Real (dp), intent(in) :: eval(ne)
    Complex (dp), intent(inout) :: d(n,nw)
    Complex (dp) :: z
    Integer :: w, i, k, a
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: d) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, n
          d(i,w) = one
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(2) private(a,z) map(OMP_DEV_ALLOC: np,ps,es,g,sites,eval,phi,d) OMP_TARGET_TL
    Do w = 1, nw
       Do k = n1, n2
          Do a = 1, np(k)
             z = exp(phi(k,w)*g(k)*eval(es(k)+a))
             If (adjoint) z = conjg(z)
             d(sites(ps(k)+a),w) = z
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_site_factors

  Subroutine Ker_copy_out(n, nc, nw, sa, Y, A)
    Integer, intent(in) :: n, nc, nw, sa
    Complex (dp), intent(in) :: Y(n*nc,nw)
    Complex (dp), intent(inout) :: A(n*nc,1+(nw-1)*sa)
    Integer :: i, w
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: Y,A) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, n*nc
          A(i,1+(w-1)*sa) = Y(i,w)
       Enddo
    Enddo
  End Subroutine Ker_copy_out

  Subroutine Ker_copy_real(n, a, b)
    Integer, intent(in) :: n
    Real (dp), intent(in) :: a(n)
    Real (dp), intent(inout) :: b(n)
#include "omp_capabilities.inc"
    Integer :: i
    !$omp target teams distribute parallel do map(OMP_DEV_ALLOC: a,b) OMP_TARGET_TL
    Do i = 1, n
       b(i) = a(i)
    Enddo
  End Subroutine Ker_copy_real

End Module dev_kernels_mod
#endif
