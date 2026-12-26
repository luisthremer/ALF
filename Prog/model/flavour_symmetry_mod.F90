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
!> Flavours that follow exactly from another one, found from the operators of the model.
!> @details
!> A device build computes only the flavours that are independent. With a sign s_i = +-1 for every site and X = g O for every
!> factor e^X of the hopping and the interaction, flavour r follows from flavour c if for all factors
!>   copy             X_r(i,j) = X_c(i,j)                       G_r = G_c                      w_r = w_c
!>   copy, conj.      X_r(i,j) = conj X_c(i,j)                  G_r = conj G_c                 w_r = conj w_c
!>   particle-hole    s_i s_j X_r(i,j) = - X_c(j,i)             G_r(i,j) = d_ij - s_i s_j G_c(j,i)      w_r = w_c
!>   p.-h., conj.     s_i s_j X_r(i,j) = - conj X_c(j,i)        G_r(i,j) = d_ij - s_i s_j conj G_c(j,i) w_r = conj w_c
!> (B_r = S (B_c^-1)^T S and so on), if the shifts alpha fit, g_r alpha_r = g_c (alpha_c + tr O_c) for particle-hole, and with a
!> projector if the trial states of r and c are the same or fill up the space, to TOL as every factor: trial states of two
!> diagonalisations that agree to 2.d-13 only gave ratios that differ by 1.d-12 from those with both flavours computed.
!> w is the factor of a flavour in the weight.
!> A model that chooses its flavours itself (Calc_Fl) is left alone, and so are runs whose updates do not support reconstructed
!> flavours (MALA, Langevin, HMC). The default CPU build never comes here.
module flavour_symmetry_mod
  use Operator_mod, only: Operator
  use WaveFunction_mod, only: WaveFunction
  implicit none
  private
  public :: Flavour_symmetry_find, Flavour_symmetry_clear, Flavour_symmetry_on, Flavour_is_derived, Flavour_weight
  public :: flavour_rule

  integer, parameter :: dp = kind(0.d0)
  real(dp), parameter :: TOL = 1.d-13
  type :: rule_t
     integer :: from = 0                     !< the computed flavour, 0: this one is computed
     logical :: ph = .false., conj = .false.
     real(dp), allocatable :: X(:,:)         !< s_i s_j, particle-hole only
  end type rule_t
  type(rule_t), allocatable, protected :: flavour_rule(:)

contains

  !> calc(nf) = .false. for the flavours that follow from an earlier one.
  subroutine Flavour_symmetry_find(n, Op_T, Op_V, projector, WF_L, WF_R, calc)
    integer, intent(in) :: n
    type(Operator), intent(in) :: Op_T(:,:), Op_V(:,:)
    logical, intent(in) :: projector
    type(WaveFunction), allocatable, intent(in) :: WF_L(:), WF_R(:)
    logical, intent(out) :: calc(:)
    integer :: r, c, k, i
    integer :: s(n)
    calc = .true.
    allocate(flavour_rule(size(calc)))
    do r = 2, size(calc)
       search: do c = 1, r-1
          if (.not. calc(c)) cycle
          do k = 0, 3
             if (.not. follows(n, Op_T(:,r), Op_T(:,c), Op_V(:,r), Op_V(:,c), k >= 2, modulo(k,2) == 1, s)) cycle
             if (projector) then
                if (.not. trial_fits(WF_L(r)%P, WF_R(r)%P, WF_L(c)%P, WF_R(c)%P, k >= 2, modulo(k,2) == 1, s)) cycle
             endif
             calc(r) = .false.
             flavour_rule(r)%from = c
             flavour_rule(r)%ph = k >= 2
             flavour_rule(r)%conj = modulo(k,2) == 1
             if (k >= 2) then
                allocate(flavour_rule(r)%X(n,n))
                do i = 1, n
                   flavour_rule(r)%X(:,i) = real(s*s(i), dp)
                enddo
             endif
             exit search
          enddo
       enddo search
    enddo
  end subroutine Flavour_symmetry_find

  logical function follows(n, T_r, T_c, V_r, V_c, ph, cc, s)
    integer, intent(in) :: n
    type(Operator), intent(in) :: T_r(:), T_c(:), V_r(:), V_c(:)
    logical, intent(in) :: ph, cc
    integer, intent(out) :: s(n)
    integer :: root(n), sign_(n), i
    follows = .false.
    root = [(i, i = 1, n)]
    sign_ = 1
    do i = 1, size(T_r)
       if (.not. factor_fits(T_r(i), T_c(i), .false.)) return
    enddo
    do i = 1, size(V_r)
       if (.not. factor_fits(V_r(i), V_c(i), .true.)) return
    enddo
    do i = 1, n
       s(i) = sign_of(i)
    enddo
    follows = ph .or. all(s == 1)
  contains
    logical function factor_fits(a, b, shift)
      type(Operator), intent(in) :: a, b
      logical, intent(in) :: shift
      integer :: t
      factor_fits = .false.
      if (a%N /= b%N .or. a%type /= b%type) return
      if (any(a%P(1:a%N) /= b%P(1:a%N))) return
      ! the field of type 4 may be complex
      if (shift .and. cc .and. a%type == 4) return
      if (a%get_g_t_alloc() .neqv. b%get_g_t_alloc()) return
      if (a%get_g_t_alloc()) then
         do t = 1, size(a%g_t)
            if (.not. matrix_fits(a, b, a%g_t(t), b%g_t(t), shift)) return
         enddo
         factor_fits = .true.
      else
         factor_fits = matrix_fits(a, b, a%g, b%g, shift)
      endif
    end function factor_fits

    logical function matrix_fits(a, b, ga, gb, shift)
      type(Operator), intent(in) :: a, b
      complex(dp), intent(in) :: ga, gb
      logical, intent(in) :: shift
      complex(dp) :: x, y, tr
      real(dp) :: big
      integer :: i, j
      matrix_fits = .false.
      big = max(maxval(abs(ga*a%O(1:a%N,1:a%N))), maxval(abs(gb*b%O(1:a%N,1:a%N))))
      tr = 0.d0
      do j = 1, a%N
         tr = tr+b%O(j,j)
         do i = 1, a%N
            x = ga*a%O(i,j)
            y = gb*b%O(i,j)
            if (ph) y = -gb*b%O(j,i)
            if (cc) y = conjg(y)
            if (max(abs(x), abs(y)) <= TOL*big) cycle
            if (abs(x-y) <= TOL*big) then
               if (.not. link(a%P(i), a%P(j), 1)) return
            elseif (abs(x+y) <= TOL*big .and. ph .and. i /= j) then
               if (.not. link(a%P(i), a%P(j), -1)) return
            else
               return
            endif
         enddo
      enddo
      if (shift) then
         y = gb*b%alpha
         if (ph) y = gb*(b%alpha+tr)
         if (cc) y = conjg(y)
         if (abs(ga*a%alpha-y) > TOL*max(big, abs(y))) return
      endif
      matrix_fits = .true.
    end function matrix_fits

    !> s_i s_j = p must hold.
    logical function link(i, j, p)
      integer, intent(in) :: i, j, p
      integer :: a, b, sa, sb
      a = top(i)
      b = top(j)
      sa = sign_of(i)
      sb = sign_of(j)
      link = .true.
      if (a == b) then
         link = sa*sb == p
      else
         root(max(a,b)) = min(a,b)
         sign_(max(a,b)) = sa*sb*p
      endif
    end function link

    integer function top(i)
      integer, intent(in) :: i
      top = i
      do while (root(top) /= top)
         top = root(top)
      enddo
    end function top

    integer function sign_of(i)
      integer, intent(in) :: i
      integer :: k
      sign_of = 1
      k = i
      do while (root(k) /= k)
         sign_of = sign_of*sign_(k)
         k = root(k)
      enddo
    end function sign_of
  end function follows

  !> The same trial states, or for particle-hole those that fill up the space, with the same phase of the overlap.
  logical function trial_fits(L_r, R_r, L_c, R_c, ph, cc, s)
    complex(dp), intent(in) :: L_r(:,:), R_r(:,:), L_c(:,:), R_c(:,:)
    logical, intent(in) :: ph, cc
    integer, intent(in) :: s(:)
    complex(dp) :: z_r, z_c
    integer :: j
    complex(dp) :: A(size(L_r,1),size(L_r,2)), B(size(L_r,1),size(L_r,2))
    trial_fits = .false.
    if (.not. ph) then
       if (size(L_r,2) /= size(L_c,2) .or. size(R_r,2) /= size(R_c,2)) return
       if (cc) then
          trial_fits = maxval(abs(L_r-conjg(L_c))) <= TOL .and. maxval(abs(R_r-conjg(R_c))) <= TOL
       else
          trial_fits = maxval(abs(L_r-L_c)) <= TOL .and. maxval(abs(R_r-R_c)) <= TOL
       endif
       return
    endif
    if (size(L_r,2)+size(L_c,2) /= size(s)) return
    do j = 1, size(L_r,2)
       A(:,j) = s*L_r(:,j)
       B(:,j) = s*R_r(:,j)
    enddo
    if (.not. cc) then
       A = conjg(A)
       B = conjg(B)
    endif
    if (max(maxval(abs(matmul(conjg(transpose(A)), L_c))), maxval(abs(matmul(conjg(transpose(B)), R_c)))) > TOL) return
    z_r = phase_of(matmul(conjg(transpose(L_r)), R_r))
    z_c = phase_of(matmul(conjg(transpose(L_c)), R_c))
    if (cc) z_c = conjg(z_c)
    trial_fits = abs(z_r-z_c) <= 1.d-10
  end function trial_fits

  !> Phase of the determinant.
  complex(dp) function phase_of(M)
    complex(dp), intent(in) :: M(:,:)
    complex(dp) :: A(size(M,1),size(M,1)), row(size(M,1))
    integer :: k, p, i
    A = M
    phase_of = 1.d0
    do k = 1, size(A,1)
       p = k-1+maxloc(abs(A(k:,k)), 1)
       if (abs(A(p,k)) <= 0.d0) then
          phase_of = 0.d0
          return
       endif
       if (p /= k) then
          row = A(k,:)
          A(k,:) = A(p,:)
          A(p,:) = row
          phase_of = -phase_of
       endif
       phase_of = phase_of*A(k,k)/abs(A(k,k))
       do i = k+1, size(A,1)
          A(i,k:) = A(i,k:)-(A(i,k)/A(k,k))*A(k,k:)
       enddo
    enddo
  end function phase_of

  subroutine Flavour_symmetry_clear()
    if (allocated(flavour_rule)) deallocate(flavour_rule)
  end subroutine Flavour_symmetry_clear

  !> Some flavours follow from others by the rules found here.
  logical function Flavour_symmetry_on()
    integer :: r
    Flavour_symmetry_on = .false.
    if (.not. allocated(flavour_rule)) return
    do r = 1, size(flavour_rule)
       if (flavour_rule(r)%from > 0) Flavour_symmetry_on = .true.
    enddo
  end function Flavour_symmetry_on

  logical function Flavour_is_derived(nf)
    integer, intent(in) :: nf
    Flavour_is_derived = .false.
    if (allocated(flavour_rule)) Flavour_is_derived = flavour_rule(nf)%from > 0
  end function Flavour_is_derived

  subroutine Flavour_weight(weight)
    complex(dp), intent(inout) :: weight(:)
    integer :: r
    do r = 1, size(weight)
       if (flavour_rule(r)%from == 0) cycle
       weight(r) = weight(flavour_rule(r)%from)
       if (flavour_rule(r)%conj) weight(r) = conjg(weight(r))
    enddo
  end subroutine Flavour_weight

end module flavour_symmetry_mod
