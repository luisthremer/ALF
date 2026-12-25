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
!> @brief
!> The rules of a local update as Fortran procedures: ratio assembly, acceptance weight, decision, phase.
!>
!> @details
!> The rules themselves are in vertex_rules.inc, which the C++ kernels include too (backends/shared/vertex_rules.h): a rule
!> is changed there and nowhere else (ADR 0018). This module supplies the macros and the declarations.
!> A complex number is passed as two reals. The procedures hold no state and can be called in a device region (device
!> builds, ALF_GPU).
!> One proposal: Rule_ratio_flavour per flavour (from ratio = 1), Rule_ratio_total, Rule_visit. The last two are the sequences
!> of the rule file: a caller does not write out the order of the single rules (Rule_ratio_power, Rule_ratio_field; Rule_weight,
!> Rule_decide, Rule_phase) again. Rule_visit reports a move that lost the phase (phase_ok, issue 526); the caller must stop.
!> A replay replaces the draw before Rule_visit; it gets the weight from Rule_weight.
!> The host variants take Rule_ratio_total_host and Rule_ratio_power_host (same rule, the bits of the CPU code; not for a device
!> region). Rule_flavour_factor and Rule_ratio_product are the two halves of Rule_ratio_flavour.
!> Callers: Final_decide, Upgrade2 and Std_ratio (upgrade_mod).
!--------------------------------------------------------------------
#define RULE_LET(x,e) x = e
#define RULE_ABS(x) abs(x)
#define RULE_SQRT(x) sqrt(x)
#define RULE_LOOP(k,first,last) do k = first, last
#define RULE_END_LOOP enddo
#define RULE_IF(c) if (c) then
#define RULE_END_IF endif
#define RULE_TRUE .true.
#define RULE_FALSE .false.
#define RULE_FINITE(x) Finite_by_bits(x)
#define RULE_NAN(x) Nan_by_bits(x)
module vertex_rules_mod
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: Rule_ratio_flavour, Rule_ratio_power, Rule_ratio_field, Rule_weight, Rule_decide, Rule_phase
  public :: Rule_flavour_factor, Rule_ratio_product, Rule_ratio_power_host
  public :: Rule_visit, Rule_ratio_total, Rule_ratio_total_host

  integer, parameter :: dp = kind(0.d0)

contains

  !> @brief Multiplies the ratio by the factor of one flavour, determinant ratio times exp(Z1 alpha).
  !> @param[in] det_re,det_im determinant ratio of the flavour
  !> @param[in] ex_re,ex_im its factor exp(Z1 alpha)
  !> @param[inout] rt_re,rt_im ratio; (1,0) before the first flavour
  pure subroutine Rule_ratio_flavour(det_re, det_im, ex_re, ex_im, rt_re, rt_im)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: det_re, det_im, ex_re, ex_im
    real(kind=dp), intent(inout) :: rt_re, rt_im
    real(kind=dp) :: fl_re, fl_im, t_re, t_im
#define RULE_RATIO_FLAVOUR
#include "vertex_rules.inc"
  end subroutine Rule_ratio_flavour

  !> @brief The ratio of one flavour, determinant ratio times exp(Z1 alpha).
  !> @param[in] det_re,det_im determinant ratio of the flavour
  !> @param[in] ex_re,ex_im its factor exp(Z1 alpha)
  !> @param[out] fl_re,fl_im ratio of the flavour
  pure subroutine Rule_flavour_factor(det_re, det_im, ex_re, ex_im, fl_re, fl_im)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: det_re, det_im, ex_re, ex_im
    real(kind=dp), intent(out) :: fl_re, fl_im
#define RULE_FLAVOUR_FACTOR
#include "vertex_rules.inc"
  end subroutine Rule_flavour_factor

  !> @brief Multiplies the ratio by the ratio of one flavour.
  !> @param[in] fl_re,fl_im ratio of the flavour
  !> @param[inout] rt_re,rt_im ratio; (1,0) before the first flavour
  pure subroutine Rule_ratio_product(fl_re, fl_im, rt_re, rt_im)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: fl_re, fl_im
    real(kind=dp), intent(inout) :: rt_re, rt_im
    real(kind=dp) :: t_re, t_im
#define RULE_RATIO_PRODUCT
#include "vertex_rules.inc"
  end subroutine Rule_ratio_product

  !> @brief Raises the ratio to the power N_SUN, as a product (device kernels).
  !> @details Not the same last bits as Rule_ratio_power_host; 1e-14 relative.
  !> @param[in] n_sun number of colours, at least 1
  !> @param[inout] rt_re,rt_im ratio
  pure subroutine Rule_ratio_power(n_sun, rt_re, rt_im)
#ifdef ALF_GPU
    !$omp declare target
#endif
    integer, intent(in) :: n_sun
    real(kind=dp), intent(inout) :: rt_re, rt_im
    real(kind=dp) :: fl_re, fl_im, t_re, t_im
    integer :: k
#define RULE_RATIO_POWER
#include "vertex_rules.inc"
  end subroutine Rule_ratio_power

  !> @brief Raises the ratio to the power N_SUN, the CPU default: ratio**dble(N_SUN), which is exp(N_SUN log(ratio)).
  !> @details The same rule as Rule_ratio_power with the bits the CPU code has always had. Not callable in a device region.
  !> @param[in] n_sun number of colours, at least 1
  !> @param[inout] rt_re,rt_im ratio
  pure subroutine Rule_ratio_power_host(n_sun, rt_re, rt_im)
    integer, intent(in) :: n_sun
    real(kind=dp), intent(inout) :: rt_re, rt_im
#define RULE_POW(x_re,x_im,n) call Power_intrinsic(n, x_re, x_im)
#define RULE_RATIO_POWER
#include "vertex_rules.inc"
#undef RULE_POW
  end subroutine Rule_ratio_power_host

  !> RULE_POW of the CPU: dble(n), not n; an integer exponent is another algorithm with other last bits.
  pure subroutine Power_intrinsic(n, x_re, x_im)
    integer, intent(in) :: n
    real(kind=dp), intent(inout) :: x_re, x_im
    complex(kind=dp) :: x
    x = cmplx(x_re, x_im, dp)**dble(n)
    x_re = real(x, dp)
    x_im = aimag(x)
  end subroutine Power_intrinsic

  !> @brief Multiplies the ratio by the field factor gama_new/gama_old and by the ratio of earlier flips of the same move.
  !> @param[in] gama_new,gama_old field factor of the proposed and of the present field
  !> @param[in] prev_re,prev_im ratio of the earlier flips, (1,0) if there is none
  !> @param[inout] rt_re,rt_im ratio
  pure subroutine Rule_ratio_field(gama_new, gama_old, prev_re, prev_im, rt_re, rt_im)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: gama_new, gama_old, prev_re, prev_im
    real(kind=dp), intent(inout) :: rt_re, rt_im
    real(kind=dp) :: fl_re, fl_im, t_re, t_im, q
#define RULE_RATIO_FIELD
#include "vertex_rules.inc"
  end subroutine Rule_ratio_field

  !> @brief From the product over the flavours to the ratio of the move: the power N_SUN, the field factor, the earlier flips.
  !> @param[in] n_sun number of colours, at least 1
  !> @param[in] gama_new,gama_old field factor of the proposed and of the present field
  !> @param[in] prev_re,prev_im ratio of the earlier flips, (1,0) if there is none
  !> @param[inout] rt_re,rt_im in: product of the flavour ratios, out: ratio of the move
  pure subroutine Rule_ratio_total(n_sun, gama_new, gama_old, prev_re, prev_im, rt_re, rt_im)
#ifdef ALF_GPU
    !$omp declare target
#endif
    integer, intent(in) :: n_sun
    real(kind=dp), intent(in) :: gama_new, gama_old, prev_re, prev_im
    real(kind=dp), intent(inout) :: rt_re, rt_im
    real(kind=dp) :: fl_re, fl_im, t_re, t_im, q
    integer :: k
#define RULE_RATIO_TOTAL
#include "vertex_rules.inc"
  end subroutine Rule_ratio_total

  !> @brief Rule_ratio_total with the power of the CPU default (see Rule_ratio_power_host). Not callable in a device region.
  !> @param[in] n_sun number of colours, at least 1
  !> @param[in] gama_new,gama_old field factor of the proposed and of the present field
  !> @param[in] prev_re,prev_im ratio of the earlier flips, (1,0) if there is none
  !> @param[inout] rt_re,rt_im in: product of the flavour ratios, out: ratio of the move
  pure subroutine Rule_ratio_total_host(n_sun, gama_new, gama_old, prev_re, prev_im, rt_re, rt_im)
    integer, intent(in) :: n_sun
    real(kind=dp), intent(in) :: gama_new, gama_old, prev_re, prev_im
    real(kind=dp), intent(inout) :: rt_re, rt_im
    real(kind=dp) :: fl_re, fl_im, t_re, t_im, q
#define RULE_POW(x_re,x_im,n) call Power_intrinsic(n, x_re, x_im)
#define RULE_RATIO_TOTAL
#include "vertex_rules.inc"
#undef RULE_POW
  end subroutine Rule_ratio_total_host

  !> @brief The decision of one visit: weight, comparison with the draw, and for an accepted move the new phase and its check.
  !> @details A rejected move leaves the phase untouched, with phase_ok true.
  !> @param[in] s0,t0 ratio of the bare action weights and of the proposal probabilities; 1 if there is none
  !> @param[in] draw uniform number, or the value a replay forces
  !> @param[in] rt_re,rt_im ratio of the move
  !> @param[inout] ph_re,ph_im phase
  !> @param[out] weight acceptance weight
  !> @param[out] accept the decision
  !> @param[out] phase_ok false if the accepted move left no unit phase: the caller must stop the run (issue 526)
  pure subroutine Rule_visit(s0, t0, draw, rt_re, rt_im, ph_re, ph_im, weight, accept, phase_ok)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: s0, t0, draw, rt_re, rt_im
    real(kind=dp), intent(inout) :: ph_re, ph_im
    real(kind=dp), intent(out) :: weight
    logical, intent(out) :: accept, phase_ok
    real(kind=dp) :: t_re, t_im, r_re, r_im, modulus, q
#define RULE_VISIT
#include "vertex_rules.inc"
  end subroutine Rule_visit

  !> RULE_FINITE: neither NaN nor Inf, by the bits (as Control_Is_Finite, which a device region cannot call)
  pure logical function Finite_by_bits(x)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: x
    integer(int64), parameter :: expmask = int(z'7FF0000000000000', int64)
    Finite_by_bits = iand(transfer(x, 0_int64), expmask) /= expmask
  end function Finite_by_bits

  !> RULE_NAN, by the bits
  pure logical function Nan_by_bits(x)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: x
    integer(int64), parameter :: expmask = int(z'7FF0000000000000', int64)
    Nan_by_bits = iand(transfer(x, 0_int64), huge(0_int64)) > expmask
  end function Nan_by_bits

  !> @brief Acceptance weight S0 T0 |Re(phase ratio)/Re(phase)|.
  !> @param[in] s0,t0 ratio of the bare action weights and of the proposal probabilities; 1 if there is none
  !> @param[in] ph_re,ph_im phase of the present configuration
  !> @param[in] rt_re,rt_im ratio of the proposal
  !> @param[out] weight acceptance weight
  pure subroutine Rule_weight(s0, t0, ph_re, ph_im, rt_re, rt_im, weight)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: s0, t0, ph_re, ph_im, rt_re, rt_im
    real(kind=dp), intent(out) :: weight
    real(kind=dp) :: t_re
#define RULE_WEIGHT
#include "vertex_rules.inc"
  end subroutine Rule_weight

  !> @brief The decision: accept if the weight is larger than the uniform number.
  !> @param[in] weight acceptance weight
  !> @param[in] draw uniform number, or the value a replay forces
  !> @param[out] accept the decision
  pure subroutine Rule_decide(weight, draw, accept)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: weight, draw
    logical, intent(out) :: accept
#define RULE_DECIDE
#include "vertex_rules.inc"
  end subroutine Rule_decide

  !> @brief The phase after an accepted move: phase times ratio/|ratio|.
  !> @param[in] rt_re,rt_im ratio of the accepted move
  !> @param[inout] ph_re,ph_im phase
  pure subroutine Rule_phase(rt_re, rt_im, ph_re, ph_im)
#ifdef ALF_GPU
    !$omp declare target
#endif
    real(kind=dp), intent(in) :: rt_re, rt_im
    real(kind=dp), intent(inout) :: ph_re, ph_im
    real(kind=dp) :: t_re, t_im, r_re, r_im, modulus, q
#define RULE_PHASE
#include "vertex_rules.inc"
  end subroutine Rule_phase

end module vertex_rules_mod
