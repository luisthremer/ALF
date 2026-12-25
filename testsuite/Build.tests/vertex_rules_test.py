#!/usr/bin/env python3
"""The shared rule file of the local update: its callers, and the copies that are left (luisthremer/ALF#407, #447, #498).

VertexRules    check_vertex_rules.py on small trees with planted copies, and on the repository.
DecisionCode   Final_decide and Std_ratio, compiled three ways and compared on one table of inputs:
                 old   the two routines as they stood at commit f23e023e, before they called the rule file. The text is
                       below, unchanged; where git has the commit the test compares the two;
                 head  the two routines cut out of Prog/montecarlo/update/local/upgrade_mod.F90 of this tree;
                 rule  the procedures of Libraries/common/vertex_rules_mod.F90, called directly.
               The modules around the routines (fields, vertex, report, replay) are small stand-ins.
               Compared: total ratio, weight, decision, new phase. Table: random rows (1 to 4 flavours, N_SUN 1 to 4, rank 0
               to 2), and a grid of special values (Re(phase) = 0, zero, vanishing, huge, infinite and NaN ratio and phase).
               GNU, strict flags: every bit of every row (ADR 0009, amendment). Other compilers with strict flags and GNU
               with production flags: every decision; the numbers to 1e-14, except in classes that are counted and printed:
                 |R| > 1.3e154  |R|**2 overflows. If the old phase is not finite there is nothing to compare with.
                 |R| < 1e-145   |R|**2 or a product with it underflows. The old phase is NaN, or finite and wrong: (0,0) for
                                R = (0, 1.6e-154), where the rule is right. Only a replay can accept such a ratio.
                 total ratio outside 1e-10 ... 1e10: R**dble(N_SUN) = exp(N_SUN log R) has itself an error of eps |log|, and two
                                evaluations differ by twice that: 1e-14 at |log| = 23. Accepted local moves of the strict
                                cases and of the seven models lie between 1e-6 and 4e2.
               A phase that was finite must stay finite in every class (issue #526).
               The guard of Final_decide (phase without modulus) fires for huge ratios, never for a ratio in the normal range.
The compiler is $ALF_FC, else gfortran; without one the second class is skipped.
"""
import contextlib
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_vertex_rules as chk  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CALLER = "Prog/montecarlo/update/local/upgrade_mod.F90"
OLD_COMMIT = "f23e023e12c2752fca25d89c66aa920fd10c42fc"
ROUTINES = ("Final_decide", "Std_ratio")

# the forms in which the rules stand in the code today
FORTRAN = """\
        Weight = S0 * abs(  real(Phase_st * Ratiotot, kind=Kind(0.d0))/real(Phase_st,kind=Kind(0.d0)) )
        ! a comment: Weight > ranf_val
        if ( Weight > comparison )  Then
           Phase = Phase * Ratiotot/sqrt(Ratiotot*conjg(Ratiotot))
        toggle = T0 .gt. ranf_wrap()
"""
CXX = """\
      const double weight = rw[2] * rw[3] * VX_FABS(pr_.x / phs.x);  // weight > draw
      if (weight > rw[4]) {
        phs = phs * rt / mk(VX_SQRT(nrm.x), 0.0);
"""
REVERSED = """\
        if ( draw < Weight ) toggle = .true.
        toggle = ranf_val .lt. Weight
"""
POWER = """\
        Ratiotot = (Ratiotot**dble(N_SUN)) * Field_Gama(t_new,Hs_new)/nsigma%Gama(n_op,nt)
        Z = cmplx(dble(N_SUN), 0.d0, kind(0.d0))
        Ratiotot = Ratiotot**N_SUN * gama
        Ratiotot = Ratiotot ** real(N_SUN, kind(0.d0))
"""
OTHER_FORMS = """\
        Phase = Phase*Ratiotot/abs(Ratiotot)
        Z = Phase_old * (Ratio(1)/ABS(Ratio(1))) * w
        x = S0*abs(dble(Phase*Ratiotot)/dble(Phase))
        x = abs(real(p*r, kind(0.d0))/real(p, kind(0.d0)))
        ZS = Real(Phase, kind(0.D0))/Abs(Real(Phase, kind(0.D0)))
"""
CLEAN = """\
        if (mc_step_weight > 0.d0) x = weighted > y
        force = real( Phase*force_new,kind(0.d0)) / Real(Phase,kind(0.d0))
        call Rule_decide(weight, draw, accept)
"""

# ---- Final_decide and Std_ratio of commit f23e023e, cut out by `routine` and not edited
OLD_CODE = r"""
      Subroutine Final_decide(report, position, Phase, Ratiotot, S0_ratio, T0_proposal_ratio, ranf_val, Weight, toggle)
        Use iso_fortran_env, only: int64
        Use walker_report_mod, only: walker_report_t
        Use replay_mod, only: replay_mode, Replay_decision, REPLAY_LOCAL
        Implicit none
        Type(walker_report_t), intent(inout) :: report
        Integer(int64), intent(in) :: position
        Complex (Kind=Kind(0.d0)), INTENT(INOUT) :: Phase
        Complex (Kind=Kind(0.d0)), INTENT(IN)    :: Ratiotot
        Real    (Kind=Kind(0.d0)), INTENT(IN)    :: S0_ratio, T0_proposal_ratio
        Real    (Kind=Kind(0.d0)), INTENT(IN) :: ranf_val
        Real    (Kind=Kind(0.d0)) :: comparison
        Real    (Kind=Kind(0.d0)), INTENT(OUT)   :: Weight
        Logical                  , INTENT(OUT)   :: toggle
        Weight = S0_ratio * T0_proposal_ratio * abs(  real(Phase * Ratiotot, kind=Kind(0.d0))/real(Phase,kind=Kind(0.d0)) )
        ! Force only the comparison. The trace retains the actual uniform.
        comparison = ranf_val
        if (replay_mode /= 0) call Replay_decision(report, REPLAY_LOCAL, Weight, comparison, position)
        toggle = .false.
        if ( Weight > comparison )  Then
           toggle = .true.
           Phase = Phase * Ratiotot/sqrt(Ratiotot*conjg(Ratiotot))
        endif
      End Subroutine Final_decide

      Subroutine Std_ratio(work, nsigma, GR, n_op, nt, Hs_new, Prev_Ratiotot, Ratiotot)
        Use field_state_mod, only: local_update_t
        Use Fields_mod, only: Fields
        Use Hamiltonian_main, only: ham, Ndim, N_FL, N_FL_eff, N_SUN, Op_V, Calc_Fl_map, reconstruction_needed
        Use Fields_mod, only: Field_Phi, Field_Gama
        Use MyMats, only: Det
        Implicit none
        Type(local_update_t), intent(inout) :: work
        Type(Fields), intent(in) :: nsigma
        Complex (Kind=Kind(0.d0)), INTENT(IN)  :: GR(Ndim,Ndim, N_FL)
        Integer                  , INTENT(IN)  :: N_op, Nt
        Complex (Kind=Kind(0.d0)), INTENT(IN)  :: Hs_new, Prev_Ratiotot
        Complex (Kind=Kind(0.d0)), INTENT(OUT) :: Ratiotot

        Complex (Kind=Kind(0.d0)) :: Ratio_fl(N_FL), Z1
        Integer ::  i, m, nf, nf_eff, Op_dim, op_dim_nf, t_new
        Complex (Kind=Kind(0.d0)) :: Z, D_Mat, myexp, s1, s2, g_loc


        op_dim=Op_V(n_op,Calc_FL_map(1))%N_non_zero
        Do nf_eff = 2,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           if (op_dim<Op_V(n_op,nf)%N_non_zero) op_dim=Op_V(n_op,nf)%N_non_zero
        Enddo

        if (op_dim > 0) then
           if (allocated(work%std_Mat)) then
              if (size(work%std_Mat,1) /= op_dim) deallocate(work%std_Mat)
           endif
           if (.not. allocated(work%std_Mat)) Allocate ( work%std_Mat(Op_dim,Op_Dim) )
           if (allocated(work%std_Delta)) then
              if (size(work%std_Delta,1) < op_dim .or. size(work%std_Delta,2) < N_FL_eff) deallocate(work%std_Delta)
           endif
           if (.not. allocated(work%std_Delta)) Allocate ( work%std_Delta(Op_dim,N_FL_eff) )
        endif

        ! Compute the ratio
        nf = 1
        t_new = Op_V(n_op,nf)%Type   ! the type of the proposed field: Phi and Gama of Hs_new without a Fields object
        Do nf_eff = 1,N_FL_eff
           nf=Calc_Fl_map(nf_eff)
           g_loc = Op_V(n_op,nf)%g
           if (op_v(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
           Z1 = g_loc * ( Field_Phi(t_new,Hs_new) -  nsigma%Phi(n_op,nt) )
           op_dim_nf = Op_V(n_op,nf)%N_non_zero
           Do m = 1,op_dim_nf
              myexp = exp( Z1* Op_V(n_op,nf)%E(m) )
              Z = myexp - 1.d0
              work%std_Delta(m,nf_eff) = Z
              do i = 1,op_dim_nf
                 work%std_Mat(i,m) = - Z * GR( Op_V(n_op,nf)%P(i), Op_V(n_op,nf)%P(m),nf )
              Enddo
              work%std_Mat(m,m) = myexp + work%std_Mat(m,m)
           Enddo
           If (op_dim_nf == 0 ) then
              D_mat = 1.0d0
           elseIf (op_dim_nf == 1 ) then
              D_mat = work%std_Mat(1,1)
           elseif (op_dim_nf == 2 ) then
              s1 = work%std_Mat(1,1)*work%std_Mat(2,2)
              s2 = work%std_Mat(2,1)*work%std_Mat(1,2)
              If (Abs(s1) > Abs(s2)) then
                D_mat = s1*(1.D0 - s2/s1)
              else
                D_mat = s2*(s1/s2 - 1.D0)
              Endif
           else
              D_mat = Det(work%std_Mat,op_dim_nf)
           endif
           Ratio_fl(nf) =  D_Mat * exp( Z1*Op_V(n_op,nf)%alpha )
        Enddo

        !call reconstruct weight subroutine to fill the non-calculated blocks
        if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Ratio_fl)

        Ratiotot = Product(Ratio_fl)
        nf = 1
        Ratiotot = (Ratiotot**dble(N_SUN)) * Field_Gama(t_new,Hs_new)/nsigma%Gama(n_op,nt)
        Ratiotot = Ratiotot * Prev_Ratiotot

      end Subroutine Std_ratio
"""

STAND_INS = r"""
module walker_report_mod
  implicit none
  type walker_report_t
     integer :: unused = 0
  end type walker_report_t
end module walker_report_mod

module replay_mod
  use iso_fortran_env, only: int64
  use walker_report_mod, only: walker_report_t
  implicit none
  integer :: replay_mode = 0
  integer, parameter :: REPLAY_LOCAL = 1
contains
  subroutine Replay_decision(report, site, weight, r, position)
    type(walker_report_t), intent(inout) :: report
    integer, intent(in) :: site
    real(kind(0.d0)), intent(in) :: weight
    real(kind(0.d0)), intent(inout) :: r
    integer(int64), intent(in) :: position
    report%unused = site
    if (weight > 0.d0 .and. position < 0) r = 0.d0
  end subroutine Replay_decision
end module replay_mod

module field_state_mod
  implicit none
  type local_update_t
     complex(kind(0.d0)), allocatable :: std_Mat(:,:), std_Delta(:,:)
  end type local_update_t
end module field_state_mod

module Fields_mod
  implicit none
  type Fields
     complex(kind(0.d0)) :: Phi(1,1)
     real(kind(0.d0)) :: Gama(1,1)
  end type Fields
  real(kind(0.d0)) :: gama_new
contains
  complex(kind(0.d0)) function Field_Phi(t, f)
    integer, intent(in) :: t
    complex(kind(0.d0)), intent(in) :: f
    Field_Phi = f*t
  end function Field_Phi
  real(kind(0.d0)) function Field_Gama(t, f)
    integer, intent(in) :: t
    complex(kind(0.d0)), intent(in) :: f
    Field_Gama = gama_new
    if (t == 0) Field_Gama = real(f)
  end function Field_Gama
end module Fields_mod

module MyMats
  implicit none
contains
  complex(kind(0.d0)) function Det(a, n)
    integer, intent(in) :: n
    complex(kind(0.d0)), intent(in) :: a(n,n)
    Det = a(1,1)
  end function Det
end module MyMats

module Hamiltonian_main
  use Fields_mod, only: Fields
  implicit none
  integer, parameter :: MAX_FL = 4, Ndim = 3
  integer :: N_FL = 1, N_FL_eff = 1, N_SUN = 1
  integer :: Calc_Fl_map(MAX_FL) = [1, 2, 3, 4]
  logical, parameter :: reconstruction_needed = .true.
  type Operator
     integer :: N_non_zero = 0, Type = 1, P(2) = [1, 2]
     complex(kind(0.d0)) :: g, alpha
     complex(kind(0.d0)), allocatable :: g_t(:)
     real(kind(0.d0)) :: E(2)
   contains
     procedure :: get_g_t_alloc
  end type Operator
  type model_t
   contains
     procedure :: weight_reconstruction
  end type model_t
  type(model_t) :: ham
  type(Operator) :: Op_V(1,MAX_FL)
  ! the flavour ratios: read by the driver, or put in by it (plant)
  logical :: plant = .false.
  complex(kind(0.d0)) :: seen(MAX_FL)
contains
  logical function get_g_t_alloc(this)
    class(Operator), intent(in) :: this
    get_g_t_alloc = allocated(this%g_t)
  end function get_g_t_alloc
  subroutine weight_reconstruction(this, nsigma, ratio_fl)
    class(model_t), intent(in) :: this
    type(Fields), intent(in) :: nsigma
    complex(kind(0.d0)), intent(inout) :: ratio_fl(:)
    if (plant) then
       ratio_fl = seen(1:size(ratio_fl))
    else
       seen(1:size(ratio_fl)) = ratio_fl
    endif
    if (.not. same_type_as(this, ham)) ratio_fl(1) = nsigma%Phi(1,1)
  end subroutine weight_reconstruction
end module Hamiltonian_main
"""

CONTROL_COUNT = r"""
module Control
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: stops = 0
contains
  logical function Control_Is_Finite(x)
    real(kind(0.d0)), intent(in) :: x
    Control_Is_Finite = ieee_is_finite(x)
  end function Control_Is_Finite
  subroutine Control_Fail_Phase(z, cause)
    complex(kind(0.d0)), intent(in) :: z
    character(len=*), intent(in) :: cause
    if (abs(z) >= 0.d0 .and. index(cause, '#526') > 0) stops = stops + 1
  end subroutine Control_Fail_Phase
end module Control
"""

# with Control_Fail_Phase and Control_Is_Finite of control_mod.F90 behind the contains
CONTROL_REAL = r"""
module runtime_error_mod
  implicit none
  integer, parameter :: ERROR_GENERIC = 1
contains
  subroutine Terminate_on_error(code, file, line)
    integer, intent(in) :: code, line
    character(len=*), intent(in) :: file
    if (code + line > 0 .and. len(file) >= 0) stop 1
  end subroutine Terminate_on_error
end module runtime_error_mod
module Control
  use iso_fortran_env, only: error_unit, int64
  implicit none
  integer :: igroup = 0, Irank_g = 0
  logical :: mpi_enabled = .false.
contains
  function Tempering_folder(i) result(name)
    integer, intent(in) :: i
    character(len=2) :: name
    name = "./"
    if (i /= 0) stop 2
  end function Tempering_folder
%s
end module Control
"""

# one accepted move with the ratio of the command line
ONE_MOVE = r"""
program one_move
  use walker_report_mod, only: walker_report_t
  use iso_fortran_env, only: int64
  use head_code, only: Final_decide
  implicit none
  type(walker_report_t) :: report
  complex(kind(0.d0)) :: phase, ratio
  real(kind(0.d0)) :: weight, v(2)
  logical :: toggle
  character(len=40) :: arg
  integer :: i
  do i = 1, 2
     call get_command_argument(i, arg)
     read(arg,*) v(i)
  enddo
  phase = (0.6d0, -0.8d0)
  ratio = cmplx(v(1), v(2), kind(0.d0))
  call Final_decide(report, 1_int64, phase, ratio, 1.d0, 1.d0, 0.5d0, weight, toggle)
  write(*,*) 'went on ', toggle, phase
end program one_move
"""

DRIVER = r"""
! argument 1: all = every bit of every row; regular = 1e-14, the decisions, and NaN in the same places; other = as regular, but
! only finite or not (compilers whose complex product keeps an infinite part differ in which part of a lost number is NaN)
program driver
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
  use field_state_mod, only: local_update_t
  use Fields_mod, only: Fields, gama_new
  use Hamiltonian_main, only: N_FL, N_FL_eff, N_SUN, Op_V, Ndim, MAX_FL, plant, seen
  use walker_report_mod, only: walker_report_t
  use old_code, only: old_decide => Final_decide, old_ratio => Std_ratio
  use head_code, only: head_decide => Final_decide, head_ratio => Std_ratio
  use Control, only: stops
  use vertex_rules_mod
  implicit none
  integer, parameter :: dp = kind(0.d0), N_ROWS = 40000, NV = 27, NP = 15, ND = 7
  type(local_update_t) :: work
  type(Fields) :: nsigma
  type(walker_report_t) :: report
  integer(int64) :: seed = 20261225_int64
  character(len=16) :: mode
  logical :: strict
  integer :: i, j, k, l, m, nf
  integer :: n_acc = 0, rows = 0, bad_ratio(2) = 0, bad_weight(2) = 0, bad_decide(2) = 0, bad_phase(2) = 0
  integer :: lost(2) = 0, nonfinite(4) = 0, finite_now(3) = 0
  real(dp) :: largest(3) = 0.d0, v(NV), p(NP), d(ND), nan, inf
  complex(dp) :: G(Ndim,Ndim,MAX_FL), hs, prev, ro, rh
  ! the row under test: set by decisions, judged by verdict
  complex(dp) :: ph_old, ph_row, rt_row
  real(dp) :: w_old, w_new
  logical :: a_old, a_new, reg
  integer :: n_stop(4) = 0, small_wrong = 0, power_rows = 0, before

  call get_command_argument(1, mode)
  strict = mode == 'all'
  nan = ieee_value(nan, ieee_quiet_nan)
  inf = ieee_value(inf, ieee_positive_inf)

  do i = 1, N_ROWS
     N_FL = 1 + mod(i, MAX_FL)
     N_FL_eff = N_FL
     N_SUN = 1 + mod(i/MAX_FL, 4)
     plant = mod(i, 7) == 0
     do nf = 1, N_FL
        Op_V(1,nf)%N_non_zero = mod(i/16, 3)
        Op_V(1,nf)%g = 0.3d0*polar(0.5d0)
        Op_V(1,nf)%alpha = polar(0.5d0)
        Op_V(1,nf)%E = [uniform(), -uniform()]
        do l = 1, Ndim
           do m = 1, Ndim
              G(m,l,nf) = polar(1.d0)
           enddo
        enddo
        seen(nf) = polar(0.d0)*10.d0**(60.d0*uniform() - 30.d0)
     enddo
     hs = 1.d0
     nsigma%Phi = -1.d0
     nsigma%Gama = 1.d0
     gama_new = 1.d0
     if (mod(i, 2) == 0) then
        nsigma%Gama = 1.d0 + sqrt(6.d0)/3.d0
        gama_new = 1.d0 - sqrt(6.d0)/3.d0
     endif
     prev = 1.d0
     if (mod(i, 3) == 0) prev = polar(0.5d0)
     call ratios(ro)
     call decisions(ro, polar(0.d0), exp(uniform() - 0.5d0), exp(uniform() - 0.5d0), uniform(), .true.)
     rh = polar(0.d0)
     call decisions(rh, polar(0.d0), 1.d0, 1.d0, uniform(), .true.)
     call decisions(cmplx(real(rh), 0.d0, dp), (1.d0, 0.d0), 1.d0, 1.d0, uniform(), .true.)
     ! a draw at the weight is a rejection, the number below it an acceptance
     ro = rh
     hs = polar(0.d0)
     if (strict) then
        call decisions(ro, hs, 1.d0, 1.d0, abs(real(hs*ro, dp)/real(hs, dp)), .true.)
        call decisions(ro, hs, 1.d0, 1.d0, nearest(abs(real(hs*ro, dp)/real(hs, dp)), -1.d0), .true.)
     endif
  enddo
  write(*,'(A,I0,A,I0)') 'random rows ', rows, ' accepted ', n_acc
  if (n_acc < rows/10 .or. n_acc > 9*(rows/10)) stop 3

  ! special values: decisions, then ratios
  v = [0.d0, -0.d0, 1.d0, -1.d0, 0.7d0, 1.d-170, -1.d-170, 1.d-200, 1.d-300, tiny(1.d0)/8, 1.d150, 1.d160, -1.d160, 1.d300, &
       & huge(1.d0), inf, -inf, nan, 1.d-155, &
       & 1.2d154, 1.4d154, -9.d153, 1.6d154, 1.6d-154, 1.4d-154, 2.5d-162, 1.5d-162]
  p = [0.d0, -0.d0, 1.d0, -1.d0, 0.6d0, -0.8d0, 1.d-17, -1.d-17, 1.d-160, inf, nan, 1.d-320, 1.d-300, 0.28d0, 0.96d0]
  d = [0.d0, 0.3d0, nearest(1.d0, -1.d0), -huge(1.d0), huge(1.d0), 1.d-200, tiny(1.d0)]
  do i = 1, NV
     do j = 1, NV
        do k = 1, NP
           do l = 1, NP
              do m = 1, ND
                 call decisions(cmplx(v(i), v(j), dp), cmplx(p(k), p(l), dp), 1.d0, 1.d0, d(m), .false.)
              enddo
              call decisions(cmplx(v(i), v(j), dp), cmplx(p(k), p(l), dp), 0.d0, 1.d0, 0.3d0, .false.)
              call decisions(cmplx(v(i), v(j), dp), cmplx(p(k), p(l), dp), inf, 1.d0, 0.3d0, .false.)
              call decisions(cmplx(v(i), v(j), dp), cmplx(p(k), p(l), dp), nan, 1.d0, 0.3d0, .false.)
           enddo
        enddo
     enddo
  enddo
  plant = .true.
  hs = 1.d0
  do i = 1, NV
     do j = 1, NV
        do N_FL = 1, MAX_FL
           N_FL_eff = N_FL
           do N_SUN = 1, 4
              do k = 1, MAX_FL
                 seen = [(1.d0, 0.d0), (0.6d0, -0.8d0), (-1.d0, 0.d0), (0.d0, 1.d0)]
                 seen(k) = cmplx(v(i), v(j), dp)
                 prev = 1.d0
                 call ratios(ro)
                 prev = (0.8d0, 0.6d0)
                 call ratios(ro)
              enddo
           enddo
        enddo
     enddo
  enddo
  write(*,'(A,I0)') 'rows ', rows
  write(*,'(4(A,I0))') 'old against rule: ratio ', bad_ratio(1), ' weight ', bad_weight(1), ' decision ', bad_decide(1), &
       & ' phase ', bad_phase(1)
  write(*,'(4(A,I0))') 'old against head: ratio ', bad_ratio(2), ' weight ', bad_weight(2), ' decision ', bad_decide(2), &
       & ' phase ', bad_phase(2)
  write(*,'(3(A,ES9.2))') 'largest deviation: ratio ', largest(1), ' weight ', largest(2), ' phase ', largest(3)
  write(*,'(5(A,I0))') 'finite phase lost: rule ', lost(1), ' head ', lost(2), '; old phase not finite, not compared: |R| huge ', &
       & nonfinite(1), ', |R| tiny ', nonfinite(2), ', no unit phase given, or ratio zero, Inf or NaN ', nonfinite(4)
  write(*,'(2(A,I0))') 'of these finite now: |R| huge ', finite_now(1), ', |R| tiny ', finite_now(2)
  write(*,'(4(A,I0))') '|R| tiny, old phase finite and wrong ', small_wrong, '; ratio rows beyond 1e-10 ... 1e10 ', power_rows, &
       & '; old phase not finite for a normal ratio ', nonfinite(3)
  write(*,'(4(A,I0))') 'guard of Final_decide: |R| huge ', n_stop(1), ', |R| tiny ', n_stop(2), ', normal ratio ', n_stop(3), &
       & ', no unit phase given ', n_stop(4)
  if (strict) write(*,'(A)') 'limits: none, every row bit for bit'
  if (.not. strict) write(*,'(A)') 'limits: 1e-14; ratio only for 1e-10 < |R| < 1e10; phase only for a finite old phase and not for ' // &
       & '|R| < 1e-145 (tiny); huge means |R| > 1.3e154'
  if (sum(bad_ratio) + sum(bad_weight) + sum(bad_decide) + sum(bad_phase) + sum(lost) + n_stop(3) + nonfinite(3) > 0) stop 1

contains

  real(dp) function uniform()
    seed = mod(seed*16807_int64, 2147483647_int64)
    uniform = dble(seed)/2147483647.d0
  end function uniform

  complex(dp) function polar(spread)
    real(dp), intent(in) :: spread
    real(dp) :: angle, r
    angle = 2.d0*acos(-1.d0)*uniform()
    r = exp(spread*(2.d0*uniform() - 1.d0))
    polar = cmplx(r*cos(angle), r*sin(angle), dp)
  end function polar

  logical function same(a, b)
    real(dp), intent(in) :: a, b
    same = transfer(a, 1_int64) == transfer(b, 1_int64) .or. (ieee_is_nan(a) .and. ieee_is_nan(b))
  end function same

  ! counts a difference; regular: the value must agree to 1e-14, otherwise only NaN or not
  subroutine check(a, b, regular, bad, big)
    complex(dp), intent(in) :: a, b
    logical, intent(in) :: regular
    integer, intent(inout) :: bad
    real(dp), intent(inout) :: big
    real(dp) :: x
    logical :: wrong
    if (strict) then
       wrong = .not. (same(real(a), real(b)) .and. same(aimag(a), aimag(b)))
    else if (regular) then
       wrong = .not. abs(a - b) <= 1.d-14*abs(a)
    else
       wrong = finite(a) .neqv. finite(b)
       if (mode == 'regular') wrong = wrong .or. (ieee_is_nan(real(a)) .neqv. ieee_is_nan(real(b))) .or. &
            & (ieee_is_nan(aimag(a)) .neqv. ieee_is_nan(aimag(b)))
    endif
    if (regular) then
       x = abs(a - b)/abs(a)
       if (x > big) big = x
    endif
    if (wrong) then
       bad = bad + 1
       if (bad <= 5) write(*,*) 'differs: ', a, b, ' row ', rows
    endif
  end subroutine check

  ! The new phase. Strict: every bit. Production flags: where the old phase is finite, the new one is finite and agrees to
  ! 1e-14. Where the old one is not, there is no number to agree with: such rows are counted by class (issue 526, part 2).
  subroutine check_phase(which, phase_new)
    integer, intent(in) :: which
    complex(dp), intent(in) :: phase_new
    integer :: class
    if (strict) then
       call check(ph_old, phase_new, reg, bad_phase(which), largest(3))
    else if (finite(ph_old)) then
       if (.not. finite(phase_new)) then
          lost(which) = lost(which) + 1
          if (lost(which) <= 5) write(*,*) 'finite before, not now: ', ph_old, phase_new, ' ratio ', rt_row
       else if (rt_row /= (0.d0, 0.d0) .and. abs(rt_row) < 1.d-145) then
          if (which == 2 .and. abs(ph_old - phase_new) > 1.d-14*abs(ph_old)) small_wrong = small_wrong + 1
       else if (abs(ph_old - phase_new) > 1.d-14*max(abs(ph_old), tiny(1.d0))) then
          bad_phase(which) = bad_phase(which) + 1
          if (bad_phase(which) <= 5) write(*,*) 'phase ', ph_row, ph_old, phase_new, ' ratio ', rt_row
       else if (ph_old /= phase_new) then
          largest(3) = max(largest(3), abs(ph_old - phase_new)/max(abs(ph_old), tiny(1.d0)))
       endif
    else if (which == 2) then
       class = 4                                       ! no unit phase given, ratio not finite or zero
       if (abs(abs(ph_row) - 1.d0) < 1.d-2 .and. finite(rt_row)) then
          class = 3                                    ! must stay empty
          if (abs(rt_row) > 1.3d154) class = 1
          if (abs(rt_row) < 1.d-145) class = 2
          if (rt_row == (0.d0, 0.d0)) class = 4
       endif
       if (finite(phase_new) .and. class < 4) finite_now(class) = finite_now(class) + 1
       nonfinite(class) = nonfinite(class) + 1
    endif
  end subroutine check_phase

  logical function finite(z)
    complex(dp), intent(in) :: z
    finite = ieee_is_finite(real(z)) .and. ieee_is_finite(aimag(z))
  end function finite

  subroutine ratios(r_old)
    complex(dp), intent(out) :: r_old
    complex(dp) :: r_head
    real(dp) :: re, im, size2
    integer :: f
    rows = rows + 1
    call old_ratio(work, nsigma, G(:,:,1:N_FL), 1, 1, hs, prev, r_old)
    call head_ratio(work, nsigma, G(:,:,1:N_FL), 1, 1, hs, prev, r_head)
    re = 1.d0; im = 0.d0
    do f = 1, N_FL
       call Rule_ratio_product(real(seen(f)), aimag(seen(f)), re, im)
    enddo
    call Rule_ratio_power_host(N_SUN, re, im)
    call Rule_ratio_field(gama_new, nsigma%Gama(1,1), real(prev), aimag(prev), re, im)
    size2 = abs(r_old)
    reg = size2 > 1.d-10 .and. size2 < 1.d10 .and. all(abs(seen(1:N_FL)) > 1.d-70) .and. all(abs(seen(1:N_FL)) < 1.d70)
    if (.not. reg) power_rows = power_rows + 1
    call check(r_old, cmplx(re, im, dp), reg, bad_ratio(1), largest(1))
    call check(r_old, r_head, reg, bad_ratio(2), largest(1))
  end subroutine ratios

  subroutine decisions(rt, ph, s0, t0, draw, count_it)
    complex(dp), intent(in) :: rt, ph
    real(dp), intent(in) :: s0, t0, draw
    logical, intent(in) :: count_it
    complex(dp) :: ph_new
    real(dp) :: re, im, size2
    integer :: k_stop
    rows = rows + 1
    size2 = abs(rt)
    reg = size2 > 1.d-150 .and. size2 < 1.d150 .and. ieee_is_finite(abs(ph)) .and. abs(real(ph)) > 1.d-150 .and. s0 > 0.d0 &
         & .and. ieee_is_finite(s0)
    ph_row = ph
    rt_row = rt
    ph_old = ph
    call old_decide(report, 1_int64, ph_old, rt, s0, t0, draw, w_old, a_old)
    if (count_it .and. a_old) n_acc = n_acc + 1

    call Rule_weight(s0, t0, real(ph), aimag(ph), real(rt), aimag(rt), w_new)
    call Rule_decide(w_new, draw, a_new)
    re = real(ph); im = aimag(ph)
    if (a_new) call Rule_phase(real(rt), aimag(rt), re, im)
    call verdict(1, cmplx(re, im, dp))

    ph_new = ph
    before = stops
    call head_decide(report, 1_int64, ph_new, rt, s0, t0, draw, w_new, a_new)
    if (stops > before) then
       k_stop = 3
       if (abs(rt) > 1.3d154) k_stop = 1
       if (abs(rt) < 1.d-145) k_stop = 2
       if (abs(abs(ph) - 1.d0) > 1.d-2) k_stop = 4     ! no phase was given
       n_stop(k_stop) = n_stop(k_stop) + 1
    endif
    call verdict(2, ph_new)
  end subroutine decisions

  subroutine verdict(which, phase_new)
    integer, intent(in) :: which
    complex(dp), intent(in) :: phase_new
    call check(cmplx(w_old, 0.d0, dp), cmplx(w_new, 0.d0, dp), reg .and. w_old > 1.d-300, bad_weight(which), largest(2))
    if (a_old .neqv. a_new) then
       bad_decide(which) = bad_decide(which) + 1
       if (bad_decide(which) <= 5) write(*,*) 'decision ', which, a_old, a_new, w_old, w_new, ' row ', rows
    else
       call check_phase(which, phase_new)
    endif
  end subroutine verdict
end program driver
"""


def routine(text, name):
    """one procedure of a Fortran source, from its first to its last line"""
    found = re.search(r"^ *(?:subroutine|logical function) %s\b.*?^ *end (?:subroutine|function) %s\b[^\n]*\n" % (name, name),
                      text, re.I | re.M | re.S)
    if not found:
        raise AssertionError("no subroutine %s" % name)
    return found.group(0)


def flags(version):
    """strict floating-point flags by the first line of `compiler --version`; GNU: bitwise"""
    if re.search(r"GNU Fortran|GCC", version):
        return True, ["-O2", "-fno-fast-math", "-ffp-contract=off", "-ffree-line-length-none"]
    if "ifx" in version or "IFX" in version:
        return False, ["-O2", "-fp-model=strict", "-no-fma"]
    if "ifort" in version or "IFORT" in version:
        return False, ["-O2", "-fp-model", "strict", "-no-fma"]
    if re.search(r"flang", version, re.I):
        return False, ["-O2", "-fno-fast-math", "-ffp-contract=off"]
    return False, ["-O2", "-Kieee", "-Mnofma"]


PRODUCTION = ["-O3", "-ffast-math", "-ffree-line-length-none", "-fopenmp"]


class VertexRules(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, path, text):
        p = os.path.join(self.root, path)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as f:
            f.write(text)

    def run_main(self, *args):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            rc = chk.main([*args, self.root])
        return rc, out.getvalue()

    def test_fortran_copies(self):
        self.write("Prog/a_mod.F90", FORTRAN)
        self.assertEqual([c[1:] for c in chk.copies(self.root)],
                         [(1, "weight"), (3, "decision"), (4, "phase"), (5, "decision")])

    def test_cxx_copies(self):
        self.write("Libraries/accelerate/backends/shared/b.h", CXX)
        self.assertEqual([c[1:] for c in chk.copies(self.root)], [(1, "weight"), (2, "decision"), (3, "phase")])

    def test_reversed_comparison_and_power(self):
        self.write("Prog/a_mod.F90", REVERSED)
        self.write("Prog/b_mod.F90", POWER)
        self.assertEqual(chk.copies(self.root), [("Prog/a_mod.F90", 1, "decision"), ("Prog/a_mod.F90", 2, "decision"),
                                                 ("Prog/b_mod.F90", 1, "power"), ("Prog/b_mod.F90", 3, "power"),
                                                 ("Prog/b_mod.F90", 4, "power")])

    def test_other_forms_of_phase_and_weight(self):
        self.write("Prog/a_mod.F90", OTHER_FORMS)
        self.assertEqual([c[1:] for c in chk.copies(self.root)], [(1, "phase"), (2, "phase"), (3, "weight"), (4, "weight")])
        self.write(chk.DETERMINANT + "b_mod.F90", "        PHASE = PHASE * Z/ABS(Z)\n        Z = Z**N_SUN\n")
        self.assertEqual([c[1:] for c in chk.copies(self.root) if c[0].startswith(chk.DETERMINANT)], [(2, "power")])

    def test_order_of_the_terms(self):
        """the order that fuses the same product as the native complex operation (see the rule file): not to be tidied"""
        with open(os.path.join(ROOT, chk.RULE_FILE)) as f:
            text = f.read()
        for line in ("RULE_LET(fl_im, det_im*ex_re + det_re*ex_im)", "RULE_LET(t_im, rt_im*fl_re + rt_re*fl_im)",
                     "RULE_LET(t_im, ph_im*rt_re + ph_re*rt_im)", "RULE_LET(rt_im, fl_re*prev_im + fl_im*prev_re)"):
            self.assertEqual(text.count(line), 1, line)

    def test_rule_file_and_callers_are_clean(self):
        self.write(chk.RULE_FILE, "  RULE_LET(accept, weight > draw)\n")
        self.write("Prog/a_mod.F90", CLEAN)
        self.assertEqual(chk.copies(self.root), [])
        self.assertEqual(self.run_main("--strict")[0], 0)

    def test_only_strict_fails(self):
        self.write("Prog/a_mod.F90", FORTRAN)
        rc, text = self.run_main()
        self.assertEqual(rc, 0)
        self.assertIn("Prog/a_mod.F90:3: decision", text)
        self.assertEqual(self.run_main("--strict")[0], 1)

    def test_a_copy_in_a_finished_file_fails(self):
        self.assertIn(CALLER, chk.FINISHED)
        for text in FORTRAN.splitlines()[2:4] + POWER.splitlines()[:1] + POWER.splitlines()[2:] + OTHER_FORMS.splitlines()[:4]:
            self.write(CALLER, text + "\n")
            self.assertEqual(self.run_main()[0], 1, text)

    def test_report_on_the_repository(self):
        self.assertEqual(chk.main([]), 0)


class DecisionCode(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fc = (os.environ.get("ALF_FC") or "gfortran").split()
        if not shutil.which(cls.fc[0]):
            raise unittest.SkipTest("no Fortran compiler: %s" % cls.fc[0])
        done = subprocess.run(cls.fc + ["--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        cls.bitwise, cls.strict = flags(done.stdout)
        with open(os.path.join(ROOT, CALLER)) as f:
            cls.head = f.read()

    def build(self, d, code_flags, control, *drivers):
        """in folder d: the stand-ins, `control`, the rule module, the old and the present routines, and the driver programs;
        the code under test with code_flags, the rest with strict flags; linked with code_flags, as ALF is"""
        def wrap(name, body):
            return "module %s\n  implicit none\ncontains\n%s\nend module %s\n" % (name, body, name)
        with open(os.path.join(ROOT, "Libraries/common/vertex_rules_mod.F90")) as f:
            rules = f.read()
        shutil.copy(os.path.join(ROOT, chk.RULE_FILE), d)
        common = [("stand_ins", STAND_INS, self.strict), ("control", control, self.strict),
                  ("vertex_rules_mod", rules, code_flags), ("old_code", wrap("old_code", OLD_CODE), code_flags),
                  ("head_code", wrap("head_code", "\n".join(routine(self.head, r) for r in ROUTINES)), code_flags)]
        for name, text, opt in common + [(n, t, self.strict) for n, t in drivers]:
            with open(os.path.join(d, name + ".F90"), "w") as f:
                f.write(text)
            self.compile(opt + ["-c", name + ".F90"], d)
        for name, _ in drivers:
            self.compile(code_flags + ["-o", name + ".out", name + ".o"] + [c[0] + ".o" for c in common], d)

    def compile(self, args, d):
        done = subprocess.run(self.fc + args, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        self.assertEqual(done.returncode, 0, "%s: %s" % (" ".join(args), done.stdout[-3000:]))

    def build_and_run(self, code_flags, mode):
        with tempfile.TemporaryDirectory() as d:
            self.build(d, code_flags, CONTROL_COUNT, ("driver", DRIVER))
            done = subprocess.run(["./driver.out", mode], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                  check=False)
        print("%s\n%s" % (" ".join(self.fc + code_flags), done.stdout))
        return done.returncode, done.stdout

    def test_old_code_is_that_of_the_commit(self):
        done = subprocess.run(["git", "-C", ROOT, "show", "%s:%s" % (OLD_COMMIT, CALLER)], stdout=subprocess.PIPE,
                              stderr=subprocess.DEVNULL, text=True, check=False)
        if done.returncode:
            self.skipTest("commit %s is not in this checkout" % OLD_COMMIT[:8])
        self.assertEqual("\n" + "\n".join(routine(done.stdout, r) for r in ROUTINES), OLD_CODE)

    def test_strict_flags(self):
        rc, text = self.build_and_run(self.strict, "all" if self.bitwise else "other")
        self.assertEqual(rc, 0, text)

    def test_production_flags(self):
        if not self.bitwise:
            self.skipTest("GNU only")
        rc, text = self.build_and_run(PRODUCTION, "regular")
        self.assertEqual(rc, 0, text)
        self.assertRegex(text, r"guard of Final_decide: \|R\| huge [1-9]")

    def test_huge_ratio_stops_the_run(self):
        """|R|**2 overflows: the phase has no modulus, ALF must stop with a message and not go on (issue #526)"""
        with open(os.path.join(ROOT, "Prog/montecarlo/control_mod.F90")) as f:
            text = f.read()
        control = CONTROL_REAL % "\n".join(routine(text, r) for r in ("Control_Is_Finite", "Control_Fail_Phase"))
        for opt in [self.strict] + ([PRODUCTION] if self.bitwise else []):
            with tempfile.TemporaryDirectory() as d:
                self.build(d, opt, control, ("one_move", ONE_MOVE))

                def move(*ratio, d=d):
                    done = subprocess.run(["./one_move.out", *ratio], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                          text=True, check=False)
                    print("%s: R = %s: rc %d: %s" % (opt[1], ratio, done.returncode, done.stdout.strip()[:300]))
                    return done.returncode, " ".join(done.stdout.split())
                for size in ("1.d160", "1.d300"):
                    # real ratio: the phase is (0,0) with every set of flags
                    rc, out = move(size, "0.d0")
                    self.assertEqual(rc, 1, out)
                    self.assertIn("issue #526", out)
                    self.assertIn("Determinant phase is NaN or has |phase| /= 1", out)
                    with open(os.path.join(d, "info")) as f:
                        self.assertIn("issue #526", f.read())
                    # complex ratio: production flags as above; strict flags give NaN, which Control_PrecisionP stops
                    rc, out = move(size, size)
                    if opt is PRODUCTION:
                        self.assertEqual(rc, 1, out)
                        self.assertIn("issue #526", out)
                    elif self.bitwise:
                        self.assertEqual(rc, 0, out)
                        self.assertRegex(out, r"went on T \(NaN,NaN\)")
                for ratio in (("1.d150", "1.d150"), ("0.9d0", "0.d0"), ("0.d0", "300.d0"), ("0.1d0", "0.d0")):
                    rc, out = move(*ratio)
                    self.assertEqual(rc, 0, out)

    def test_the_caller_uses_the_rule_file(self):
        """a rule broken on purpose must reach the decisions of upgrade_mod"""
        rc, text = self.build_and_run(self.strict + ["-DALF_MUTATE_ACCEPT", "-DALF_RULE_TEST_BUILD"], "regular" if self.bitwise else "other")
        self.assertEqual(rc, 1, text)
        self.assertRegex(text, r"old against head: ratio 0 weight 0 decision [1-9]")

    def test_device_branch_compiles(self):
        """the declare target branch of the rule module (ALF_GPU)"""
        if not self.bitwise:
            self.skipTest("GNU only: other compilers need their offload flags")
        rc, text = self.build_and_run(self.strict + ["-DALF_GPU", "-fopenmp"], "all")
        self.assertEqual(rc, 0, text)


if __name__ == "__main__":
    unittest.main()
