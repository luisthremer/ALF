#!/usr/bin/env python3
"""The shared rule file of the local update: its callers, and the copies that are left (luisthremer/ALF#407, #447, #498).

VertexRules    check_vertex_rules.py on small trees with planted copies, and on the repository.
DecisionCode   Final_decide and Std_ratio, compiled three ways and compared on one table of inputs:
                 old   the two routines as they stood at commit f23e023e, before they called the rule file. The text is
                       below, unchanged; where git has the commit the test compares the two;
                 head  the two routines cut out of Prog/montecarlo/update/local/upgrade_mod.F90 of this tree;
                 rule  the single procedures of Libraries/common/vertex_rules_mod.F90, called one after the other;
                 visit its sequences Rule_ratio_total_host and Rule_visit, one call each (#550).
               head and visit are also compared directly, without the old code: a change of the sequence in Final_decide alone,
               or in the rule file alone, fails (test_a_change_in_one_user_only_is_seen), also after `old` is retired.
               The modules around the routines (fields, vertex, report, replay) are small stand-ins.
               Compared: total ratio, weight, decision, new phase. Table: random rows (1 to 4 flavours, N_SUN 1 to 4, rank 0
               to 2), and a grid of special values (Re(phase) = 0, zero, vanishing, huge, infinite and NaN ratio and phase).
               GNU, strict flags: every bit of every row (ADR 0009, amendment). Other compilers with strict flags and GNU
               with production flags: every decision; the numbers to 1e-14, with these exceptions:
                 total ratio outside 1e-10 ... 1e10: R**dble(N_SUN) = exp(N_SUN log R) has itself an error of eps |log|, and two
                                evaluations differ by twice that: 1e-14 at |log| = 23. Accepted local moves of the strict
                                cases and of the seven models lie between 1e-6 and 4e2.
                 new phase: see check_phase in the driver. Every accepted phase is compared with the given phase times R/|R|, with R
                                scaled first, to 1e-14: for every finite R but zero, from the smallest to the largest number (issue
                                #550). A stop by the guard (issue #526) is right only for R zero or not finite and for a given
                                phase that is no unit phase. The bits of the old code are demanded for
                                3.1e-151 < |R| < 1.21e154 (see check_phase);
                                outside it lost the phase or digits. Planted faults show that this can fail.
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
    if (storage_size(z) > 0 .and. index(cause, '#526') > 0) stops = stops + 1   ! z may be NaN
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
  integer, parameter :: dp = kind(0.d0), N_ROWS = 40000, NV = 30, NP = 15, ND = 7
  type(local_update_t) :: work
  type(Fields) :: nsigma
  type(walker_report_t) :: report
  integer(int64) :: seed = 20261225_int64
  character(len=16) :: mode, mode2
  logical :: strict
  integer :: i, j, k, l, m, nf
  integer :: n_acc = 0, rows = 0, bad_ratio(3) = 0, bad_weight(3) = 0, bad_decide(3) = 0, bad_phase(3) = 0
  integer :: class(0:3,2,3) = 0, bad_class(3) = 0, apart(5) = 0, n_right(4) = 0, fault = 0
  integer :: no_old = 0, n_edge = 0, old_kept(3) = 0, digits_lost(3) = 0
  real(dp) :: smallest_step
  real(dp), volatile :: below_normal
  real(dp) :: largest(3) = 0.d0, v(NV), p(NP), d(ND), nan, inf
  complex(dp) :: G(Ndim,Ndim,MAX_FL), hs, prev, ro, rh
  ! the row under test: set by decisions, judged by verdict
  complex(dp) :: ph_old, ph_row, rt_row
  real(dp) :: w_old, w_new
  logical :: a_old, a_new, reg
  character(len=5), parameter :: NAME(3) = ['rule ', 'head ', 'visit']
  integer :: n_stop(4) = 0, power_rows = 0, before

  call get_command_argument(1, mode)
  strict = mode == 'all'
  ! argument 2: a planted fault, which the check must see (test_planted_faults_are_seen)
  call get_command_argument(2, mode2)
  if (mode2 /= ' ') read(mode2,*) fault
  ! the step between numbers near zero: the smallest normal number if smaller ones are flushed to zero
  below_normal = tiny(1.d0)
  below_normal = below_normal*0.5d0
  smallest_step = tiny(1.d0)
  if (below_normal > 0.d0) smallest_step = tiny(1.d0)*epsilon(1.d0)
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
       & 1.2d154, 1.4d154, -9.d153, 1.6d154, 1.6d-154, 1.4d-154, 2.5d-162, 1.5d-162, &
       & 1.d-147, 3.d-149, 4.d-151]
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
  do i = 1, 3
     write(*,'(3A,4(A,I0))') 'old against ', trim(NAME(i)), ':', ' ratio ', bad_ratio(i), ' weight ', bad_weight(i), &
          & ' decision ', bad_decide(i), ' phase ', bad_phase(i)
  enddo
  write(*,'(5(A,I0))') 'head against visit: ratio ', apart(1), ' weight ', apart(2), ' decision ', apart(3), ' phase ', apart(4), &
       & ' guard ', apart(5)
  write(*,'(3(A,ES9.2))') 'largest deviation: ratio ', largest(1), ' weight ', largest(2), ' phase ', largest(3)
  do i = 3, 1, -1
     do j = 1, 2
        write(*,'(4A,6(A,I0))') 'phase of ', trim(NAME(i)), ', given phase ', &
             & merge('of modulus 1:', 'other:       ', j == 1), ' rejected ', class(0,j,i), ', compared with old ', class(1,j,i), &
             & ', stopped ', class(2,j,i), ', old lost, new right ', class(3,j,i)
     enddo
     write(*,'(3A,I0)') 'phase of ', trim(NAME(i)), ': rows in all ', sum(class(:,:,i))
     write(*,'(3A,I0)') 'phase of ', trim(NAME(i)), ': WRONG ', bad_class(i)
  enddo
  write(*,'(4(A,I0))') 'stopped by the guard: |R| huge ', n_stop(1), ', |R| tiny ', n_stop(2), ', ordinary ', n_stop(3), &
       & ', R zero, Inf or NaN or no usable given phase ', n_stop(4)
  write(*,'(3(A,I0))') 'old lost, new right: |R| huge ', n_right(1), ', |R| tiny ', n_right(2), ', ordinary ', n_right(3)
  write(*,'(6(A,I0))') 'tiny |R|, old phase right: rows head ', old_kept(2), ', rule ', old_kept(1), ', visit ', old_kept(3), &
       & '; digits lost by the new code in these: head ', digits_lost(2), ', rule ', digits_lost(1), ', visit ', digits_lost(3)
  write(*,'(A,I0)') 'ratio rows beyond 1e-10 ... 1e10 ', power_rows
  if (strict) write(*,'(A)') 'limits: none, every row bit for bit; accepted phases for 3.1e-151 < |R| < 1.21e154'
  write(*,'(A,I0)') 'accepted rows with |R| outside 1e-145 ... 0.9e154: ', no_old
  if (strict) write(*,'(A,I0)') 'of these compared with every bit of the old code: ', n_edge
  if (.not. strict) write(*,'(A)') 'limits: 1e-14; ratio only for 1e-10 < |R| < 1e10; huge means |R| > 0.9e154, tiny |R| < 1e-145'
  if (sum(bad_ratio) + sum(bad_weight) + sum(bad_decide) + sum(bad_phase) + sum(bad_class) + sum(apart) > 0) stop 1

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

  ! The new phase (issues 526, 550). ref = the given phase times R/|R|, with R scaled first, compiled with strict flags; all limits
  ! are relative to the modulus of the given phase. A rejected row: the phase is unchanged in every bit, the guard is silent.
  ! Every accepted row with a finite R that is not zero and a usable given phase: equal to ref to 1e-14, whatever |R| and whatever
  ! the old code did. If the build flushes subnormal numbers to zero, a part of R below tiny is lost before any rule: + tiny/|R|.
  ! No digits may be lost for a tiny |R|, and a finite old phase stays finite there (until #550 the rule lost digits).
  ! Every other accepted row (R zero, Inf or NaN; a given phase that is not finite or vanishes): the guard stops.
  ! The guard stops exactly if the modulus of the new phase is outside its limits. With a given phase of modulus 1 that leaves
  ! three reasons for a stop: R zero, R not finite, given phase no unit phase.
  ! In addition strict GNU flags demand every bit of the old code for 3.1e-151 < |R| < 1.21e154, where it kept phase and digits.
  ! Below 1e-145 this leaves out rows in which a product of the given phase and R is subnormal or underflows: there the old code lost
  ! digits of a part of the phase below about 1e-157, and the rule file, which scales R first, does not.
  ! The other modes demand 1e-14 of the old value for 1e-145 < |R| < 0.9e154 where it kept the phase.
  ! Classes, for the count: 0 rejected, 1 right, as the old one, 2 stopped, 3 right, the old one had lost the phase or digits.
  subroutine check_phase(which, phase_new, stopped)
    integer, intent(in) :: which
    complex(dp), intent(in) :: phase_new
    logical, intent(in) :: stopped
    real(dp) :: m0, r, off
    complex(dp) :: ref
    logical :: normal, old_is_phase, wrong, gone, old_bits
    integer :: size_of_r, k, unit_given
    m0 = 0.d0
    if (finite(ph_row)) m0 = abs(ph_row)
    r = 0.d0
    if (finite(rt_row)) r = abs(rt_row)
    if (.not. finite(cmplx(r, 0.d0, dp))) r = huge(r)                                  ! both parts near the largest number
    if (smallest_step >= tiny(1.d0) .and. r < tiny(1.d0)) r = 0.d0                     ! read as zero
    normal = finite(rt_row) .and. r > 0.d0 .and. m0 > 1.d-290
    size_of_r = 3                                      ! ordinary
    if (r > 0.9d154) size_of_r = 1
    if (r < 1.d-145) size_of_r = 2
    old_bits = r > 3.1d-151 .and. r < 1.21d154
    if (size_of_r == 2) old_bits = old_bits .and. products_normal(ph_row, rt_row)
    if (strict .and. a_old .and. which == 3 .and. old_bits .and. size_of_r /= 3) n_edge = n_edge + 1
    if (strict .and. (.not. a_old .or. r <= 0.d0 .or. old_bits)) &
         & call check(ph_old, phase_new, reg, bad_phase(which), largest(3))
    if (.not. normal) size_of_r = 4                    ! zero, Inf, NaN, or no usable given phase
    unit_given = 2
    if (abs(m0 - 1.d0) < 1.d-10) unit_given = 1
    if (.not. a_old) then
       wrong = .not. (same(real(phase_new), real(ph_row)) .and. same(aimag(phase_new), aimag(ph_row))) .or. stopped
       class(0,unit_given,which) = class(0,unit_given,which) + 1
       if (wrong) call report_phase(which, phase_new, stopped)
       return
    endif
    gone = .not. modulus_kept(phase_new)
    wrong = .false.
    if (which >= 2) wrong = (stopped .neqv. gone) .and. .not. at_the_limit(phase_new)
    if (normal) then
       ref = scaled_phase(ph_row, rt_row)
       off = 0.d0
       if (smallest_step >= tiny(1.d0)) off = tiny(1.d0)/r
       wrong = wrong .or. .not. finite(phase_new) .or. (unit_given == 1 .and. gone)
       if (.not. wrong) wrong = .not. abs(phase_new - ref) <= (1.d-14 + off)*m0
       old_is_phase = finite(ph_old)
       if (old_is_phase) old_is_phase = abs(ph_old - ref) <= 1.d-13*m0
       if (which == 3 .and. size_of_r /= 3) no_old = no_old + 1
       if (size_of_r == 2 .and. old_is_phase) then
          old_kept(which) = old_kept(which) + 1
          if (wrong) digits_lost(which) = digits_lost(which) + 1
       endif
       if (old_is_phase .and. size_of_r == 3 .and. .not. wrong) then
          off = abs(ph_old - phase_new)/m0
          wrong = .not. off <= 1.d-14
          largest(3) = max(largest(3), off)
       endif
       k = 3
       if (old_is_phase) k = 1
       if (k == 3 .and. which == 2) n_right(size_of_r) = n_right(size_of_r) + 1
       if (gone) k = 2
    else
       k = 2
       wrong = wrong .or. .not. gone
       ! a vanishing given phase (below 1e-290) is no phase, but its product is still compared, if the old code kept it
       if (finite(ph_row) .and. finite(rt_row) .and. finite(ph_old) .and. m0 <= 1.d-290 .and. r >= 1.d-145) then
          if (abs(abs(ph_old) - m0) <= 1.d-13*max(m0, tiny(1.d0))) &
               & wrong = wrong .or. .not. abs(ph_old - phase_new) <= 1.d-14*max(abs(ph_old), tiny(1.d0))
       endif
    endif
    if (k == 2 .and. which == 2) n_stop(size_of_r) = n_stop(size_of_r) + 1
    class(k,unit_given,which) = class(k,unit_given,which) + 1
    if (wrong) call report_phase(which, phase_new, stopped)
  end subroutine check_phase

  subroutine report_phase(which, phase_new, stopped)
    integer, intent(in) :: which
    complex(dp), intent(in) :: phase_new
    logical, intent(in) :: stopped
    bad_class(which) = bad_class(which) + 1
    if (bad_class(which) <= 5) write(*,'(A,I2,4(A,2ES12.3E3),2(A,L2))') ' phase, wrong class: ', which, ' ratio', rt_row, &
         & ' given', ph_row, ' old', ph_old, ' new', phase_new, ' accepted', a_old, ' stopped', stopped
  end subroutine report_phase

  ! the limits of the guard
  logical function modulus_kept(z)
    complex(dp), intent(in) :: z
    modulus_kept = finite(z)
    if (modulus_kept) modulus_kept = abs(z)**2 >= 0.5d0 .and. abs(z)**2 <= 2.d0
  end function modulus_kept

  ! so near to a limit that the last digit of the squared modulus decides
  logical function at_the_limit(z)
    complex(dp), intent(in) :: z
    at_the_limit = .false.
    if (finite(z)) at_the_limit = min(abs(abs(z)**2 - 0.5d0), abs(abs(z)**2 - 2.d0)) < 1.d-12
  end function at_the_limit

  ! the four products of ph*r are zero because a factor is, or normal numbers
  logical function products_normal(ph, r)
    complex(dp), intent(in) :: ph, r
    real(dp) :: a(2), b(2)
    integer :: ia, ib
    a = [abs(real(ph)), abs(aimag(ph))]
    b = [abs(real(r)), abs(aimag(r))]
    products_normal = .true.
    do ia = 1, 2
       do ib = 1, 2
          if (min(a(ia), b(ib)) > 0.d0 .and. a(ia)*b(ib) < tiny(1.d0)) products_normal = .false.
       enddo
    enddo
  end function products_normal

  ! phase * R/|R| without |R|**2 leaving the range
  complex(dp) function scaled_phase(ph, r)
    complex(dp), intent(in) :: ph, r
    real(dp) :: s, x, y, m
    s = max(abs(real(r)), abs(aimag(r)))
    x = real(r)/s; y = aimag(r)/s
    m = sqrt(x*x + y*y)
    scaled_phase = cmplx((real(ph)*x - aimag(ph)*y)/m, (real(ph)*y + aimag(ph)*x)/m, dp)
  end function scaled_phase

  logical function finite(z)
    complex(dp), intent(in) :: z
    finite = ieee_is_finite(real(z)) .and. ieee_is_finite(aimag(z))
  end function finite

  subroutine ratios(r_old)
    complex(dp), intent(out) :: r_old
    complex(dp) :: r_head
    real(dp) :: re, im, size2, tot(2)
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
    ! the sequence as one unit
    tot = [1.d0, 0.d0]
    do f = 1, N_FL
       call Rule_ratio_product(real(seen(f)), aimag(seen(f)), tot(1), tot(2))
    enddo
    call Rule_ratio_total_host(N_SUN, gama_new, nsigma%Gama(1,1), real(prev), aimag(prev), tot(1), tot(2))
    call check(r_old, cmplx(tot(1), tot(2), dp), reg, bad_ratio(3), largest(1))
    call check(r_head, cmplx(tot(1), tot(2), dp), reg, apart(1), largest(1))
  end subroutine ratios

  subroutine decisions(rt, ph, s0, t0, draw, count_it)
    complex(dp), intent(in) :: rt, ph
    real(dp), intent(in) :: s0, t0, draw
    logical, intent(in) :: count_it
    complex(dp) :: ph_new, ph_visit
    logical :: stopped, a_visit, phase_ok
    real(dp) :: re, im, size2, w_visit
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
    call verdict(1, cmplx(re, im, dp), .false.)

    ph_new = ph
    before = stops
    call head_decide(report, 1_int64, ph_new, rt, s0, t0, draw, w_new, a_new)
    stopped = stops > before
    size2 = abs(rt)
    if (fault == 1 .and. .not. abs(abs(ph) - 1.d0) < 1.d-10) stopped = .false.                   ! guard blind for these
    if (fault == 2 .and. a_old .and. a_new .and. size2 > 1.d2 .and. size2 < 1.d10) then          ! both codes lose the phase
       ph_old = 0.d0
       ph_new = 0.d0
       stopped = .true.
    endif
    if (fault == 3 .and. a_new .and. size2 < 1.d-145) ph_new = conjg(ph_new)                     ! another direction
    if (fault == 4 .and. a_new .and. size2 > 0.9d154) ph_new = ph                                ! phase not updated
    if (fault == 5 .and. a_new .and. size2 > 1.d-162 .and. size2 < 1.d-160) then                 ! NaN where the old is finite
       ph_new = cmplx(nan, nan, dp)
       stopped = .true.
    endif
    if (fault == 6 .and. a_new .and. size2 > 1.d-150 .and. size2 < 1.d-146) ph_new = ph_new*(1.d0 + 4.d-16)    ! the last digit
    call verdict(2, ph_new, stopped)

    ! the shared sequence: against the old code, and directly against Final_decide of this tree
    re = real(ph); im = aimag(ph)
    call Rule_visit(s0, t0, draw, real(rt), aimag(rt), re, im, w_visit, a_visit, phase_ok)
    ph_visit = cmplx(re, im, dp)
    call check(cmplx(w_new, 0.d0, dp), cmplx(w_visit, 0.d0, dp), reg .and. w_new > 1.d-300, apart(2), largest(2))
    if (a_new .neqv. a_visit) then
       apart(3) = apart(3) + 1
    else
       if ((stopped .eqv. phase_ok) .and. .not. at_the_limit(ph_visit)) apart(5) = apart(5) + 1
       if (strict) then
          call check(ph_new, ph_visit, reg, apart(4), largest(3))
       else if (finite(ph_new) .or. finite(ph_visit)) then
          if (.not. (abs(ph_new - ph_visit) <= 1.d-14*abs(ph_new))) apart(4) = apart(4) + 1
       endif
    endif
    w_new = w_visit
    a_new = a_visit
    call verdict(3, ph_visit, .not. phase_ok)
  end subroutine decisions

  subroutine verdict(which, phase_new, stopped)
    integer, intent(in) :: which
    complex(dp), intent(in) :: phase_new
    logical, intent(in) :: stopped
    call check(cmplx(w_old, 0.d0, dp), cmplx(w_new, 0.d0, dp), reg .and. w_old > 1.d-300, bad_weight(which), largest(2))
    if (a_old .neqv. a_new) then
       bad_decide(which) = bad_decide(which) + 1
       if (bad_decide(which) <= 5) write(*,*) 'decision ', which, a_old, a_new, w_old, w_new, ' row ', rows
    else
       call check_phase(which, phase_new, stopped)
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
    """by the first line of `compiler --version`: bitwise (GNU), strict floating-point flags, production flags of configure.sh"""
    if re.search(r"GNU Fortran|GCC", version):
        return True, ["-O2", "-fno-fast-math", "-ffp-contract=off", "-ffree-line-length-none"], PRODUCTION
    if "ifx" in version or "IFX" in version:
        return False, ["-O2", "-fp-model=strict", "-no-fma"], ["-O3", "-fp-model=fast=2", "-no-prec-div"]
    if "ifort" in version or "IFORT" in version:
        return False, ["-O2", "-fp-model", "strict", "-no-fma"], ["-O3", "-fp-model", "fast=2"]
    if re.search(r"flang", version, re.I):
        return False, ["-O2", "-fno-fast-math", "-ffp-contract=off"], ["-O3", "-ffast-math"]
    return False, ["-O2", "-Kieee", "-Mnofma"], ["-O3", "-Mfprelaxed", "-fast"]


PRODUCTION = ["-O3", "-ffast-math", "-ffree-line-length-none", "-fopenmp"]

# a caller of the phase rule on its own writes the sequence of the decision (RULE_VISIT) a second time
OWN_SEQUENCE = re.compile(r"\bcall\s+Rule_phase\b|\balfrules::phase\s*\(", re.I)
OWN_SEQUENCE_UNTIL = {CALLER: "step S5, #502; DecisionCode compares it with Rule_visit until then"}


def own_sequences(root):
    """the sources of Prog/ and Libraries/ that call the phase rule themselves instead of Rule_visit"""
    out = set()
    for folder in chk.FOLDERS:
        for d, _, names in os.walk(os.path.join(root, folder)):
            for n in names:
                if n.lower().endswith(chk.SUFFIX):
                    with open(os.path.join(d, n), errors="replace") as f:
                        if any(OWN_SEQUENCE.search(chk.code(line, n.lower().endswith(chk.FORTRAN))) for line in f):
                            out.add(os.path.relpath(os.path.join(d, n), root).replace(os.sep, "/"))
    return out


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
                     "RULE_LET(t_im, ph_im*r_re + ph_re*r_im)", "RULE_LET(rt_im, fl_re*prev_im + fl_im*prev_re)"):
            self.assertEqual(text.count(line), 1, line)

    def test_the_sequence_is_written_once(self):
        """a kernel that calls weight, decision and phase itself can drift apart from the CPU unseen (review of #549)"""
        self.write("Prog/k_mod.F90", "    Call Rule_decide(weight, draw, yes)\n    If (yes) Then\n"
                                     "       Call Rule_phase(rt_re, rt_im, ph_re, ph_im)\n")
        self.write("Libraries/accelerate/backends/shared/k.h", "  if (ok) alfrules::phase(rr, ri, pr, pi);\n")
        self.write("Prog/good_mod.F90", "    ! call Rule_phase\n    call Rule_visit(s0, t0, draw)\n")
        self.assertEqual(own_sequences(self.root), {"Prog/k_mod.F90", "Libraries/accelerate/backends/shared/k.h"})
        self.assertLessEqual(own_sequences(ROOT), set(OWN_SEQUENCE_UNTIL),
                             "call Rule_visit (vertex_rules_mod), do not repeat the sequence of the decision")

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
        cls.bitwise, cls.strict, cls.production = flags(done.stdout)
        with open(os.path.join(ROOT, CALLER)) as f:
            cls.head = f.read()
        with open(os.path.join(ROOT, chk.RULE_FILE)) as f:
            cls.rule_file = f.read()

    def build(self, d, code_flags, control, *drivers, head=None, rule_file=None, old=OLD_CODE):
        """head, rule_file, old: a changed text of upgrade_mod.F90, of the rule file or of the old routines. In folder d: the stand-ins, `control`, the rule module, the old and the present routines, and the driver programs;
        the code under test with code_flags, the rest with strict flags; linked with code_flags, as ALF is"""
        def wrap(name, body):
            return "module %s\n  implicit none\ncontains\n%s\nend module %s\n" % (name, body, name)
        with open(os.path.join(ROOT, "Libraries/common/vertex_rules_mod.F90")) as f:
            rules = f.read()
        with open(os.path.join(d, os.path.basename(chk.RULE_FILE)), "w") as f:
            f.write(rule_file or self.rule_file)
        common = [("stand_ins", STAND_INS, self.strict),
                  ("control", control, self.strict if control is CONTROL_COUNT else code_flags),
                  ("vertex_rules_mod", rules, code_flags), ("old_code", wrap("old_code", old), code_flags),
                  ("head_code", wrap("head_code", "\n".join(routine(head or self.head, r) for r in ROUTINES)), code_flags)]
        for name, text, opt in common + [(n, t, self.strict) for n, t in drivers]:
            with open(os.path.join(d, name + ".F90"), "w") as f:
                f.write(text)
            self.compile(opt + ["-c", name + ".F90"], d)
        for name, _ in drivers:
            self.compile(code_flags + ["-o", name + ".out", name + ".o"] + [c[0] + ".o" for c in common], d)

    def compile(self, args, d):
        done = subprocess.run(self.fc + args, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        self.assertEqual(done.returncode, 0, "%s: %s" % (" ".join(args), done.stdout[-3000:]))

    def build_and_run(self, code_flags, mode, faults=(), **changed):
        """exit code and output; for each planted fault a further run, whose exit code and output are appended"""
        with tempfile.TemporaryDirectory() as d:
            self.build(d, code_flags, CONTROL_COUNT, ("driver", DRIVER), **changed)
            runs = [subprocess.run(["./driver.out", mode, *fault], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   text=True, check=False) for fault in ([], *([str(n)] for n in faults))]
        print("%s\n%s" % (" ".join(self.fc + code_flags), runs[0].stdout))
        return tuple(x for r in runs for x in (r.returncode, r.stdout))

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
        self.assertRegex(text, r"old lost, new right: \|R\| huge [1-9]\d*, \|R\| tiny [1-9]")

    def test_a_change_in_one_user_only_is_seen(self):
        """Final_decide and the shared sequence are compared with each other: a change of only one of them must show there.
        The patterns fit Final_decide as it is and as it will be when it calls Rule_visit."""
        mode = "all" if self.bitwise else "other"
        start, end = self.head.index(routine(self.head, "Final_decide")), len(routine(self.head, "Final_decide"))
        text = routine(self.head, "Final_decide")

        def seen(kind, **changed):
            rc, out = self.build_and_run(self.strict, mode, **changed)
            found = re.search(r"head against visit: ratio 0 weight (\d+) decision (\d+) phase (\d+) guard (\d+)", out)
            self.assertTrue(rc == 1 and found, out)
            self.assertGreater(int(found.group(("weight", "decision", "phase", "guard").index(kind) + 1)), 0, out)
        for kind, old, new in (
                ("weight", r"(call Rule_\w+\()S0_ratio", r"\g<1>1.25d0*S0_ratio"),
                ("decision", r"comparison = ranf_val", "comparison = 0.5d0*ranf_val"),
                ("phase", r"Phase = cmplx\(ph_re, ph_im,", "Phase = cmplx(ph_re, -ph_im,"),
                ("guard", r"call Control_Fail_Phase", "if (.false.) call Control_Fail_Phase")):
            changed, n = re.subn(old, new, text)
            self.assertGreater(n, 0, "nothing to plant for %s" % kind)
            seen(kind, head=self.head[:start] + changed + self.head[start + end:])
        # the other way round, in the shared sequence. Once Final_decide calls it, both change and only `old` sees it
        line = "  RULE_LET(phase_ok, RULE_TRUE)\n"
        self.assertEqual(self.rule_file.count(line), 1)
        rc, out = self.build_and_run(self.strict, mode, rule_file=self.rule_file.replace(
            line, "  RULE_LET(accept, weight*0.5 > draw)\n" + line))
        self.assertEqual(rc, 1, out)
        self.assertRegex(out, r"old against visit: ratio 0 weight 0 decision [1-9]")
        if "Rule_visit" not in text:
            self.assertRegex(out, r"head against visit: ratio 0 weight 0 decision [1-9]")

    def test_planted_faults_are_seen(self):
        """the demands on the new phase can fail: 1 a guard that is blind if the given phase has not modulus 1, 2 old and new
        code that both lose the phase at an ordinary ratio, 3 a wrong direction at a tiny ratio, 4 no update at a huge one,
        5 NaN with a stop at a tiny ratio, which has a phase"""
        for opt in (self.strict, self.production):
            result = self.build_and_run(opt, "other", faults=(1, 2, 3, 4, 5))
            self.assertEqual(result[0], 0, result[1])
            for n in (1, 2, 3, 4, 5):
                rc, text = result[2*n], result[2*n + 1]
                found = re.search(r"phase of head: WRONG (\d+)", text)
                self.assertTrue(rc == 1 and found and int(found.group(1)) > 0, "fault %d: %s" % (n, text))
                self.assertIn("phase of rule: WRONG 0\n", text)
                self.assertIn("phase of visit: WRONG 0\n", text)
                print("planted fault %d: %s rows wrong" % (n, found.group(1)))

    def test_a_wrong_last_digit_is_seen_near_the_ends_of_the_range(self):
        """where the old code kept every digit its bits are demanded, also outside 1e-145 ... 0.9e154: a factor 1 + 4e-16 on the
        phase of Final_decide for 1e-150 < |R| < 1e-146 (fault 6)"""
        if not self.bitwise:
            self.skipTest("GNU only")
        result = self.build_and_run(self.strict, "all", faults=(6,))
        self.assertEqual(result[0], 0, result[1])
        self.assertRegex(result[1], r"of these compared with every bit of the old code: [1-9]")
        self.assertEqual(result[2], 1, result[3])
        self.assertRegex(result[3], r"old against head: ratio 0 weight 0 decision 0 phase [1-9]")

    def test_old_code_of_classic_intel(self):
        """ifort with -fp-model=fast=2 keeps the old phase right for many tiny ratios, where the rule file lost digits before #550
        (9980 rows, largest difference 0.125). The textbook division with subnormal numbers, written out here, gives the same rows
        with any compiler: now the new phase must be right there too."""
        line = "           Phase = Phase * Ratiotot/sqrt(Ratiotot*conjg(Ratiotot))\n"
        declared = "        Real    (Kind=Kind(0.d0)) :: comparison\n"
        self.assertEqual((OLD_CODE.count(line), OLD_CODE.count(declared)), (1, 1))
        old = OLD_CODE.replace(declared, declared + "        Real    (Kind=Kind(0.d0)) :: m\n"
                               "        Complex (Kind=Kind(0.d0)) :: z\n")
        old = old.replace(line, "           m = sqrt(real(Ratiotot)**2 + aimag(Ratiotot)**2)\n           z = Phase*Ratiotot\n"
                          "           Phase = cmplx(real(z)*m/(m*m), aimag(z)*m/(m*m), kind(0.d0))\n")
        rc, text = self.build_and_run(self.strict, "other", old=old)
        self.assertEqual(rc, 0, text)
        found = re.search(r"old phase right: rows head (\d+), .* digits lost by the new code in these: head 0, rule 0, visit 0\n", text)
        self.assertTrue(found, text)
        self.assertGreaterEqual(int(found.group(1)), 9980)

    def test_only_a_ratio_without_phase_stops_the_run(self):
        """an infinite ratio has no phase: ALF must stop with a message and not go on (issue #526). A huge one whose square overflows
        has one: the run goes on with the right phase (issue #550)"""
        with open(os.path.join(ROOT, "Prog/montecarlo/control_mod.F90")) as f:
            text = f.read()
        control = CONTROL_REAL % "\n".join(routine(text, r) for r in ("Control_Is_Finite", "Control_Fail_Phase"))
        for opt in (self.strict, self.production):
            with tempfile.TemporaryDirectory() as d:
                self.build(d, opt, control, ("one_move", ONE_MOVE))

                def move(*ratio, d=d):
                    done = subprocess.run(["./one_move.out", *ratio], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                          text=True, check=False)
                    print("%s: R = %s: rc %d: %s" % (opt[1], ratio, done.returncode, done.stdout.strip()[:300]))
                    return done.returncode, " ".join(done.stdout.split())
                for ratio in (("Infinity", "0.d0"), ("1.d0", "Infinity"), ("-Infinity", "1.d300")):
                    if os.path.exists(os.path.join(d, "info")):
                        os.remove(os.path.join(d, "info"))
                    rc, out = move(*ratio)
                    self.assertEqual(rc, 1, out)
                    self.assertIn("issue #526", out)
                    self.assertIn("Determinant phase is NaN or has |phase| /= 1", out)
                    with open(os.path.join(d, "info")) as f:
                        self.assertIn("issue #526", f.read())
                for ratio in (("1.d160", "0.d0"), ("1.d300", "0.d0"), ("1.d160", "1.d160"), ("1.d300", "1.d300"), ("-1.d300", "1.d160"),
                              ("4.0d154", "8.4d154"), ("1.d150", "1.d150"), ("0.9d0", "0.d0"), ("0.d0", "300.d0"), ("0.1d0", "0.d0")):
                    rc, out = move(*ratio)
                    self.assertEqual(rc, 0, out)
                    found = re.search(r"went on ([TF]) \(([^,]+),([^)]+)\)", out)
                    self.assertTrue(found, out)
                    x, y = (float(v.replace("d", "e")) for v in ratio)
                    size, given = max(abs(x), abs(y)), complex(0.6, -0.8)
                    unit = complex(x/size, y/size)/abs(complex(x/size, y/size))
                    want = given*unit if found.group(1) == "T" else given
                    self.assertLessEqual(abs(complex(float(found.group(2)), float(found.group(3))) - want), 1e-14, out)

    def test_the_caller_uses_the_rule_file(self):
        """a rule broken on purpose must reach the decisions of upgrade_mod"""
        rc, text = self.build_and_run(self.strict + ["-DALF_MUTATE_ACCEPT", "-DALF_RULE_TEST_BUILD"],
                                      "regular" if self.bitwise else "other")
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
