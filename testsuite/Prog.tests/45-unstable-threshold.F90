! Unstable_threshold of &VAR_QMC (Prog/montecarlo/control_mod.F90, Control_set_threshold): abort threshold of the G
! precision check Control_PrecisionG (default: 10).
! The program takes the threshold from the test variable ALF_TEST_THRESHOLD (the parameter Unstable_threshold stands in for it:
! QMC_init passes get_Unstable_threshold() to Control_set_threshold) and then compares two Green
! functions that differ by exactly 0.5 in one element (max |A - B| = 0.5, exact in binary).
!   unset            -> default 10  -> 0.5 < 10    -> passes, exit 0                       (45-unstable-threshold-default)
!   = 1.0            -> 0.5 < 1     -> passes, exit 0                       (45-unstable-threshold-1.0)
!   = 0.25           -> 0.5 > 0.25  -> "exceeding the threshold", abort     (45-unstable-threshold-0.25)
!   = abc / -1 / 0   -> not a positive number -> alf_exit(2), exit status 2   (45-unstable-threshold-bad-*)
!   = nan-tau        -> a NaN in one displaced Green function: Control_Precision_tau stops (45-unstable-threshold-nan-tau, CX9)
Program unstable_threshold_test
  Use Control, only: Control_set_threshold, Control_PrecisionG, Control_Precision_tau
  Use iso_fortran_env, only: int64
  Use walker_report_mod, only: control_stats_t
  Implicit none
  Type(control_stats_t) :: stats
  Integer, parameter :: Ndim = 3
  Complex (Kind=Kind(0.d0)) :: A(Ndim,Ndim), B(Ndim,Ndim)
  Character (len=64) :: v
  Real (Kind=Kind(0.d0)) :: x
  Integer :: i, j, l, st
  Integer (int64), volatile :: bits = 9221120237041090560_int64
  call get_environment_variable('ALF_TEST_THRESHOLD', v, l, st)
  if (st == 0 .and. l > 0 .and. v /= 'nan-tau') then
     read(v, *, iostat=st) x
     if (st /= 0) x = -1.d0          ! unparsable: not a positive number
     call Control_set_threshold(x)
  endif
  do j = 1, Ndim
     do i = 1, Ndim
        A(i,j) = cmplx(1.d0/dble(i+j), 0.25d0*dble(i-j), kind(0.d0))
     enddo
  enddo
  B = A
  B(2,3) = B(2,3) + cmplx(0.5d0, 0.d0, kind(0.d0))
  if (v == 'nan-tau') then
     call Control_Precision_tau(stats, A, B, Ndim)               ! finite: passes
     B(1,2) = cmplx(transfer(bits, x), 0.d0, kind(0.d0))      ! NaN by its bits (-ffast-math)
     call Control_Precision_tau(stats, A, B, Ndim)
     write(*,*) 'NOT STOPPED: mean ', stats%XMEAN_tau
     stop 1
  endif
  call Control_PrecisionG(stats, A, B, Ndim)
  write(*,*) 'PASS: deviation 0.5 below the threshold'
end Program unstable_threshold_test
