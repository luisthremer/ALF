! Error bars and stops of the jackknife (errors_mod, #274 and #275).
! Without an argument: the delete-1 jackknife against numbers worked out by hand and against formulas that do not
! use errors_mod. For f = <A> the jackknife error is the standard error of the mean, sqrt(sum (x-<x>)^2/(N(N-1))).
! With an argument: a case that has no jackknife result; the program has to stop with a message.
Program jackknife_test
  Use Errors
  Implicit none
  Integer, parameter :: i8 = selected_int_kind(18)
  Real (Kind=Kind(0.d0)), parameter :: tol = 1.d-13
  Character (len=32) :: mode
  Integer :: nfail, n
  Real (Kind=Kind(0.d0)) :: m, e, x(5), s(5), o(5), J(5), Jm, xcov(1,1), xmean(1), gr(1,5)
  Complex (Kind=Kind(0.d0)) :: zm, ze, zcov(1,1), zmean(1)

  mode = ''
  If (command_argument_count() > 0) Call get_command_argument(1, mode)
  Select case (trim(mode))
  Case ('')
     nfail = 0
     ! Two bins 1 and 3: averages 3 and 1 without one bin, error sqrt(1/2*((3-2)^2+(1-2)^2)) = 1
     Call ERRCALCJ([1.d0, 3.d0], m, e)
     Call check('two bins', [m, e], [2.d0, 1.d0])
     Call ERRCALCJ([1.d0, 3.d0], [1.d0, 1.d0], m, e)
     Call check('two bins, sign 1', [m, e], [2.d0, 1.d0])
     Call ERRCALCJ([0.d0, 2.d0, 2.d0, 4.d0], m, e, 2)
     Call check('rebinned to two bins', [m, e], [2.d0, 1.d0])

     x = [0.3d0, 1.7d0, -0.4d0, 2.2d0, 0.9d0]
     Jm = sum(x)/5
     Call ERRCALCJ(x, m, e)
     Call check('five bins', [m, e], [Jm, sqrt(sum((x-Jm)**2)/20)])
     Call ERRCALCJ(cmplx(x, 2*x, kind(0.d0)), zm, ze)
     Call check('five complex bins', [dble(ze), aimag(ze)], [e, 2*e])
     gr(1,:) = x
     Call COV(gr, xcov, xmean)
     Call check('covariance', [xmean(1), sqrt(xcov(1,1))], [m, e])

     ! A ratio <O s>/<s>, jackknife written out (Documentation, Eq. jack_error)
     s = [1.d0, 0.8d0, 0.9d0, 1.d0, 0.7d0]
     o = x*s
     J = [((sum(o)-o(n))/(sum(s)-s(n)), n=1,5)]
     Jm = sum(J)/5
     e = sqrt(0.8d0*sum((J-Jm)**2))
     Call ERRCALCJ(o, s, xmean(1), m)
     Call check('ratio', [xmean(1), m], [Jm, e])
     Call ERRCALCJ(cmplx(o, 0.d0, kind(0.d0)), cmplx(s, 0.d0, kind(0.d0)), zm, ze)
     Call check('complex ratio', [dble(zm), dble(ze)], [Jm, e])
     gr(1,:) = o
     Call COV(gr, s, xcov, xmean)
     Call check('covariance of a ratio', [xmean(1), sqrt(xcov(1,1))], [Jm, e])
     Call COV(cmplx(gr, 0.d0, kind(0.d0)), s, zcov, zmean)
     Call check('complex covariance of a ratio', [dble(zmean(1)), sqrt(dble(zcov(1,1)))], [Jm, e])
     If (nfail /= 0) then
        write(*,*) 'FAIL: 6-jackknife', nfail
        error stop 1
     Endif
     write(*,*) 'PASS: 6-jackknife'
  Case ('zero-sign')          ! the averages without one bin are finite (3 and 2), <s> is 0
     Call ERRCALCJ([2.d0, -3.d0], [1.d0, -1.d0], m, e)
  Case ('zero-sign-rounded')  ! 0.1+0.2-0.3 is 5.6e-17
     Call ERRCALCJ([1.d0, 2.d0, -3.d0], [0.1d0, 0.2d0, -0.3d0], m, e)
  Case ('zero-replica')       ! <s> is 1/3, but the signs without the first bin cancel
     Call ERRCALCJ([2.d0, 3.d0, -3.d0], [1.d0, 1.d0, -1.d0], m, e)
  Case ('zero-replica-cov')
     Call COV(cmplx(reshape([2.d0, 3.d0, -3.d0], [1,3]), 0.d0, kind(0.d0)), [1.d0, 1.d0, -1.d0], zcov, zmean)
  Case ('one-bin')
     Call ERRCALCJ([1.d0, 3.d0], m, e, 2)
  Case ('no-bin')
     Call ERRCALCJ([1.d0, 3.d0], m, e, 3)
  Case default
     error stop 'unknown case'
  End select
  If (mode /= '') write(*,*) 'NOT STOPPED', m, e

contains

  Subroutine check(what, got, want)
    Character (len=*), intent(in) :: what
    Real (Kind=Kind(0.d0)), intent(in) :: got(2), want(2)
    If (.not. any(nonfinite(got)) .and. all(abs(got-want) <= tol*max(1.d0,abs(want)))) return
    nfail = nfail+1
    write(*,'(2A,4ES24.15)') 'mismatch: ', what, got, want
  End Subroutine check

  !> .true. for NaN and Inf: all exponent bits set (integer arithmetic, which -ffast-math cannot fold away).
  Elemental Logical Function nonfinite(y)
    Real (Kind=Kind(0.d0)), intent(in) :: y
    nonfinite = iand(ishft(transfer(y, 0_i8), -52), int(z'7FF', i8)) == int(z'7FF', i8)
  End Function nonfinite
End Program jackknife_test
