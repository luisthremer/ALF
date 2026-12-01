! Nwrap_adapt_decide (Prog/nwrap_adapt_mod.F90): the two-point rule of the adaptive Nwrap.
! Quiet sweeps step up after k, the band keeps Nwrap and resets the count, above high one step down, above hard two steps
! down and a ceiling below the failed Nwrap, never below the floor, NaN counts as hard.
Program nwrap_adapt_test
  Use nwrap_adapt_mod, only: Nwrap_adapt_decide
  Use iso_fortran_env, only: int64
  Implicit none
  Real (Kind=Kind(0.d0)), parameter :: lo = 1.d-11, hi = 1.d-10, hd = 1.d-8
  Integer :: n, q, c, nfail
  Real (Kind=Kind(0.d0)) :: nan
  Character (len=16) :: a

  nfail = 0
  nan = transfer(int(z'7FF8000000000000', int64), 0.d0)
  n = 20; q = 0; c = 100
  call Nwrap_adapt_decide(1.d-12, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 20 .and. q == 1 .and. a == 'keep', 'quiet 1')
  call Nwrap_adapt_decide(1.d-12, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 22 .and. q == 0 .and. a == 'up', 'up by n/8')
  call Nwrap_adapt_decide(1.d-12, n, q, c, 5, 2, lo, hi, hd, a)
  call Nwrap_adapt_decide(5.d-11, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 22 .and. q == 0 .and. a == 'keep', 'band')
  call Nwrap_adapt_decide(2.d-10, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 20 .and. a == 'down', 'down')
  call Nwrap_adapt_decide(2.d-8, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 16 .and. c == 19 .and. a == 'hard', 'hard')
  n = 19; q = 1
  call Nwrap_adapt_decide(1.d-12, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 19 .and. a == 'keep', 'ceiling')
  n = 18; q = 1
  call Nwrap_adapt_decide(1.d-12, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 19 .and. a == 'up', 'up clipped')
  n = 5; q = 0
  call Nwrap_adapt_decide(2.d-10, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 5 .and. a == 'floor', 'floor')
  n = 6; c = 100
  call Nwrap_adapt_decide(nan, n, q, c, 5, 2, lo, hi, hd, a); call chk(n == 5 .and. c == 5 .and. a == 'hard', 'nan')
  if (nfail /= 0) then
     write(*,*) 'FAIL: Nwrap_adapt_decide wrong in', nfail, 'checks'
     stop 1
  endif
  write(*,*) 'PASS: Nwrap_adapt_decide'
contains
  Subroutine chk(ok, what)
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    if (.not. ok) then
       write(*,*) 'check failed: ', what, ' n ', n, ' q ', q, ' c ', c, ' action ', trim(a)
       nfail = nfail + 1
    endif
  end subroutine chk
End Program nwrap_adapt_test
