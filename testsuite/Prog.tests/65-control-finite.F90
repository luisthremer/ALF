! Control_All_Finite_Mat (Prog/montecarlo/control_mod.F90; KNOWN_ISSUES.md, Z9): the NaN/Inf guard of the Green
! function runs over the whole Ndim x Ndim matrix without forming the default-integer product Ndim*Ndim.
! Checks a finite matrix and a NaN or Inf in the first, the last and a middle element.
Program control_finite_test
  Use Control, only: Control_All_Finite_Mat
  Use iso_fortran_env, only: int64
  Implicit none
  Integer, parameter :: Ndim = 37
  Complex (Kind=Kind(0.d0)) :: A(Ndim,Ndim)
  Real (Kind=Kind(0.d0)) :: zero, nan, inf
  Integer :: i, j, k, nfail
  Integer, parameter :: pos(2,3) = reshape([1,1, 20,5, Ndim,Ndim], [2,3])
  nfail = 0
  zero = 0.d0
  ! built at run time: constant NaN/Inf expressions are rejected by the compiler
  nan = transfer(int(z'7FF8000000000000', int64), zero)
  inf = transfer(int(z'7FF0000000000000', int64), zero)
  do j = 1, Ndim
     do i = 1, Ndim
        A(i,j) = cmplx(1.d0/dble(i+j), 0.5d0*dble(i-j), kind(0.d0))
     enddo
  enddo
  if (.not. Control_All_Finite_Mat(A, Ndim)) nfail = nfail + 1
  do k = 1, 3
     i = pos(1,k); j = pos(2,k)
     A(i,j) = cmplx(nan, 0.d0, kind(0.d0))
     if (Control_All_Finite_Mat(A, Ndim)) nfail = nfail + 1
     A(i,j) = cmplx(0.d0, inf, kind(0.d0))
     if (Control_All_Finite_Mat(A, Ndim)) nfail = nfail + 1
     A(i,j) = cmplx(1.d0, 1.d0, kind(0.d0))
  enddo
  if (.not. Control_All_Finite_Mat(A, Ndim)) nfail = nfail + 1
  if (nfail /= 0) then
     write(*,*) 'FAIL: Control_All_Finite_Mat wrong in', nfail, 'checks'
     stop 1
  endif
  write(*,*) 'PASS: Control_All_Finite_Mat'
End Program control_finite_test
