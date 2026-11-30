! KNOWN_ISSUES MAC1: Homebrew reference LAPACK 3.12.1_1 on macOS arm64 (gfortran 16.2).
! ZGEQR2 differs from the same sequence of its own ZLARFG + ZLARF calls (matrix diff ~1-2, tau diff 0).
! Build: gfortran -O2 mac1_zgeqr2_repro.f90 -L/opt/homebrew/opt/lapack/lib -llapack -lblas -Wl,-rpath,/opt/homebrew/opt/lapack/lib
! Accelerate (-Wl,-framework,Accelerate) and OpenBLAS give a difference of order 1e-16.
program h6
  implicit none
  integer, parameter :: n=4
  complex(kind(0.d0)) :: a(n,n), a1(n,n), a2(n,n), tau(n), tau2(n), work(64), v(n)
  double precision :: xr, xi
  integer :: i,j,info, ilazlc, ilazlr
  external ilazlc, ilazlr
  do j=1,n; do i=1,n; call random_number(xr); call random_number(xi); a(i,j)=cmplx(xr-.5d0,xi-.5d0,kind(0.d0)); end do; end do
  a1=a; a2=a
  call zgeqr2(n,n,a1,n,tau,work,info)
  ! manual
  do i=1,n
    call zlarfg(n-i+1,a2(i,i),a2(min(i+1,n),i),1,tau2(i))
    if (i<n) then
      v = a2(i,i); a2(i,i)=1
      call zlarf('Left',n-i+1,n-i,a2(i,i),1,conjg(tau2(i)),a2(i,i+1),n,work)
      a2(i,i)=v(1)
    end if
  end do
  print *,'tau diff   ',maxval(abs(tau-tau2))
  print *,'matrix diff',maxval(abs(a1-a2))
  print *,'ilazlc/ilazlr of a: ', ilazlc(n,n,a,n), ilazlr(n,n,a,n)
  a2=0; a2(2,3)=1; print *,'ilazlc/ilazlr of single (2,3) (exp 3,2): ', ilazlc(n,n,a2,n), ilazlr(n,n,a2,n)
end program
