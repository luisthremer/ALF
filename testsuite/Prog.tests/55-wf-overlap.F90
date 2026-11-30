! WF (KNOWN_ISSUES.md): normalisation of the right trial wave function in WF_overlap, <Psi_L|Psi_R> = 1 after it.
! Cases (Ndim = 2 N_part; ring of Ndim sites, trial = lowest N_part eigenvectors):
!   stock-like (left = right): the overlap matrix is the identity, Z_norm = 1; N_part = 50, 200 here (800 checked by hand: Ndim = 1600).
!   rotated right trial function (every occupied orbital turned towards an empty one by the angle th, overlap eigenvalues cos th): the raw determinant
!     cos(th)^N_part: th = 1.5 at N_part = 200 gave Inf / NaN before the fix (th = 1.2 needs N_part = 400, checked by hand: Ndim = 800).
! Check, by an own log-determinant (Gauss elimination with partial pivoting, independent of WF_overlap): after the call
!   |log|det(WL^+ WR)|| < 1e-8 and |arg det| < 1e-8 (the normalised overlap is 1). Negative control (argument 'control'): the normalisation factor is
!   perturbed by 0.1 %, then log|det| = 0.001 N_part must be detected (program succeeds only if it is).
Program Test_wf_overlap
#ifdef MPI
  Use mpi
#endif
  Use WaveFunction_mod, only: WaveFunction, WF_alloc, WF_overlap, WF_clear
  Use MyMats, only: Diag
  Use iso_fortran_env, only: error_unit, int64
  Implicit none
  Integer, parameter :: dp = Kind(0.d0)
  Integer :: nfail, ic, N, Np, i, j, k, nrot
  Type (WaveFunction) :: WL, WR
  Complex (Kind=dp) :: Z
  Complex (Kind=dp), allocatable :: H(:,:), U(:,:)
  Real (Kind=dp), allocatable :: E(:)
  Real (Kind=dp) :: th, lg, ar
  Character (len=16) :: arg
  Logical :: control
#ifdef MPI
  Integer :: ierr
  Call MPI_Init(ierr)
#endif
  nfail = 0
  Call get_command_argument(1, arg)
  control = (trim(arg) == 'control')
  Do ic = 1, 5
     Select Case (ic)
     Case (1); N = 100;  th = 0.d0
     Case (2); N = 400;  th = 0.d0
     Case (3); N = 400;  th = 1.2d0
     Case (4); N = 400;  th = 1.5d0
     Case (5); N = 400;  th = 1.4d0
     End Select
     Np = N / 2
     Allocate(H(N, N), U(N, N), E(N))
     H = (0.d0, 0.d0)
     Do i = 1, N
        j = Mod(i, N) + 1
        H(i, j) = (-1.d0, 0.d0); H(j, i) = (-1.d0, 0.d0)
        H(i, i) = cmplx(0.01d0 * i / N, 0.d0, dp)
     Enddo
     Call Diag(H, U, E)
     Call WF_alloc(WL, N, Np); Call WF_alloc(WR, N, Np)
     WL%P = U(:, 1:Np); WR%P = U(:, 1:Np)
     If (th > 0.d0) then
        Do j = 1, Np
           WR%P(:, j) = cos(th) * U(:, j) + sin(th) * U(:, Np + j)
        Enddo
     endif
     Call WF_overlap(WL, WR, Z)
     If (control) WR%P = WR%P * 1.001d0
     Call logdet_overlap(WL%P, WR%P, lg, ar)
     Write(*, '(A,I5,A,I5,A,F5.2,A,ES10.2,A,ES10.2)') ' Ndim ', N, ' N_part ', Np, ' th ', th, '  log|det| ', lg, '  arg ', ar
     ! NaN passes every comparison under -ffast-math: bit test first
     If (.not. (finite(lg) .and. finite(ar)) .or. abs(lg) > 1.d-8 .or. abs(ar) > 1.d-8) nfail = nfail + 1
     Call WF_clear(WL); Call WF_clear(WR)
     Deallocate(H, U, E)
  Enddo
  If (control) then
     If (nfail >= 1) then
        Write(*, *) 'control: detected in ', nfail, ' of 5 cases'
     else
        Write(error_unit, *) 'control: NOT detected'; error stop 1
     endif
  else
     If (nfail > 0) then
        Write(error_unit, *) 'wf-overlap: ', nfail, ' case(s) not normalised'; error stop 1
     endif
     Write(*, *) 'wf-overlap passed'
  endif
#ifdef MPI
  Call MPI_Finalize(ierr)
#endif

Contains

  Logical Function finite(x)
    Real (Kind=dp), intent(in) :: x
    Integer (Kind=int64), parameter :: expmask = int(z'7FF0000000000000', int64)
    Integer (Kind=int64) :: b
    b = transfer(x, b)
    finite = (iand(b, expmask) /= expmask)
  end Function finite

  !> log|det| and arg det of WL^+ WR by Gauss elimination with partial pivoting
  Subroutine logdet_overlap(PL, PR, logabs, arg)
    Complex (Kind=dp), intent(in) :: PL(:, :), PR(:, :)
    Real (Kind=dp), intent(out) :: logabs, arg
    Complex (Kind=dp), allocatable :: M(:, :)
    Complex (Kind=dp) :: ph, f, tmp(size(PR, 2))
    Integer :: n, c, r, p
    n = size(PR, 2)
    Allocate(M(n, n))
    M = matmul(conjg(transpose(PL)), PR)
    logabs = 0.d0; ph = (1.d0, 0.d0)
    Do c = 1, n
       p = c
       Do r = c + 1, n
          If (abs(M(r, c)) > abs(M(p, c))) p = r
       Enddo
       If (p /= c) then
          tmp = M(c, :); M(c, :) = M(p, :); M(p, :) = tmp; ph = -ph
       endif
       logabs = logabs + log(abs(M(c, c)))
       ph = ph * M(c, c) / abs(M(c, c))
       Do r = c + 1, n
          f = M(r, c) / M(c, c)
          M(r, c:n) = M(r, c:n) - f * M(c, c:n)
       Enddo
    Enddo
    arg = atan2(aimag(ph), real(ph))
    Deallocate(M)
  end Subroutine logdet_overlap

End Program Test_wf_overlap
