! 75-fourier-direct (ticket #100, spec #82): the lattice Fourier transforms of Lattices_v3 (used by Print_bin_Latt for every lattice
! observable and by the analysis) against a direct sum and a closed form.
!
! Convention (Documentation/implementation.tex, eq. fourier_transform):
!   R -> K:  Y(k) = (1/N) sum_r exp(-i k.r) X(r)        K -> R:  X(r) = (1/N) sum_k exp(+i k.r) Y(k)
! (the real variants take cos(k.r)). Lattices: 1 square 3 x 4, 2 square 4 x 3 (same N, other labels), 3 triangular 3 x 3,
! 4 rectangular 3 x 4 with a2 = (0, 2) (the same N and integer labels list, listk as lattice 1, other vectors; its phase table equals
! that of lattice 1, since exp(-i k.r) depends only on the labels and the supercell in units of a1, a2), 5 tilted square L1 = (2, 2),
! L2 = (2, -2), 6 square 16 x 16 (N = 256: the threaded table build). Lattices 1 and 2 have the same N: a cache matched by N alone
! hands lattice 2 the table of lattice 1.
! The reference does not trust the code's grid: every r of Latt%list must be distinct modulo L1, L2, every k of Latt%listk must lie on
! the own grid (k.L1, k.L2 in 2 pi Z, the reciprocal vectors computed here) and be distinct modulo the reciprocal lattice, and both
! counts must be N = |det(L1, L2)| / |det(a1, a2)|; the direct sum then runs over these points with own cos / sin.
! Checks per lattice (max |Y_code - Y_ref| / max |Y_ref|, tol 1e-12):
!   FT_R_to_K_C, FT_R_to_K, FT_R_to_K_mat, FT_K_to_R_C, FT_K_to_R, FT_K_to_R_Mat, FT_K_to_R_Mat_C on pseudo-random input, and
!   a plane wave exp(i q.r) with q = B1 (own reciprocal vector) through FT_R_to_K_C against the Kronecker delta at k = q.
! The cached transform FT_R_to_K_C runs over the lattices in the order 1 2 3 4 5 6 1 2 (six lattices, four cache slots: 1 and 2
! come back after being evicted).
! usage: 75-fourier-direct direct|ksign|norm. ksign: the reference uses the opposite sign of the exponent (only the complex
! variants depend on it); norm: the reference omits 1/N (all checks). A control succeeds only if every check that depends on
! it fails by more than 1e3 x the tolerance.
Program Fourier_direct
  Use Lattices_v3, only: Lattice, Make_lattice, Fourier_R_to_K, Fourier_K_to_R, Clear_lattice
  Use Matrix, only: Mat_R, Mat_C, Make_Mat, Clear_Mat
  Use iso_fortran_env, only: error_unit
  Implicit none

  Integer, parameter :: dp = Kind(0.d0), NLAT = 6, NB = 3, NORB = 2
  Real (dp), parameter :: TOL = 1.d-12, pi = acos(-1.d0)
  Type (Lattice) :: latt(NLAT)
  Real (dp) :: a1(2, NLAT), a2(2, NLAT), L1(2, NLAT), L2(2, NLAT)
  Integer :: il, step, nchecks, nfail
  Integer, parameter :: ORDER(8) = [1, 2, 3, 4, 5, 6, 1, 2]
  Character (len=16) :: control
  Real (dp) :: sgn, scl

  nchecks = 0; nfail = 0
  Call get_command_argument(1, control)
  If (control /= 'direct' .and. control /= 'ksign' .and. control /= 'norm') then
     Write(error_unit, *) 'usage: 75-fourier-direct direct|ksign|norm'
     error stop 2
  endif
  sgn = Merge(-1.d0, 1.d0, control == 'ksign')
  scl = Merge(0.d0, 1.d0, control == 'norm')   ! exponent of 1/N in the reference

  a1(:, 1) = [1.d0, 0.d0]; a2(:, 1) = [0.d0, 1.d0];          L1(:, 1) = [3.d0, 0.d0]; L2(:, 1) = [0.d0, 4.d0]
  a1(:, 2) = [1.d0, 0.d0]; a2(:, 2) = [0.d0, 1.d0];          L1(:, 2) = [4.d0, 0.d0]; L2(:, 2) = [0.d0, 3.d0]
  a1(:, 3) = [1.d0, 0.d0]; a2(:, 3) = [0.5d0, sqrt(3.d0)/2]; L1(:, 3) = 3.d0 * a1(:, 3); L2(:, 3) = 3.d0 * a2(:, 3)
  a1(:, 4) = [1.d0, 0.d0]; a2(:, 4) = [0.d0, 2.d0];          L1(:, 4) = [3.d0, 0.d0]; L2(:, 4) = [0.d0, 8.d0]
  a1(:, 5) = [1.d0, 0.d0]; a2(:, 5) = [0.d0, 1.d0];          L1(:, 5) = [2.d0, 2.d0]; L2(:, 5) = [2.d0, -2.d0]
  a1(:, 6) = [1.d0, 0.d0]; a2(:, 6) = [0.d0, 1.d0];          L1(:, 6) = [16.d0, 0.d0]; L2(:, 6) = [0.d0, 16.d0]
  Do il = 1, NLAT
     Call Make_lattice(L1(:, il), L2(:, il), a1(:, il), a2(:, il), latt(il))
     Call check_grid(il)
  Enddo

  Do step = 1, size(ORDER)
     il = ORDER(step)
     Call check_R_to_K_C(il, step)
     Call check_plane_wave(il, step)
     If (step <= NLAT) then
        Call check_real_and_mat(il)
        Call check_K_to_R(il)
     endif
  Enddo

  Do il = 1, NLAT
     Call Clear_lattice(latt(il))
  Enddo
  If (control == 'direct') then
     If (nfail > 0) then
        Write(error_unit, *) '75-fourier-direct: ', nfail, ' of ', nchecks, ' check(s) failed'
        error stop 1
     endif
     Write(*, *) 'PASS: 75-fourier-direct direct (', nchecks, ' checks)'
  else
     If (nfail == nchecks .and. nchecks > 0) then
        Write(*, *) 'PASS: 75-fourier-direct control ', trim(control), ' detected by all ', nchecks, ' checks'
     else
        Write(error_unit, *) 'control ', trim(control), ': detected by only ', nfail, ' of ', nchecks, ' checks'
        error stop 1
     endif
  endif

Contains

  Function rvec(il_, nr) Result(r)
    Integer, intent(in) :: il_, nr
    Real (dp) :: r(2)
    r = latt(il_)%list(nr, 1) * a1(:, il_) + latt(il_)%list(nr, 2) * a2(:, il_)
  end Function rvec

  Function kvec(il_, nk) Result(k)
    Integer, intent(in) :: il_, nk
    Real (dp) :: k(2)
    k = latt(il_)%listk(nk, 1) * latt(il_)%b1_p + latt(il_)%listk(nk, 2) * latt(il_)%b2_p
  end Function kvec

  !> Own reciprocal vectors of the supercell: Bi.Lj = 2 pi delta_ij (iB = 1, 2).
  Function recip(il_, iB) Result(B)
    Integer, intent(in) :: il_, iB
    Real (dp) :: B(2), det
    det = L1(1, il_) * L2(2, il_) - L1(2, il_) * L2(1, il_)
    If (iB == 1) then
       B = 2.d0 * pi * [L2(2, il_), -L2(1, il_)] / det
    else
       B = 2.d0 * pi * [-L1(2, il_), L1(1, il_)] / det
    endif
  end Function recip

  Logical Function is_int(x)
    Real (dp), intent(in) :: x
    is_int = abs(x - anint(x)) < 1.d-9
  end Function is_int

  !> The code's r and k points against the own geometry (a precondition: a failure stops the program in every mode).
  Subroutine check_grid(il_)
    Integer, intent(in) :: il_
    Integer :: n, m, nn
    Real (dp) :: d(2), detL, deta, x1, x2
    detL = L1(1, il_) * L2(2, il_) - L1(2, il_) * L2(1, il_)
    deta = a1(1, il_) * a2(2, il_) - a1(2, il_) * a2(1, il_)
    nn = nint(abs(detL / deta))
    If (latt(il_)%N /= nn) call stop_grid(il_, 'N differs from |det L| / |det a|')
    Do n = 1, nn
       Do m = n + 1, nn
          d = rvec(il_, n) - rvec(il_, m)                ! d = x1 L1 + x2 L2: both integer means the same site
          x1 = ( d(1) * L2(2, il_) - d(2) * L2(1, il_)) / detL
          x2 = (-d(1) * L1(2, il_) + d(2) * L1(1, il_)) / detL
          If (is_int(x1) .and. is_int(x2)) call stop_grid(il_, 'two r points coincide modulo L1, L2')
          d = kvec(il_, n) - kvec(il_, m)                ! k - k' in the reciprocal lattice of a1, a2: the same k
          If (is_int(dot_product(d, a1(:, il_)) / (2*pi)) .and. is_int(dot_product(d, a2(:, il_)) / (2*pi))) &
               & call stop_grid(il_, 'two k points coincide modulo the reciprocal lattice')
       Enddo
       If (.not. (is_int(dot_product(kvec(il_, n), L1(:, il_)) / (2*pi)) .and. &
            &     is_int(dot_product(kvec(il_, n), L2(:, il_)) / (2*pi)))) call stop_grid(il_, 'k not on the grid of L1, L2')
    Enddo
  end Subroutine check_grid

  Subroutine stop_grid(il_, msg)
    Integer, intent(in) :: il_
    Character (len=*), intent(in) :: msg
    Write(error_unit, '(A,I0,A,A)') ' lattice ', il_, ': ', msg
    error stop 1
  end Subroutine stop_grid

  !> exp(-i sgn k.r) of the reference (sgn = -1 under control ksign)
  Complex (dp) Function ph(il_, nk, nr)
    Integer, intent(in) :: il_, nk, nr
    Real (dp) :: ang
    ang = -sgn * dot_product(kvec(il_, nk), rvec(il_, nr))
    ph = cmplx(cos(ang), sin(ang), dp)
  end Function ph

  Real (dp) Function cs(il_, nk, nr)
    Integer, intent(in) :: il_, nk, nr
    cs = cos(dot_product(kvec(il_, nk), rvec(il_, nr)))
  end Function cs

  !> pseudo-random input value number i, j
  Complex (dp) Function zin(i, j)
    Integer, intent(in) :: i, j
    zin = cmplx(sin(1.3d0 * i + 0.7d0 * j + 0.1d0), cos(2.1d0 * i - 0.4d0 * j * j), dp)
  end Function zin

  Subroutine report(label, il_, dev, sign_dep)
    Character (len=*), intent(in) :: label
    Integer, intent(in) :: il_
    Real (dp), intent(in) :: dev
    Logical, intent(in) :: sign_dep
    Write(*, '(A,A,A,I0,A,I0,ES10.2)') ' ', label, '  lattice ', il_, '  N = ', latt(il_)%N, dev
    If (control == 'direct') then
       nchecks = nchecks + 1
       If (.not. (dev <= TOL)) nfail = nfail + 1
    elseif (control == 'norm' .or. sign_dep) then
       nchecks = nchecks + 1
       If (dev > 1.d3 * TOL) nfail = nfail + 1
    endif
  end Subroutine report

  Subroutine check_R_to_K_C(il_, step_)
    Integer, intent(in) :: il_, step_
    Complex (dp), allocatable :: X(:), Y(:), Yr(:)
    Integer :: n, nr, nk
    Character (len=40) :: lab
    n = latt(il_)%N
    Allocate(X(n), Y(n), Yr(n))
    Do nr = 1, n
       X(nr) = zin(nr, il_)
    Enddo
    Call Fourier_R_to_K(X, Y, latt(il_))
    Yr = (0.d0, 0.d0)
    Do nk = 1, n
       Do nr = 1, n
          Yr(nk) = Yr(nk) + ph(il_, nk, nr) * X(nr)
       Enddo
    Enddo
    Yr = Yr / real(n, dp)**scl
    Write(lab, '(A,I0,A)') 'FT_R_to_K_C     (call ', step_, ')'
    Call report(trim(lab), il_, maxval(abs(Y - Yr)) / maxval(abs(Yr)), .true.)
  end Subroutine check_R_to_K_C

  !> exp(i q.r), q = B1 (own): Y(k) = 1 at k = q (modulo the reciprocal lattice), 0 elsewhere.
  Subroutine check_plane_wave(il_, step_)
    Integer, intent(in) :: il_, step_
    Complex (dp), allocatable :: X(:), Y(:), Yr(:)
    Real (dp) :: q(2), d(2), ang
    Integer :: n, nr, nk, nhit
    Character (len=40) :: lab
    n = latt(il_)%N
    Allocate(X(n), Y(n), Yr(n))
    q = recip(il_, 1)
    Do nr = 1, n
       ang = dot_product(q, rvec(il_, nr))
       X(nr) = cmplx(cos(ang), sin(ang), dp)
    Enddo
    Call Fourier_R_to_K(X, Y, latt(il_))
    Yr = (0.d0, 0.d0); nhit = 0
    Do nk = 1, n
       d = kvec(il_, nk) - sgn * q
       If (is_int(dot_product(d, a1(:, il_)) / (2*pi)) .and. is_int(dot_product(d, a2(:, il_)) / (2*pi))) then
          Yr(nk) = real(n, dp)**(1.d0 - scl); nhit = nhit + 1
       endif
    Enddo
    If (nhit /= 1) call stop_grid(il_, 'q = B1 is not exactly one point of the k grid')
    Write(lab, '(A,I0,A)') 'plane wave      (call ', step_, ')'
    Call report(trim(lab), il_, maxval(abs(Y - Yr)) / maxval(abs(Yr)), .true.)
  end Subroutine check_plane_wave

  Subroutine check_real_and_mat(il_)
    Integer, intent(in) :: il_
    Real (dp), allocatable :: X(:), Y(:), Yr(:)
    Type (Mat_R), allocatable :: XM(:, :), YM(:, :)
    Real (dp), allocatable :: YMr(:, :, :, :), YMc(:, :, :, :)
    Integer :: n, nr, nk, nt
    n = latt(il_)%N
    Allocate(X(n), Y(n), Yr(n))
    Do nr = 1, n
       X(nr) = real(zin(nr, 3 * il_))
    Enddo
    Call Fourier_R_to_K(X, Y, latt(il_))
    Yr = 0.d0
    Do nk = 1, n
       Do nr = 1, n
          Yr(nk) = Yr(nk) + cs(il_, nk, nr) * X(nr)
       Enddo
    Enddo
    Yr = Yr / real(n, dp)**scl
    Call report('FT_R_to_K       (real)', il_, maxval(abs(Y - Yr)) / maxval(abs(Yr)), .false.)

    Allocate(XM(n, NB), YM(n, NB), YMr(NORB, NORB, n, NB), YMc(NORB, NORB, n, NB))
    Do nt = 1, NB
       Do nr = 1, n
          Call Make_Mat(XM(nr, nt), NORB); Call Make_Mat(YM(nr, nt), NORB)
          XM(nr, nt)%el = Reshape([real(zin(nr, nt)), aimag(zin(nr, nt)), real(zin(nt, nr)), aimag(zin(nr + 1, nt))], [2, 2])
       Enddo
    Enddo
    Call Fourier_R_to_K(XM, YM, latt(il_))
    YMr = 0.d0
    Do nt = 1, NB
       Do nk = 1, n
          YMc(:, :, nk, nt) = YM(nk, nt)%el
          Do nr = 1, n
             YMr(:, :, nk, nt) = YMr(:, :, nk, nt) + cs(il_, nk, nr) * XM(nr, nt)%el
          Enddo
       Enddo
    Enddo
    YMr = YMr / real(n, dp)**scl
    Call report('FT_R_to_K_mat   (real)', il_, maxval(abs(YMc - YMr)) / maxval(abs(YMr)), .false.)
    Do nt = 1, NB
       Do nr = 1, n
          Call Clear_Mat(XM(nr, nt)); Call Clear_Mat(YM(nr, nt))
       Enddo
    Enddo
  end Subroutine check_real_and_mat

  Subroutine check_K_to_R(il_)
    Integer, intent(in) :: il_
    Complex (dp), allocatable :: YC(:, :), XC(:, :), XCr(:, :), MCc(:, :, :, :), MCr(:, :, :, :)
    Real (dp), allocatable :: YR(:, :), XR(:, :), XRr(:, :), MRc(:, :, :, :), MRr(:, :, :, :)
    Type (Mat_R), allocatable :: YMR(:, :), XMR(:, :)
    Type (Mat_C), allocatable :: YMC(:, :), XMC(:, :)
    Integer :: n, nr, nk, nt
    n = latt(il_)%N
    Allocate(YC(n, NB), XC(n, NB), XCr(n, NB), YR(n, NB), XR(n, NB), XRr(n, NB))
    Allocate(YMR(n, NB), XMR(n, NB), YMC(n, NB), XMC(n, NB))
    Allocate(MCc(NORB, NORB, n, NB), MCr(NORB, NORB, n, NB), MRc(NORB, NORB, n, NB), MRr(NORB, NORB, n, NB))
    Do nt = 1, NB
       Do nk = 1, n
          YC(nk, nt) = zin(nk + 5, nt + il_)
          YR(nk, nt) = aimag(zin(nk, nt + 2 * il_))
          Call Make_Mat(YMR(nk, nt), NORB); Call Make_Mat(XMR(nk, nt), NORB)
          Call Make_Mat(YMC(nk, nt), NORB); Call Make_Mat(XMC(nk, nt), NORB)
          YMR(nk, nt)%el = Reshape([real(zin(nk, nt)), real(zin(nt, nk)), aimag(zin(nk, 2*nt)), real(zin(nk + 3, nt))], [2, 2])
          YMC(nk, nt)%el = Reshape([zin(nk, nt + 7), zin(nt, nk + 1), zin(nk + 2, nt), zin(2 * nk, nt)], [2, 2])
       Enddo
    Enddo
    Call Fourier_K_to_R(YC, XC, latt(il_))
    Call Fourier_K_to_R(YR, XR, latt(il_))
    Call Fourier_K_to_R(YMR, XMR, latt(il_))
    Call Fourier_K_to_R(YMC, XMC, latt(il_))
    XCr = (0.d0, 0.d0); XRr = 0.d0; MCr = (0.d0, 0.d0); MRr = 0.d0
    Do nt = 1, NB
       Do nr = 1, n
          MRc(:, :, nr, nt) = XMR(nr, nt)%el
          MCc(:, :, nr, nt) = XMC(nr, nt)%el
          Do nk = 1, n
             XCr(nr, nt) = XCr(nr, nt) + conjg(ph(il_, nk, nr)) * YC(nk, nt)
             XRr(nr, nt) = XRr(nr, nt) + cs(il_, nk, nr) * YR(nk, nt)
             MRr(:, :, nr, nt) = MRr(:, :, nr, nt) + cs(il_, nk, nr) * YMR(nk, nt)%el
             MCr(:, :, nr, nt) = MCr(:, :, nr, nt) + conjg(ph(il_, nk, nr)) * YMC(nk, nt)%el
          Enddo
       Enddo
    Enddo
    XCr = XCr / real(n, dp)**scl; XRr = XRr / real(n, dp)**scl
    MRr = MRr / real(n, dp)**scl; MCr = MCr / real(n, dp)**scl
    Call report('FT_K_to_R_C', il_, maxval(abs(XC - XCr)) / maxval(abs(XCr)), .true.)
    Call report('FT_K_to_R       (real)', il_, maxval(abs(XR - XRr)) / maxval(abs(XRr)), .false.)
    Call report('FT_K_to_R_Mat   (real)', il_, maxval(abs(MRc - MRr)) / maxval(abs(MRr)), .false.)
    Call report('FT_K_to_R_Mat_C', il_, maxval(abs(MCc - MCr)) / maxval(abs(MCr)), .true.)
    Do nt = 1, NB
       Do nk = 1, n
          Call Clear_Mat(YMR(nk, nt)); Call Clear_Mat(XMR(nk, nt)); Call Clear_Mat(YMC(nk, nt)); Call Clear_Mat(XMC(nk, nt))
       Enddo
    Enddo
  end Subroutine check_K_to_R

End Program Fourier_direct
