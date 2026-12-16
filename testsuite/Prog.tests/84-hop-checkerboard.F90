! 84-hop-checkerboard: the hopping multiplications of Hop_mod for a checkerboard of two-site bonds, bit for bit against an explicit
! reference. It pins the arithmetic of the multiplication (which element is combined with which, in which order of the bonds), so
! that a faster multiplication (all bonds of a flavour in one call) can be shown to change no bit.
!
! Model: 7 sites, N_FL = 4, 11 hopping elements per flavour. Ten are real two-site bonds, the same for every flavour: two families
! that share sites (1-2, 3-4, 5-6 with half the step; 2-3, 4-5, 6-7), the bond 7-1 (first site above the second), the bond 4-7
! (half the step; only its second site is on the bond before it), the bond 1-4 with g = 5e-7 (g*g <= 1e-12: the code skips it,
! although its matrix is not the unit matrix) and the bond 3-6 with g = 2e-6 (g*g > 1e-12: applied). Every bond has its own
! hopping and two different on-site terms. Runs of bonds that share no site: (1-2, 3-4, 5-6), (2-3, 4-5, 6-7), (7-1), (4-7, 3-6);
! each leaves sites without a bond. Element 8 differs:
!   flavour 1: the real bond 2-6 with g = 5e-7 (skipped): every element is a real two-site bond
!   flavour 2: a real one-site element on site 3 with g = 5e-7 (skipped): same products as flavour 1, but not only two-site bonds
!   flavour 3: a real one-site element on site 3 with g = -dtau (applied: a row or column is scaled)
!   flavour 4: the bond 2-6 with g = 0 (Op_is_real is false for g = 0: a complex element, skipped): same products as flavour 1
!
! Reference: the elements one by one in the order of the comment of each routine, each with explicit arithmetic on the two rows
! (columns) of its sites:  z1 = M(p1,i); z2 = M(p2,i); M(p1,i) = a11*z1 + a12*z2; M(p2,i) = a12*z1 + a22*z2  (a = upper triangle of
! the stored real matrix; an element is applied if g*g > 1e-12). The matrices a come from an own RealExpOpT of the test (the type
! that holds them; not read from Hop_mod) and are checked against the closed form of exp(g O) of a real symmetric 2 x 2 matrix.
!   Hop_mod_mmthr    left,  mat,    elements Ncheck..1        Hop_mod_mmthr_m1  left,  invmat, elements 1..Ncheck
!   Hop_mod_mmthl    right, mat,    elements 1..Ncheck        Hop_mod_mmthl_m1  right, invmat, elements Ncheck..1
!   Hop_mod_mmthlc   left,  mat,    elements 1..Ncheck
!   Hop_mod_Symm     elements Ncheck..1, each: left mat_1D2, then right invmat_1D2
!   Propagate_slice_host  dir > 0: mmthr, mmthl_m1;  dir < 0: mmthl, mmthr_m1  (two walkers)
! Checks: every routine and flavour on a square matrix; the left products on a 7 x 4 matrix and the right products on a 4 x 7
! matrix; both on a section with strides of a larger array (the rest of the array must stay as it was); every bit of the real and
! imaginary parts must agree. Flavours 2 and 4 must also give the bits of flavour 1.
! Fused multiply-add: a compiler that turns a*b + c*d into one multiply-add (FMA) chooses per routine which of the two products
! it fuses, so the same statement can round differently in the code and in the reference, and in two routines of the code
! (docs/adr/0009-correctness-host-bitwise-devices-replay.md, amendment). The test asks its own compilation for this (function
! fuses_multiply_add); if it does, the checks compare within 1e-14 of the largest element instead of bit for bit, and say so.
! usage: 84-hop-checkerboard plain|order|skip
!   plain  succeeds if every check agrees.
!   order, skip (controls, registered with WILL_FAIL): the reference runs through the elements in the opposite order, or applies
!   the skipped elements; the program then stops with an error if every check sees a difference, and ends normally (the test
!   fails) if a check does not see it.
Program Hop_checkerboard
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, Op_T
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use OpTTypes_mod, only: RealExpOpT
  Use Fields_mod, only: Fields_init
  Use Hop_mod, only: Hop_mod_init, Hop_mod_mmthr, Hop_mod_mmthr_m1, Hop_mod_mmthl, Hop_mod_mmthl_m1, Hop_mod_mmthlc, &
       &             Hop_mod_Symm, Propagate_slice_host
  Use iso_fortran_env, only: error_unit, int64
  Implicit none

  Integer, parameter :: dp = Kind(0.d0), NS = 7, NFL = 4, NC = 11, NSPECIAL = 8, NW = 2
  Integer, parameter :: MAT = 1, INVMAT = 2, MAT_HALF = 3, INVMAT_HALF = 4
  Real (Kind=dp), parameter :: dtau = 0.1d0, SKIP_BELOW = 1.d-12, TOL_MATRIX = 1.d-13, TOL_FMA = 1.d-14
  Integer, parameter :: bond(2, NC) = Reshape([1, 2, 3, 4, 5, 6, 2, 3, 4, 5, 6, 7, 7, 1, 2, 6, 1, 4, 4, 7, 3, 6], [2, NC])
  Real (Kind=dp), parameter :: gbond(NC) = [-0.5d0*dtau, -0.5d0*dtau, -0.5d0*dtau, -dtau, -dtau, -dtau, -dtau, 5.d-7, 5.d-7, &
       &                                    -0.5d0*dtau, 2.d-6]
  Type (Operator), dimension(:,:), allocatable :: Op_Tin, Op_Vin
  Type (RealExpOpT) :: el
  ! the reference's own description of every element: number of sites, sites, applied or not, upper triangle of the four matrices
  Integer :: nsite(NC, NFL), site(2, NC, NFL)
  Logical :: applied(NC, NFL)
  Real (Kind=dp) :: a11(4, NC, NFL), a12(4, NC, NFL), a22(4, NC, NFL)
  Real (Kind=dp) :: O2(2, 2), g, dev, devmax
  Complex (Kind=dp) :: Sq(NS, NS), Ref(NS, NS), Tall(NS, 4), TallRef(NS, 4), Wide(4, NS), WideRef(4, NS)
  Complex (Kind=dp) :: Big(2*NS, 2*NS), Big0(2*NS, 2*NS), Sec(NS, NS)
  Complex (Kind=dp) :: G4(NS, NS, NFL, NW), G4ref(NS, NS, NFL, NW), S3(NS, NS, NFL), S3out(NS, NS, NFL)
  Complex (Kind=dp) :: Sq0(NS, NS, 5), Keep(NS, NS, 5, NFL)
  Integer (Kind=int64) :: seed
  Integer :: i, k, nf, w, nchecks, nfail, ndetect
  Logical :: reverse, noskip, control, bitwise
  Character (len=16) :: arg

  Call get_command_argument(1, arg)
  If (all(trim(arg) /= [Character(len=5) :: 'plain', 'order', 'skip'])) then
     Write(error_unit, *) 'usage: 84-hop-checkerboard plain|order|skip'
     error stop 2
  endif
  reverse = trim(arg) == 'order'
  noskip  = trim(arg) == 'skip'
  control = reverse .or. noskip
  nchecks = 0; nfail = 0; ndetect = 0
  bitwise = .not. fuses_multiply_add()
  If (.not. bitwise) Write(*, '(A,ES8.1,A)') ' this build fuses a*b + c*d into a multiply-add: the checks compare within ', &
       & TOL_FMA, ' of the largest element, not bit for bit'
  seed = 20261216_int64

  ! ---- the model
  Call Fields_init(1.d0)
  Allocate(Op_Tin(NC, NFL), Op_Vin(1, NFL))
  Do nf = 1, NFL
     Do k = 1, NC
        g = gbond(k)
        If (k == NSPECIAL .and. (nf == 2 .or. nf == 3)) then
           Call Op_make(Op_Tin(k, nf), 1)
           Op_Tin(k, nf)%P(1) = 3
           Op_Tin(k, nf)%O(1, 1) = cmplx(0.7d0, 0.d0, dp)
           If (nf == 3) g = -dtau
        else
           Call Op_make(Op_Tin(k, nf), 2)
           Op_Tin(k, nf)%P = bond(:, k)
           Call bond_matrix(k, O2)
           Op_Tin(k, nf)%O = cmplx(O2, 0.d0, dp)
           If (k == NSPECIAL .and. nf == 4) g = 0.d0
        endif
        Op_Tin(k, nf)%g = cmplx(g, 0.d0, dp)
        Call Op_set(Op_Tin(k, nf))
     Enddo
     Call Op_make(Op_Vin(1, nf), 1)
     Op_Vin(1, nf)%P(1) = 1
     Op_Vin(1, nf)%O(1, 1) = (1.d0, 0.d0)
     Op_Vin(1, nf)%g = (0.1d0, 0.d0)
     Op_Vin(1, nf)%type = 2
     Call Op_set(Op_Vin(1, nf))
  Enddo
  Call Set_model_for_testing(NS, NFL, 2, 4, 0, .false., .false., Op_Tin, Op_Vin)
  Call Setup_flavor_map()
  Call Hop_mod_init

  ! ---- the reference's elements: own RealExpOpT of every operator; the matrices against the closed form
  devmax = 0.d0
  Do nf = 1, NFL
     Do k = 1, NC
        g = gbond(k)
        If (k == NSPECIAL .and. nf == 3) g = -dtau
        If (k == NSPECIAL .and. nf == 4) g = 0.d0
        applied(k, nf) = g*g > SKIP_BELOW
        nsite(k, nf) = Merge(1, 2, k == NSPECIAL .and. (nf == 2 .or. nf == 3))
        Call el%init(Op_T(k, nf))
        site(:, k, nf) = 3
        If (nsite(k, nf) == 2) site(:, k, nf) = bond(:, k)
        a12(:, k, nf) = 0.d0; a22(:, k, nf) = 0.d0
        a11(:, k, nf) = [el%mat(1, 1), el%invmat(1, 1), el%mat_1D2(1, 1), el%invmat_1D2(1, 1)]
        If (nsite(k, nf) == 2) then
           a12(:, k, nf) = [el%mat(1, 2), el%invmat(1, 2), el%mat_1D2(1, 2), el%invmat_1D2(1, 2)]
           a22(:, k, nf) = [el%mat(2, 2), el%invmat(2, 2), el%mat_1D2(2, 2), el%invmat_1D2(2, 2)]
        endif
        Call el%dealloc()
        Do i = 1, 4
           Call closed_form(k, nf, g * Merge(1.d0, -1.d0, Mod(i, 2) == 1) * Merge(1.d0, 0.5d0, i <= 2), dev, i)
           devmax = Max(devmax, dev)
        Enddo
     Enddo
  Enddo
  Write(*, '(A,ES10.2)') ' stored matrices against the closed form, largest relative difference: ', devmax
  If (.not. (devmax <= TOL_MATRIX) .and. .not. control) then      ! judged by the case plain only
     Write(error_unit, *) 'the stored matrices differ from the closed form of exp(g O)'
     error stop 1
  endif

  ! ---- the five multiplications, square matrix (the same matrix for every flavour)
  Do k = 1, 5
     Call fill(Sq0(:, :, k))
  Enddo
  Do nf = 1, NFL
     Do k = 1, 5
        Sq = Sq0(:, :, k)
        Ref = Sq
        Call code(Sq, nf, k)
        Call reference(Ref, nf, k)
        Call check(Sq, Ref, routine_name(k)//', square', nf)
        Keep(:, :, k, nf) = Sq
     Enddo
  Enddo
  ! ---- left products on a 7 x 4 matrix (even number of columns), right products on a 4 x 7 matrix
  Do nf = 1, NFL
     Do k = 1, 5
        If (k == 3 .or. k == 5) then
           Call fill(Wide)
           WideRef = Wide
           Call code(Wide, nf, k)
           Call reference(WideRef, nf, k)
           Call check(Wide, WideRef, routine_name(k)//', 4 x 7', nf)
        else
           Call fill(Tall)
           TallRef = Tall
           Call code(Tall, nf, k)
           Call reference(TallRef, nf, k)
           Call check(Tall, TallRef, routine_name(k)//', 7 x 4', nf)
        endif
     Enddo
  Enddo
  ! ---- a section with strides of a larger array; the elements outside the section stay as they were
  Do nf = 1, NFL
     Do k = 1, 5
        Call fill(Big)
        Big0 = Big
        Ref = Big(1:2*NS-1:2, 2:2*NS:2)
        Call code(Big(1:2*NS-1:2, 2:2*NS:2), nf, k)
        Call reference(Ref, nf, k)
        Sec = Big(1:2*NS-1:2, 2:2*NS:2)
        Call check(Sec, Ref, routine_name(k)//', section', nf)
        Big(1:2*NS-1:2, 2:2*NS:2) = Big0(1:2*NS-1:2, 2:2*NS:2)
        If (bit_differences(Big, Big0) /= 0 .and. .not. control) then
           Write(error_unit, *) routine_name(k), ', flavour ', nf, ': elements outside the section were changed'
           error stop 1
        endif
     Enddo
  Enddo
  ! ---- Hop_mod_Symm: per element, last to first, left mat_1D2 and then right invmat_1D2
  Do nf = 1, NFL
     Call fill(S3(:, :, nf))
  Enddo
  Call Hop_mod_Symm(S3out, S3, 1)
  Do nf = 1, NFL
     Ref = S3(:, :, nf)
     Call reference_symm(Ref, nf)
     Call check(S3out(:, :, nf), Ref, 'Hop_mod_Symm', nf)
  Enddo
  ! ---- the host variant of the slot propagate_slice, a group of two walkers, both directions
  Do k = 1, -1, -2
     Do w = 1, NW
        Do nf = 1, NFL
           Call fill(G4(:, :, nf, w))
        Enddo
     Enddo
     G4ref = G4
     Call Propagate_slice_host(G4, NS, NFL, NW, 1, k)
     Do w = 1, NW
        Do nf = 1, NFL
           If (k > 0) then
              Call reference(G4ref(:, :, nf, w), nf, 1)
              Call reference(G4ref(:, :, nf, w), nf, 5)
           else
              Call reference(G4ref(:, :, nf, w), nf, 3)
              Call reference(G4ref(:, :, nf, w), nf, 2)
           endif
           Call check(G4(:, :, nf, w), G4ref(:, :, nf, w), 'Propagate_slice_host, dir '//Merge('+1', '-1', k > 0), nf)
        Enddo
     Enddo
  Enddo
  ! ---- flavours 2 and 4 (element 8 skipped, but not a real two-site bond) give the bits of flavour 1
  If (.not. control) then
     Do nf = 2, 4, 2
        Do k = 1, 5
           Call check(Keep(:, :, k, nf), Keep(:, :, k, 1), routine_name(k)//', against flavour 1', nf)
        Enddo
     Enddo
  endif

  Call Clear_Ham_state()
  If (control) then
     If (ndetect == nchecks) then
        Write(error_unit, '(A,A,A,I0,A)') ' control ', trim(arg), ' seen by all ', nchecks, ' checks (the test is to fail)'
        error stop 1
     endif
     Write(*, '(A,A,A,I0,A,I0,A)') ' control ', trim(arg), ' NOT SEEN: only ', ndetect, ' of ', nchecks, ' checks differ'
  else
     If (nfail > 0) then
        Write(error_unit, '(A,I0,A,I0,A)') ' 84-hop-checkerboard: ', nfail, ' of ', nchecks, ' checks failed'
        error stop 1
     endif
     If (bitwise) then
        Write(*, '(A,I0,A)') ' PASS: 84-hop-checkerboard, ', nchecks, ' checks agree bit for bit'
     else
        Write(*, '(A,I0,A,ES8.1)') ' PASS: 84-hop-checkerboard, ', nchecks, ' checks agree within ', TOL_FMA
     endif
  endif

Contains

  !> The real symmetric 2 x 2 matrix of bond k: own hopping, two different on-site terms.
  Subroutine bond_matrix(k_, O)
    Integer, intent(in) :: k_
    Real (Kind=dp), intent(out) :: O(2, 2)
    O(1, 1) = 0.15d0 * cos(1.7d0 * k_)
    O(2, 2) = -0.2d0 * sin(0.9d0 * k_ + 0.4d0)
    O(1, 2) = -(1.d0 + 0.07d0 * k_)
    O(2, 1) = O(1, 2)
  end Subroutine bond_matrix

  !> Relative difference of the stored upper triangle (matrix m of element k_, flavour nf_) from exp(gg O) in closed form:
  !> O = c 1 + (d, b; b, -d), r = sqrt(d^2 + b^2): exp(gg O) = e^(gg c) [cosh(gg r) 1 + sinh(gg r)/r (d, b; b, -d)].
  Subroutine closed_form(k_, nf_, gg, dev_, m)
    Integer, intent(in) :: k_, nf_, m
    Real (Kind=dp), intent(in) :: gg
    Real (Kind=dp), intent(out) :: dev_
    Real (Kind=dp) :: O(2, 2), c, d, b, r, e11, e12, e22
    If (nsite(k_, nf_) == 1) then
       e11 = exp(gg * 0.7d0)
       dev_ = abs(a11(m, k_, nf_) - e11) / e11
       return
    endif
    Call bond_matrix(k_, O)
    c = 0.5d0 * (O(1, 1) + O(2, 2)); d = 0.5d0 * (O(1, 1) - O(2, 2)); b = O(1, 2)
    r = sqrt(d*d + b*b)
    e11 = exp(gg * c) * (cosh(gg * r) + sinh(gg * r) / r * d)
    e22 = exp(gg * c) * (cosh(gg * r) - sinh(gg * r) / r * d)
    e12 = exp(gg * c) * sinh(gg * r) / r * b
    dev_ = Max(abs(a11(m, k_, nf_) - e11), abs(a22(m, k_, nf_) - e22), abs(a12(m, k_, nf_) - e12)) / Max(abs(e11), abs(e22))
  end Subroutine closed_form

  !> Pseudo-random numbers in (-1/2, 1/2) (own linear congruential generator: the same matrices in every build).
  Subroutine fill(M)
    Complex (Kind=dp), intent(out) :: M(:, :)
    Integer :: i_, j_
    Real (Kind=dp) :: x, y
    Do j_ = 1, size(M, 2)
       Do i_ = 1, size(M, 1)
          seed = Mod(seed * 1103515245_int64 + 12345_int64, 2147483648_int64)
          x = real(seed, dp) / 2147483648.d0 - 0.5d0
          seed = Mod(seed * 1103515245_int64 + 12345_int64, 2147483648_int64)
          y = real(seed, dp) / 2147483648.d0 - 0.5d0
          M(i_, j_) = cmplx(x, y, dp)
       Enddo
    Enddo
  end Subroutine fill

  Function routine_name(k_) result(name)
    Integer, intent(in) :: k_
    Character (len=16) :: name
    Select case (k_)
    case (1); name = 'Hop_mod_mmthr'
    case (2); name = 'Hop_mod_mmthr_m1'
    case (3); name = 'Hop_mod_mmthl'
    case (4); name = 'Hop_mod_mmthlc'
    case default; name = 'Hop_mod_mmthl_m1'
    end select
  end Function routine_name

  !> The code under test: routine k_ of Hop_mod on M.
  Subroutine code(M, nf_, k_)
    Complex (Kind=dp), intent(inout) :: M(:, :)
    Integer, intent(in) :: nf_, k_
    Select case (k_)
    case (1); Call Hop_mod_mmthr   (M, nf_, 1)
    case (2); Call Hop_mod_mmthr_m1(M, nf_, 1)
    case (3); Call Hop_mod_mmthl   (M, nf_, 1)
    case (4); Call Hop_mod_mmthlc  (M, nf_, 1)
    case default; Call Hop_mod_mmthl_m1(M, nf_, 1)
    end select
  end Subroutine code

  !> The reference of routine k_: side, matrix and order of the elements as in the table at the top (a control turns the order).
  Subroutine reference(M, nf_, k_)
    Complex (Kind=dp), intent(inout) :: M(:, :)
    Integer, intent(in) :: nf_, k_
    Logical :: left, descending
    Integer :: m_, n, n0, n1, nstep
    left = k_ == 1 .or. k_ == 2 .or. k_ == 4
    m_ = Merge(INVMAT, MAT, k_ == 2 .or. k_ == 5)
    descending = k_ == 1 .or. k_ == 5
    If (reverse) descending = .not. descending
    n0 = Merge(NC, 1, descending); n1 = Merge(1, NC, descending); nstep = Merge(-1, 1, descending)
    Do n = n0, n1, nstep
       Call one_element(M, nf_, n, m_, left)
    Enddo
  end Subroutine reference

  !> The reference of Hop_mod_Symm.
  Subroutine reference_symm(M, nf_)
    Complex (Kind=dp), intent(inout) :: M(:, :)
    Integer, intent(in) :: nf_
    Integer :: n, n0, n1, nstep
    n0 = Merge(1, NC, reverse); n1 = Merge(NC, 1, reverse); nstep = Merge(1, -1, reverse)
    Do n = n0, n1, nstep
       Call one_element(M, nf_, n, MAT_HALF, .true.)
       Call one_element(M, nf_, n, INVMAT_HALF, .false.)
    Enddo
  end Subroutine reference_symm

  !> One element on M with explicit arithmetic: the two rows (left) or columns of its sites, or the one row or column scaled.
  Subroutine one_element(M, nf_, n, m_, left)
    Complex (Kind=dp), intent(inout) :: M(:, :)
    Integer, intent(in) :: nf_, n, m_
    Logical, intent(in) :: left
    Complex (Kind=dp) :: z1, z2
    Real (Kind=dp) :: b11, b12, b22
    Integer :: p1, p2, i_
    If (.not. (applied(n, nf_) .or. noskip)) return
    p1 = site(1, n, nf_); p2 = site(2, n, nf_)
    b11 = a11(m_, n, nf_); b12 = a12(m_, n, nf_); b22 = a22(m_, n, nf_)
    If (nsite(n, nf_) == 1) then
       If (left) then
          Do i_ = 1, size(M, 2)
             M(p1, i_) = cmplx(b11 * real(M(p1, i_)), b11 * aimag(M(p1, i_)), dp)
          Enddo
       else
          Do i_ = 1, size(M, 1)
             M(i_, p1) = cmplx(b11 * real(M(i_, p1)), b11 * aimag(M(i_, p1)), dp)
          Enddo
       endif
    elseif (left) then
       Do i_ = 1, size(M, 2)
          z1 = M(p1, i_); z2 = M(p2, i_)
          M(p1, i_) = b11 * z1 + b12 * z2
          M(p2, i_) = b12 * z1 + b22 * z2
       Enddo
    else
       Do i_ = 1, size(M, 1)
          z1 = M(i_, p1); z2 = M(i_, p2)
          M(i_, p1) = b11 * z1 + b12 * z2
          M(i_, p2) = b12 * z1 + b22 * z2
       Enddo
    endif
  end Subroutine one_element

  !> .true. if this compilation evaluates a*b + c*d with a fused multiply-add. The two products are equal and opposite and
  !> not representable (1 + 2^-30 squared): rounded one by one they cancel, with one of them fused 2^-60 is left over.
  Logical Function fuses_multiply_add()
    Real (Kind=dp), volatile :: a, b, c, d
    Real (Kind=dp) :: r
    a = 1.d0 + 2.d0**(-30); b = a; c = -a; d = a
    r = a*b + c*d
    fuses_multiply_add = r /= 0.d0
  end Function fuses_multiply_add

  !> Number of real and imaginary parts of A whose bit pattern differs from that of B.
  Integer Function bit_differences(A, B)
    Complex (Kind=dp), intent(in) :: A(:, :), B(:, :)
    Integer :: i_, j_
    bit_differences = 0
    Do j_ = 1, size(A, 2)
       Do i_ = 1, size(A, 1)
          If (transfer(real(A(i_, j_)), 0_int64) /= transfer(real(B(i_, j_)), 0_int64)) bit_differences = bit_differences + 1
          If (transfer(aimag(A(i_, j_)), 0_int64) /= transfer(aimag(B(i_, j_)), 0_int64)) bit_differences = bit_differences + 1
       Enddo
    Enddo
  end Function bit_differences

  Subroutine check(A, B, label, nf_)
    Complex (Kind=dp), intent(in) :: A(:, :), B(:, :)
    Character (len=*), intent(in) :: label
    Integer, intent(in) :: nf_
    Integer :: nd
    Logical :: differ
    nd = bit_differences(A, B)
    nchecks = nchecks + 1
    If (bitwise) then
       differ = nd /= 0
    else
       differ = .not. (maxval(abs(A - B)) <= TOL_FMA * maxval(abs(B)))
    endif
    If (differ) then
       nfail = nfail + 1
       ndetect = ndetect + 1
       If (.not. control) Write(*, '(A,A,A,I0,A,I0,A,I0,A,ES10.2)') ' FAIL: ', trim(label), ', flavour ', nf_, &
            & ': ', nd, ' of ', 2 * size(A), ' numbers differ, largest difference ', maxval(abs(A - B))
    endif
  end Subroutine check

end Program Hop_checkerboard
