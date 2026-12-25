!> @brief Gather and flush of a block of vertex visits for a walker group (gpu_tile_flush_mod, luisthremer/ALF#510).
!> @details Usage: tile_flush [check|trace|idle]
!>   check (default)  Random complex Green functions, 1, 2 and 4 walkers, one and two flavours and one computed flavour of two,
!>            tiles of 1, 2, 5 and 8 sites (8 = capacity) with an own random site list per walker, also of unequal size.
!>     gathered  GS, C, R against direct indexing, bit for bit.
!>     factors   random factors of rank 0, 1, k. Reference: the formula of the flush with factors embedded in n x n
!>               matrices, products by the external zgemm.
!>     visits    a chain of wraps and accepted visits done on the full matrix, visit by visit, against the same chain done
!>               on the tile and one flush. The reference uses neither the factors nor the formula of the flush.
!>     mask      an inactive walker keeps every bit of G (G holds negative zeros), one, all or idle ones without sites.
!>     padding   ldg > n, mb > k: NaN in every padding of G, tile and factors, invalid numbers in the site lists. It must
!>               neither reach a result nor be overwritten.
!>     group     one group of four against four groups of one, bit for bit.
!>     fits      the capacity rule at its limits.
!>   trace    One gather and one flush on each path between marks on standard error, to count launches
!>            (LIBOMPTARGET_KERNEL_TRACE=1) and copies (LIBOMPTARGET_INFO=32; one variable at a time).
!>   idle     A walker without sites declared active: the flush must stop.
!> Bound, fixed before the first run: |x - y| <= 1e-12 max(1, |y|) per entry. The factors are scaled so that the sum of the
!> magnitudes behind an entry stays below about 10; the worst-case rounding error of two nested sums of k <= 8 terms, about
!> (4 k + 8) 1.1e-16 times that, is 5e-14. The bound leaves a factor of 20 for the chain of 8 visits in the reference.
!> On a device the host copies are overwritten after the upload, so a kernel that works on host data fails (flav, k and
!> kpad stay: the module reads them on the host).
Program tile_flush_test
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  Use omp_lib, only: omp_is_initial_device
  Use comm_mod, only: comm_init, comm_finalize
  Use accelerate_mod, only: Accel_init, Accel_backend
  Use gpu_tile_flush_mod, only: tile_work_t, Tile_gather, Tile_flush, Tile_visit_fits
  Implicit none

  Integer, parameter :: dp = Kind(0.d0), i8 = int64
  Integer, parameter :: GATHERED = 1, FACTORS = 2, VISITS = 3, MASK = 4, PADDING = 5, GROUP = 6, FITS = 7, NKIND = 7
  Character (len=8), parameter :: names(NKIND) = [Character (len=8) :: 'gathered', 'factors', 'visits', 'mask', 'padding', &
       & 'group', 'fits']
  Real (dp), parameter :: TOL = 1.d-12
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0), junk = (-7.d0,32.d0)
  Integer :: checks(NKIND), bad(NKIND), i, seed_size
  Real (dp) :: worst
  Complex (dp) :: nan, minus_zero
  Logical :: initial
  Character (len=16) :: mode
  External :: zgemm

  Type :: block_t       ! input of one block of a group, padding poisoned
     Integer :: n, mb, ldg, nfl, nw, kpad
     Integer, allocatable :: flav(:), sites(:,:), k(:), active(:)
     Complex (dp), allocatable :: G(:,:,:), GS(:,:,:,:), A(:,:,:,:), B(:,:,:,:), K_RR(:,:,:,:)
  End Type block_t

  Call comm_init()
  Call Accel_init()
  mode = 'check'
  If (command_argument_count() >= 1) Call get_command_argument(1, mode)
  !$omp target map(from: initial)
  initial = omp_is_initial_device()
  !$omp end target
  Write (*,'(3A,L1)') 'backend = ', trim(Accel_backend()), ' initial device=', initial
  Call random_seed(size=seed_size)
  Call random_seed(put=[(31*i + 7, i=1,seed_size)])
  nan = cmplx(ieee_value(1.d0, ieee_quiet_nan), ieee_value(1.d0, ieee_quiet_nan), dp)
  minus_zero = cmplx(transfer(ibset(0_i8,63), 0.d0), transfer(ibset(0_i8,63), 0.d0), dp)   ! by its bits: fast math
  checks = 0; bad = 0; worst = 0.d0
  Call note(MASK, transfer(dble(minus_zero), 0_i8) < 0 .and. transfer(aimag(minus_zero), 0_i8) < 0, 'no negative zero')
  If (initial .and. trim(Accel_backend()) /= 'host') Then
     Write (*,'(A)') 'tile flush test FAILED: no offload device, the target regions run on the host'
  Else
     Select Case (trim(mode))
     Case ('check')
        Call check_all()
        Do i = 1, NKIND
           Write (*,'(2A,I9,A,I7)') names(i), ': checks', checks(i), '  failed', bad(i)
        Enddo
        Write (*,'(A,ES10.3)') 'largest difference / max(1,|reference|) =', worst
        If (all(bad == 0) .and. all(checks > 0)) Then
           Write (*,'(A)') 'tile flush test PASSED'
        Else
           Write (*,'(A)') 'tile flush test FAILED'
        Endif
     Case ('trace')
        Call trace()
     Case ('idle')
        Call idle()
     Case default
        Write (*,'(A)') 'tile flush test FAILED: unknown mode'
     End Select
  Endif
  Call comm_finalize()

Contains

  Subroutine check_all()
    Integer, parameter :: ks(4) = [1, 2, 5, 8], widths(3) = [1, 2, 4]
    Integer :: ik, iw, ifl, r, uneven, n
    Do iw = 1, size(widths)
       Do ifl = 1, 3
          Do ik = 1, size(ks)
             Do uneven = 0, 1
                Do r = 0, 3                     ! rank 0, 1, k; 3: chain of visits
                   Call check_case(24, 8, 27, ifl, widths(iw), ks(ik), uneven == 1, r)
                Enddo
             Enddo
          Enddo
          Do r = 0, 3
             n = 6                              ! fewer sites than the capacity; ldg = n
             Call check_case(n, 8, n, ifl, widths(iw), n, .false., r)
             Call check_case(71, 11, 75, ifl, widths(iw), 8, .true., r)
          Enddo
       Enddo
    Enddo
    Call check_fits()
  End Subroutine check_all

  Subroutine note(kind_no, ok, what)
    Integer, intent(in) :: kind_no
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    checks(kind_no) = checks(kind_no) + 1
    If (ok) Return
    bad(kind_no) = bad(kind_no) + 1
    If (bad(kind_no) <= 5) Write (*,'(4A)') 'FAIL: ', trim(names(kind_no)), ' ', what
  End Subroutine note

  !> equality of the bits: tells NaN and the sign of a zero, also with fast math
  Elemental Logical Function same(x, y)
    Complex (dp), intent(in) :: x, y
    same = transfer(dble(x), 0_i8) == transfer(dble(y), 0_i8) .and. transfer(aimag(x), 0_i8) == transfer(aimag(y), 0_i8)
  End Function same

  !> the exponent bits are not all set
  Elemental Logical Function finite(x)
    Complex (dp), intent(in) :: x
    Integer (i8), parameter :: expo = int(z'7FF0000000000000', i8)
    finite = iand(transfer(dble(x), 0_i8), expo) /= expo .and. iand(transfer(aimag(x), 0_i8), expo) /= expo
  End Function finite

  Function rnd(n1, n2) Result(x)
    Integer, intent(in) :: n1, n2
    Complex (dp) :: x(n1,n2)
    Real (dp) :: re(n1,n2), im(n1,n2)
    Call random_number(re)
    Call random_number(im)
    x = cmplx(re - 0.5d0, im - 0.5d0, dp)
  End Function rnd

  Function unit(n) Result(x)
    Integer, intent(in) :: n
    Complex (dp) :: x(n,n)
    Integer :: j
    x = zero
    Do j = 1, n
       x(j,j) = one
    Enddo
  End Function unit

  Subroutine new_block(c, n, mb, ldg, layout, nw, kmax, uneven)
    Type (block_t), intent(out) :: c
    Integer, intent(in) :: n, mb, ldg, layout, nw, kmax
    Logical, intent(in) :: uneven
    Integer :: w, p, j, m, tmp, perm(n)
    Real (dp) :: x
    c%n = n; c%mb = mb; c%ldg = ldg; c%nw = nw
    Select Case (layout)
    Case (1)
       c%nfl = 1; c%flav = [1]
    Case (2)
       c%nfl = 2; c%flav = [1, 2]
    Case default                                ! the first flavour is reconstructed by symmetry, not computed
       c%nfl = 2; c%flav = [2]
    End Select
    Allocate (c%sites(mb,nw), c%k(nw), c%active(nw), c%G(ldg,ldg,c%nfl*nw), c%GS(mb,mb,size(c%flav),nw), &
         & c%A(mb,mb,size(c%flav),nw), c%B(mb,mb,size(c%flav),nw), c%K_RR(mb,mb,size(c%flav),nw))
    c%sites = -999
    c%active = 1
    c%G = nan; c%GS = nan; c%A = nan; c%B = nan; c%K_RR = nan
    Do p = 1, c%nfl*nw
       c%G(1:n,1:n,p) = rnd(n, n)
       Do j = 1, n, 3
          c%G(j,1+mod(5*j,n),p) = minus_zero
       Enddo
    Enddo
    Do w = 1, nw
       c%k(w) = kmax
       If (uneven) c%k(w) = max(1, kmax - w + 1)
       perm = [(j, j=1,n)]
       Do j = 1, c%k(w)
          Call random_number(x)
          m = min(n, j + int(x*(n-j+1)))
          tmp = perm(j); perm(j) = perm(m); perm(m) = tmp
       Enddo
       c%sites(1:c%k(w),w) = perm(1:c%k(w))
    Enddo
    c%kpad = maxval(c%k)
    If (uneven) c%kpad = min(mb, n)             ! padded to the capacity
  End Subroutine new_block

  Subroutine check_case(n, mb, ldg, layout, nw, kmax, uneven, r)
    Integer, intent(in) :: n, mb, ldg, layout, nw, kmax, r
    Logical, intent(in) :: uneven
    Type (block_t) :: c, s
    Complex (dp), allocatable :: ref(:,:,:), out(:,:,:), alone(:,:,:)
    Integer :: w, f, p, k, path, off, kind_no
    Logical :: every
    Character (len=60) :: what
    Write (what,'(A,8(1X,I0))') 'n mb layout nw k uneven rank/chain', n, mb, layout, nw, kmax, merge(1,0,uneven), r
    Call new_block(c, n, mb, ldg, layout, nw, kmax, uneven)
    ref = c%G
    Do w = 1, nw
       Do f = 1, size(c%flav)
          p = c%flav(f) + (w-1)*c%nfl
          k = c%k(w)
          If (r == 3) Then
             Call chain(n, k, c%sites(1:k,w), ref(1:n,1:n,p), c%GS(1:k,1:k,f,w), c%A(1:k,1:k,f,w), c%B(1:k,1:k,f,w), &
                  & c%K_RR(1:k,1:k,f,w))
          Else
             Call random_factors(c, k, merge(k, r, r == 2), f, w, p)
             Call embedded(n, k, c%sites(1:k,w), ref(1:n,1:n,p), c%GS(1:k,1:k,f,w), c%A(1:k,1:k,f,w), c%B(1:k,1:k,f,w), &
                  & c%K_RR(1:k,1:k,f,w))
          Endif
       Enddo
    Enddo
    kind_no = merge(VISITS, FACTORS, r == 3)

    Do path = 1, 2
       every = path == 1
       c%active = merge(0, 1, every)            ! not read on the path for all walkers
       out = c%G
       Call run(c, every, out, what)
       Do w = 1, nw
          Call compare(c, w, out, ref, kind_no, what)
       Enddo
       If (nw == 4) Then
          Do w = 1, nw
             Call member(c, w, s)
             alone = s%G
             Call run(s, every, alone, what)
             Call note(GROUP, all(same(alone, out(:,:,(w-1)*c%nfl+1:w*c%nfl))), what)
          Enddo
       Endif
    Enddo

    Do off = 0, 2                               ! every second walker, all, all and without sites
       c%active = 0
       If (off == 0) c%active(2::2) = 1
       If (off == 2) c%k = 0
       out = c%G
       Call run(c, .false., out, what)
       Do w = 1, nw
          If (c%active(w) == 1) Then
             Call compare(c, w, out, ref, MASK, what)
          Else
             Call note(MASK, all(same(out(:,:,(w-1)*c%nfl+1:w*c%nfl), c%G(:,:,(w-1)*c%nfl+1:w*c%nfl))), what)
          Endif
       Enddo
    Enddo
  End Subroutine check_case

  !> the group of one that holds walker w of c
  Subroutine member(c, w, s)
    Type (block_t), intent(in) :: c
    Integer, intent(in) :: w
    Type (block_t), intent(out) :: s
    s%n = c%n; s%mb = c%mb; s%ldg = c%ldg; s%nfl = c%nfl; s%nw = 1; s%kpad = c%kpad
    s%flav = c%flav
    s%sites = c%sites(:,w:w)
    s%k = c%k(w:w)
    s%active = c%active(w:w)
    s%G = c%G(:,:,(w-1)*c%nfl+1:w*c%nfl)
    s%GS = c%GS(:,:,:,w:w)
    s%A = c%A(:,:,:,w:w)
    s%B = c%B(:,:,:,w:w)
    s%K_RR = c%K_RR(:,:,:,w:w)
  End Subroutine member

  !> G of walker w: the computed planes against ref, the other planes and the padding bit for bit
  Subroutine compare(c, w, out, ref, kind_no, what)
    Type (block_t), intent(in) :: c
    Integer, intent(in) :: w, kind_no
    Complex (dp), intent(in) :: out(:,:,:), ref(:,:,:)
    Character (len=*), intent(in) :: what
    Integer :: nf, p, n
    Real (dp) :: diff
    n = c%n
    Do nf = 1, c%nfl
       p = nf + (w-1)*c%nfl
       If (any(c%flav == nf)) Then
          diff = huge(1.d0)
          If (all(finite(out(1:n,1:n,p)))) diff = maxval(abs(out(1:n,1:n,p) - ref(1:n,1:n,p))/max(1.d0, abs(ref(1:n,1:n,p))))
          worst = max(worst, diff)
          Call note(kind_no, diff <= TOL, what)
       Else
          Call note(kind_no, all(same(out(1:n,1:n,p), c%G(1:n,1:n,p))), what//' other flavour')
       Endif
       Call note(PADDING, all(same(out(n+1:,:,p), c%G(n+1:,:,p))) .and. all(same(out(:,n+1:,p), c%G(:,n+1:,p))), what//' G')
    Enddo
  End Subroutine compare

  !> K of rank r, A and B = 1 + rank r, any GS; rank 0: a block without a change
  Subroutine random_factors(c, k, r, f, w, p)
    Type (block_t), intent(inout) :: c
    Integer, intent(in) :: k, r, f, w, p
    If (r == 0) Then
       c%K_RR(1:k,1:k,f,w) = zero
       c%A(1:k,1:k,f,w) = unit(k)
       c%B(1:k,1:k,f,w) = unit(k)
       c%GS(1:k,1:k,f,w) = c%G(c%sites(1:k,w),c%sites(1:k,w),p)
    Else
       c%K_RR(1:k,1:k,f,w) = matmul(rnd(k,r), rnd(r,k))
       c%A(1:k,1:k,f,w) = unit(k) + matmul(rnd(k,r), rnd(r,k))
       c%B(1:k,1:k,f,w) = unit(k) + matmul(rnd(k,r), rnd(r,k))
       c%GS(1:k,1:k,f,w) = rnd(k,k)
    Endif
  End Subroutine random_factors

  !> G by the formula of the flush, with the factors in n x n matrices
  Subroutine embedded(n, k, S, G, GS, A, B, K_RR)
    Integer, intent(in) :: n, k, S(k)
    Complex (dp), intent(inout) :: G(:,:)
    Complex (dp), intent(in) :: GS(:,:), A(:,:), B(:,:), K_RR(:,:)
    Complex (dp) :: old(n,n), big(n,n), tmp(n,n), new(n,n), col(n,n), row(n,n)
    old = G
    big = zero
    big(S,S) = K_RR
    Call zgemm('N', 'N', n, n, n, one, old, n, big, n, zero, tmp, n)
    new = G
    Call zgemm('N', 'N', n, n, n, one, tmp, n, old, n, one, new, n)
    big = zero
    big(S,S) = A
    Call zgemm('N', 'N', n, n, n, one, old, n, big, n, zero, col, n)
    big(S,S) = B
    Call zgemm('N', 'N', n, n, n, one, big, n, old, n, zero, row, n)
    new(:,S) = col(:,S)
    new(S,:) = row(S,:)
    new(S,S) = GS
    G = new
  End Subroutine embedded

  !> k visits with one or two sites of S, each a wrap and (two of three) an accepted update: on the full G and on the tile
  Subroutine chain(n, k, S, G, GS, A, B, K_RR)
    Integer, intent(in) :: n, k, S(k)
    Complex (dp), intent(inout) :: G(:,:)
    Complex (dp), intent(out) :: GS(:,:), A(:,:), B(:,:), K_RR(:,:)
    Integer :: v, m
    GS = G(S,S)
    A = unit(k); B = unit(k); K_RR = zero
    Do v = 1, k
       m = merge(1, 2, k == 1 .or. mod(v,2) == 0)
       If (m == 1) Then
          Call visit(n, k, 1, S, [v], mod(v,3) /= 0, G, GS, A, B, K_RR)
       Else
          Call visit(n, k, 2, S, [v, 1 + mod(v,k)], mod(v,3) /= 0, G, GS, A, B, K_RR)
       Endif
    Enddo
  End Subroutine chain

  Subroutine visit(n, k, m, S, P, accept, G, GS, A, B, K_RR)
    Integer, intent(in) :: n, k, m, S(k), P(m)
    Logical, intent(in) :: accept
    Complex (dp), intent(inout) :: G(:,:), GS(:,:), A(:,:), B(:,:), K_RR(:,:)
    Complex (dp) :: E(m,m), F(m,m), X(m,m), T(m,m), full(n,n), left(n,m), right(m,n), ones(n,n), tile1(k,k)
    Complex (dp) :: cc(k,m), tt(m,k), aa(k,m), bb(m,k)
    E = unit(m) + 0.4d0*rnd(m,m)
    F = unit(m) + 0.4d0*rnd(m,m)
    X = 0.5d0*rnd(m,m)
    T = 0.5d0*rnd(m,m)
    G(S(P),:) = matmul(E, G(S(P),:))
    G(:,S(P)) = matmul(G(:,S(P)), F)
    GS(P,:) = matmul(E, GS(P,:))
    GS(:,P) = matmul(GS(:,P), F)
    A(:,P) = matmul(A(:,P), F)
    B(P,:) = matmul(E, B(P,:))
    If (.not. accept) Return
    ones = unit(n)
    left = matmul(G(:,S(P)), X)
    right = matmul(T, ones(S(P),:) - G(S(P),:))
    full = matmul(left, right)
    G = G - full
    tile1 = unit(k)
    cc = matmul(GS(:,P), X)
    tt = matmul(T, tile1(P,:) - GS(P,:))
    aa = matmul(A(:,P), X)
    bb = matmul(T, B(P,:))
    GS = GS - matmul(cc, tt)
    A = A - matmul(aa, tt)
    B = B + matmul(cc, bb)
    K_RR = K_RR + matmul(aa, bb)
  End Subroutine visit

  !> gather and flush of the group as block 2 of 3; the other blocks hold invalid sites
  Subroutine run(c, every, G, what)
    Type (block_t), intent(in) :: c
    Logical, intent(in) :: every
    Complex (dp), intent(inout) :: G(:,:,:)
    Character (len=*), intent(in) :: what
    Type (tile_work_t) :: t
    Call open_tile(c, t, G)
    Call Tile_gather(t, 2, G, c%ldg, c%nfl)
    Call from_z(size(t%GS), t%GS)
    Call from_z(size(t%C), t%C)
    Call from_z(size(t%R), t%R)
    Call check_gathered(c, t, what)
    Call put_factors(c, t)
    Call Tile_flush(t, 2, G, c%ldg, c%nfl, every)
    Call from_z(size(G), G)
    Call from_z(size(t%GS), t%GS)
    Call from_z(size(t%W), t%W)
    Call note(PADDING, all(same(t%GS, c%GS)) .and. all(same(t%W(:,c%kpad+1:,:,:), nan)), what//' after the flush')
    Call close_tile(t, G)
  End Subroutine run

  Subroutine open_tile(c, t, G)
    Type (block_t), intent(in) :: c
    Type (tile_work_t), intent(inout) :: t
    Complex (dp), intent(inout) :: G(:,:,:)
    Call t%alloc(c%n, c%mb, c%flav, c%nw, 3)
    t%sites = -999
    t%sites(:,:,2) = c%sites
    t%k(:,2) = c%k
    t%kpad(2) = c%kpad
    t%active = c%active
    t%GS = nan; t%A = nan; t%B = nan; t%K_RR = nan; t%C = nan; t%R = nan; t%W = nan
    Call map_i(size(t%flav), t%flav)
    Call map_i(size(t%sites), t%sites)
    Call map_i(size(t%k), t%k)
    Call map_i(size(t%active), t%active)
    Call map_z(size(t%GS), t%GS)
    Call map_z(size(t%A), t%A)
    Call map_z(size(t%B), t%B)
    Call map_z(size(t%K_RR), t%K_RR)
    Call map_z(size(t%C), t%C)
    Call map_z(size(t%R), t%R)
    Call map_z(size(t%W), t%W)
    Call map_z(size(G), G)
    If (initial) Return
    t%sites = 1; t%active = 1 - c%active        ! flav, k and kpad are read on the host too
    t%GS = junk; t%C = junk; t%R = junk; t%W = junk
    G = junk
  End Subroutine open_tile

  Subroutine put_factors(c, t)
    Type (block_t), intent(in) :: c
    Type (tile_work_t), intent(inout) :: t
    t%GS = c%GS; t%A = c%A; t%B = c%B; t%K_RR = c%K_RR
    Call to_z(size(t%GS), t%GS)
    Call to_z(size(t%A), t%A)
    Call to_z(size(t%B), t%B)
    Call to_z(size(t%K_RR), t%K_RR)
    If (initial) Return
    t%GS = junk; t%A = junk; t%B = junk; t%K_RR = junk
  End Subroutine put_factors

  Subroutine close_tile(t, G)
    Type (tile_work_t), intent(inout) :: t
    Complex (dp), intent(inout) :: G(:,:,:)
    Call unmap_i(size(t%flav), t%flav)
    Call unmap_i(size(t%sites), t%sites)
    Call unmap_i(size(t%k), t%k)
    Call unmap_i(size(t%active), t%active)
    Call unmap_z(size(t%GS), t%GS)
    Call unmap_z(size(t%A), t%A)
    Call unmap_z(size(t%B), t%B)
    Call unmap_z(size(t%K_RR), t%K_RR)
    Call unmap_z(size(t%C), t%C)
    Call unmap_z(size(t%R), t%R)
    Call unmap_z(size(t%W), t%W)
    Call unmap_z(size(G), G)
    Call t%dealloc()
  End Subroutine close_tile

  Subroutine check_gathered(c, t, what)
    Type (block_t), intent(in) :: c
    Type (tile_work_t), intent(in) :: t
    Character (len=*), intent(in) :: what
    Integer :: w, f, p, k, n
    n = c%n
    Do w = 1, c%nw
       k = c%k(w)
       Do f = 1, size(c%flav)
          p = c%flav(f) + (w-1)*c%nfl
          Call note(GATHERED, all(same(t%GS(1:k,1:k,f,w), c%G(c%sites(1:k,w),c%sites(1:k,w),p))), what//' GS')
          Call note(GATHERED, all(same(t%C(:,1:k,f,w), c%G(1:n,c%sites(1:k,w),p))), what//' C')
          Call note(GATHERED, all(same(t%R(1:k,:,f,w), c%G(c%sites(1:k,w),1:n,p))), what//' R')
          Call note(PADDING, all(same(t%GS(k+1:,:,f,w), nan)) .and. all(same(t%GS(:,k+1:,f,w), nan)) .and. &
               & all(same(t%C(:,k+1:c%kpad,f,w), zero)) .and. all(same(t%C(:,c%kpad+1:,f,w), nan)) .and. &
               & all(same(t%R(k+1:c%kpad,:,f,w), zero)) .and. all(same(t%R(c%kpad+1:,:,f,w), nan)), what//' gather')
       Enddo
    Enddo
  End Subroutine check_gathered

  Subroutine check_fits()
    Call note(FITS, Tile_visit_fits(8, 0, 1, 0, 1, 0), 'first visit')
    Call note(FITS, Tile_visit_fits(8, 6, 2, 0, 1, 1), 'sites at the capacity')
    Call note(FITS, .not. Tile_visit_fits(8, 7, 2, 0, 1, 1), 'one site too many')
    Call note(FITS, Tile_visit_fits(8, 2, 0, 6, 2, 3), 'pending columns at the capacity')
    Call note(FITS, .not. Tile_visit_fits(8, 2, 0, 7, 2, 3), 'one pending column too many')
    Call note(FITS, Tile_visit_fits(8, 2, 0, 0, 0, 7), 'visits at the capacity')
    Call note(FITS, .not. Tile_visit_fits(8, 2, 0, 0, 0, 8), 'one visit too many')
  End Subroutine check_fits

  Subroutine trace()
    Type (block_t) :: c
    Type (tile_work_t) :: t
    Complex (dp), allocatable :: G(:,:,:)
    Integer :: round, w, f
    Call new_block(c, 64, 8, 66, 2, 4, 8, .false.)
    Do w = 1, 4
       Do f = 1, 2
          Call random_factors(c, 8, 8, f, w, f + (w-1)*2)
       Enddo
    Enddo
    G = c%G
    Call open_tile(c, t, G)
    Do round = 1, 2                             ! the first round holds the start-up of the runtime
       Call mark('gather', round)
       Call Tile_gather(t, 2, G, c%ldg, c%nfl)
       Call mark('factors to the device (test)', round)
       Call put_factors(c, t)
       Call mark('flush, all active', round)
       Call Tile_flush(t, 2, G, c%ldg, c%nfl, .true.)
       Call mark('flush, mask', round)
       Call Tile_flush(t, 2, G, c%ldg, c%nfl, .false.)
       Call mark('end', round)
    Enddo
    Call close_tile(t, G)
    Write (*,'(A)') 'tile flush trace done'
  End Subroutine trace

  Subroutine mark(what, round)
    Character (len=*), intent(in) :: what
    Integer, intent(in) :: round
    Write (error_unit,'(3A,I0)') '#MARK ', what, ' round ', round
    Flush (error_unit)
  End Subroutine mark

  Subroutine idle()
    Type (block_t) :: c
    Type (tile_work_t) :: t
    Complex (dp), allocatable :: G(:,:,:)
    Call new_block(c, 8, 4, 8, 1, 2, 3, .false.)
    c%k(2) = 0
    G = c%G
    Call open_tile(c, t, G)
    Call Tile_gather(t, 2, G, c%ldg, c%nfl)
    Call Tile_flush(t, 2, G, c%ldg, c%nfl, .true.)
    Write (*,'(A)') 'NOT STOPPED'
  End Subroutine idle

  Subroutine map_z(m, x)
    Integer, intent(in) :: m
    Complex (dp), intent(inout) :: x(m)
    !$omp target enter data map(to: x)
  End Subroutine map_z

  Subroutine map_i(m, x)
    Integer, intent(in) :: m
    Integer, intent(inout) :: x(m)
    !$omp target enter data map(to: x)
  End Subroutine map_i

  Subroutine unmap_z(m, x)
    Integer, intent(in) :: m
    Complex (dp), intent(inout) :: x(m)
    !$omp target exit data map(delete: x)
  End Subroutine unmap_z

  Subroutine unmap_i(m, x)
    Integer, intent(in) :: m
    Integer, intent(inout) :: x(m)
    !$omp target exit data map(delete: x)
  End Subroutine unmap_i

  Subroutine to_z(m, x)
    Integer, intent(in) :: m
    Complex (dp), intent(inout) :: x(m)
    !$omp target update to(x)
  End Subroutine to_z

  Subroutine from_z(m, x)
    Integer, intent(in) :: m
    Complex (dp), intent(inout) :: x(m)
    !$omp target update from(x)
  End Subroutine from_z

End Program tile_flush_test
