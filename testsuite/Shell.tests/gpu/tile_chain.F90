!> @brief Decisions of a block of vertex visits for a walker group (gpu_tile_mod, luisthremer/ALF#509).
!> @details Usage: tile_chain [check|order|mutant|trace|refuse]
!>   check (default)  Slices of 14 vertices on 12 sites, all visits proposed by the test: field types 1 to 4, operators on 1 to
!>            8 sites, ranks 1 to 8, also rank below size and another size in one flavour. Both sweep directions, 1, 2 and 3
!>            colours, 1, 2 and 3 flavours and two layouts with a flavour that is not computed (complex conjugate), complex
!>            phases, blocks of at most 8, 12 and 30 sites, one vertex order for all walkers and an own order per walker.
!>            Gather, decisions and flush of all blocks on the device, for one group of four and for four groups of one.
!>     decision  accepted or not, against the comparison written out here (not the rule file). Half of the draws of
!>               the ordinary set lie 1e-8 (relative) beside the weight. Must be equal.
!>     ratio     against Upgrade_ratio_host (Std_ratio) and against dense determinants of 1 + X before and after the move
!>     weight    by the owner's rule for the weights of single updates, docs/gpu-tolerance-rule.md, section "Weights of single
!>               updates": against S0 T0 |Re(phase R)/Re(phase)| with the ratio of Std_ratio, over all proposals of a set.
!>               The largest raw error |x - y|/max(1,|y|) must not exceed max(1e-11, 100 PG, 30 null), null the largest raw
!>               error of the host pair; the same for the clipped error |min(1,x) - min(1,y)|; the 99 % quantile of the raw
!>               error must not exceed 10 times that of the host pair. Host pair here: Std_ratio and the dense
!>               recomputation; PG: mean difference of their G.
!>            Two sets, each judged alone. ordinary: the bare action ratio S0 has no limit; it follows from the wanted weight.
!>            wide: S0 up to above 1e7 (models reach that), and first visits with Re(phase R) down to about 1e-7 |R|. The
!>            weight is then a small difference of large numbers, also in the host variants, so no draw is put beside it.
!>     phase     after each visit, against phase R/|R|; phase_ok = 1 everywhere
!>     large     the same slices with |R| multiplied by 1e2, 1e8, 1e12 and 1e160 through exp(Z1 alpha), S0 divided by it:
!>               decisions equal, ratio, weight and phase within 1e-11 (the floor of the weight rule above), phase_ok = 1
!>     lost      walker 2 gets a given phase of modulus 0.1 or a zero ratio with a forced acceptance: phase_ok = 0 at its
!>               first accepted visit. A ratio that overflows: the field factor makes it NaN and the visit is rejected, or, if
!>               a compiler keeps it infinite, phase_ok = 0. The other walkers keep every bit of their results.
!>     green     G after the last flush against the chain of Op_Wrapup / Op_Wrapdo and Upgrade_accept_host (Std_accept) and
!>               against the dense inverse of 1 + X
!>     group     one group of four against four groups of one, bit for bit, all output and G
!>     active    the mark for the flush; a walker without wraps and proposals keeps every bit of G, one with wraps and
!>               without proposals is active and gets the wrapped G
!>     padding   NaN and invalid positions in all padding: neither used nor changed
!>   order    The same with the first two visits of every block exchanged in the list the kernel gets: must be caught.
!>   mutant   For a build with a planted fault (ALF_MUTATE_ACCEPT, ALF_MUTATE_VISIBLE): must be caught, at width 1 and 4.
!>            A fault that mixes up walkers can show at width 4 only: a group of one has no other walker.
!>   trace    One block between marks on standard error, to count launches (LIBOMPTARGET_KERNEL_TRACE=1) and copies
!>            (LIBOMPTARGET_INFO=32; one variable at a time).
!>   refuse   An operator on 9 sites: must stop.
!> Bound of ratio, phase and G, fixed before the first run: |x - y| <= 1e-11 max(1, |y|), the floor of that rule.
!> On a device the host copies of the input are overwritten after the upload, so a kernel that works on host data fails.
Module tile_chain_model
  Use Hamiltonian_main, only: ham_base
  Use Fields_mod, only: Fields
  Implicit none
  Integer :: flavour_src(3) = 0           !< flavour whose conjugate ratio a flavour takes, 0: computed
  Type, extends(ham_base) :: ham_conjugate
   Contains
     Procedure, nopass :: weight_reconstruction => conjugate_weight
  End Type ham_conjugate
Contains
  Subroutine conjugate_weight(nsigma, weight)
    Type (Fields), intent(in) :: nsigma
    Complex (Kind=Kind(0.d0)), intent(inout) :: weight(:)
    Integer :: nf
    Do nf = 1, size(weight)
       If (flavour_src(nf) > 0) weight(nf) = conjg(weight(flavour_src(nf)))
    Enddo
  End Subroutine conjugate_weight
End Module tile_chain_model

Program tile_chain_test
  Use, intrinsic :: iso_fortran_env, only: int64, error_unit
  Use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  Use omp_lib, only: omp_is_initial_device
  Use comm_mod, only: comm_init, comm_finalize, comm_world
  Use accelerate_mod, only: Accel_init, Accel_backend
  Use Fields_mod, only: Fields, Fields_init
  Use field_state_mod, only: field_view_t, local_update_t
  Use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, Set_Group_Comm, Op_V, ham
  Use Operator_mod, only: Operator, Op_make, Op_set
  Use upgrade_mod, only: Upgrade_wrap_host, Upgrade_ratio_host, Upgrade_accept_host
  Use gpu_tile_flush_mod, only: tile_work_t, Tile_gather, Tile_flush, Tile_visit_fits
  Use gpu_tile_mod, only: tile_visits_t, Tile_decide, Tile_check_visits, TILE_BEFORE, TILE_REJECTED, TILE_ACCEPTED, &
       & TILE_NO_WRAP, TILE_DENSE, TILE_DIAGONAL, TILE_GAMA_NEW, TILE_GAMA_OLD, TILE_S0, TILE_T0, TILE_DRAW
  Use tile_chain_model, only: ham_conjugate, flavour_src
  Implicit none

  Integer, parameter :: dp = Kind(0.d0), i8 = int64
  Integer, parameter :: NS = 12, NV = 14, NW = 4, NP = 8, MAXFL = 3
  Integer, parameter :: DECISION = 1, RATIO_K = 2, WEIGHT_K = 3, PHASE_K = 4, GREEN = 5, GROUP = 6, ACTIVE = 7, PADDING = 8, &
       & LARGE = 9, LOST = 10
  Integer, parameter :: NKIND = 10
  Character (len=8), parameter :: names(NKIND) = [Character (len=8) :: 'decision', 'ratio', 'weight', 'phase', 'green', &
       & 'group', 'active', 'padding', 'large', 'lost']
  ! field type, size and rank of the 14 vertices; diagonal ones have rank = size
  Integer, parameter :: vtype(NV) = [1, 2, 3, 4, 1, 2, 3, 4, 2, 1, 3, 4, 2, 1]
  Integer, parameter :: vsize(NV) = [1, 1, 1, 1, 2, 2, 3, 3, 4, 8, 2, 3, 5, 3]
  Integer, parameter :: vrank(NV) = [1, 1, 1, 1, 2, 2, 3, 2, 2, 8, 1, 3, 5, 1]
  Logical, parameter :: vdiag(NV) = [.true., .true., .true., .true., .false., .true., .false., .false., .false., .false., &
       & .false., .true., .false., .false.]
  Integer, parameter :: nfl_of(5) = [1, 2, 3, 2, 3]
  Real (dp), parameter :: TOL = 1.d-11
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0), junk = (-7.d0,32.d0)

  Type :: slice_t        ! one slice of NW walkers: the model input, the reference and the list of visits
     Integer :: nfl, nfe, nsun, dir, mb, nblk
     Logical :: wide                                !< the wide set of bare action ratios
     Integer :: src(MAXFL), conj_src(MAXFL), flav(MAXFL)
     Integer :: order(NV,NW), first(NV), last(NV), k(NW,NV), pos(NP,MAXFL,NW,NV)
     Integer, allocatable :: sites(:,:,:)
     Logical :: proposed(NW,NV), accept(NW,NV)
     Complex (dp) :: f_old(NW,NV), f_new(NW,NV), phase0(NW), ratio(NW,NV), dense(NW,NV), phase(NW,NV)
     Real (dp) :: s(5,NW,NV), weight(NW,NV), wdense(NW,NV)
     Complex (dp) :: G0(NS,NS,MAXFL,NW), G(NS,NS,MAXFL,NW), Gdense(NS,NS,MAXFL,NW), Gwrap(NS,NS,MAXFL,NW)
  End Type slice_t

  Type :: result_t
     Integer :: accept(NW,NV), phase_ok(NW,NV), active(NW,NV)
     Complex (dp) :: ratio(NW,NV), phase(NW,NV), G(NS,NS,MAXFL,NW), last_phase(NW)
     Real (dp) :: weight(NW,NV)
  End Type result_t

  Integer :: checks(NKIND), bad(NKIND), decisions, accepted, interior, flipped(2), wrong(2), printed
  Integer :: by_type(4), by_rank(NP)
  Integer (i8) :: state = 509
  Real (dp) :: worst(5), s0_largest, green_sum
  Integer, parameter :: NREC = 40000
  Integer :: nrec_host, nrec_dev(2), green_n
  Real (dp) :: raw(NREC,0:2), clipped(0:2)       ! weight errors of a set: host pair, kernel at width 1, at width 4
  Complex (dp) :: nan, Omat(NS,NS,NV,MAXFL), gv(NV,MAXFL), av(NV,MAXFL)
  Logical :: initial, exchange
  Integer, parameter :: NLARGE = 4, exponents(NLARGE) = [2, 8, 12, 160]
  Integer :: magnify = 0                  ! the ratios are multiplied by 10**magnify
  Integer :: plant = 0                    ! walker 2: 1 given phase 0.1, 2 zero ratio accepted, 3 ratio overflows
  Integer :: large_flipped(NLARGE)
  Real (dp) :: large_phase(NLARGE), large_weight(NLARGE), large_ratio(2,NLARGE)
  Character (len=16) :: mode

  Call comm_init()
  Call Set_Group_Comm(comm_world())
  Call Accel_init()
  Call Fields_init(1.d0)
  mode = 'check'
  If (command_argument_count() >= 1) Call get_command_argument(1, mode)
  !$omp target map(from: initial)
  initial = omp_is_initial_device()
  !$omp end target
  Write (*,'(3A,L1)') 'backend = ', trim(Accel_backend()), ' initial device=', initial
  nan = cmplx(ieee_value(1.d0, ieee_quiet_nan), ieee_value(1.d0, ieee_quiet_nan), dp)
  checks = 0; bad = 0; worst = 0.d0; decisions = 0; accepted = 0; interior = 0; flipped = 0; wrong = 0; printed = 0
  by_type = 0; by_rank = 0
  exchange = mode == 'order'
  Allocate (ham_conjugate :: ham)
  If (initial .and. trim(Accel_backend()) /= 'host') Then
     Write (*,'(A)') 'tile chain test FAILED: no offload device, the target regions run on the host'
  Else
     Select Case (trim(mode))
     Case ('check', 'order', 'mutant')
        Call check_all()
        Call report()
     Case ('trace')
        Call trace()
     Case ('refuse')
        Call refuse()
     Case default
        Write (*,'(A)') 'tile chain test FAILED: unknown mode'
     End Select
  Endif
  Call comm_finalize()

Contains

  Subroutine check_all()
    Integer, parameter :: mbs(3) = [8, 12, 30]
    Integer :: layout, dir, im, own, round, set
    Do set = 1, 2
    nrec_host = 0; nrec_dev = 0; clipped = 0.d0; s0_largest = 0.d0; green_sum = 0.d0; green_n = 0
    Do layout = 1, 5
       Do round = 1, 3
          Do dir = -1, 1, 2
             Do im = 1, 3
                Do own = 0, 1
                   Call check_case(layout, round, dir, mbs(im), own == 1, set == 2)
                Enddo
             Enddo
          Enddo
       Enddo
    Enddo
    Call judge_weights(set)
    Enddo
    If (mode == 'check') Call check_large()
  End Subroutine check_all

  !> Large ratios and lost phases, at widths 4 and 1
  Subroutine check_large()
    Use, intrinsic :: ieee_exceptions, only: ieee_get_halting_mode, ieee_set_halting_mode, ieee_set_flag, ieee_usual
    Type (slice_t), allocatable :: c
    Type (result_t), allocatable :: res(:), clean(:)
    Integer :: layout, round, dir, l, iw, w, first
    Real (dp) :: d
    Logical :: lost_it, halt(size(ieee_usual))
    Character (len=80) :: what
    Allocate (c, res(2), clean(2))
    large_flipped = 0; large_phase = 0.d0; large_weight = 0.d0
    large_ratio(1,:) = huge(1.d0); large_ratio(2,:) = 0.d0
    Do layout = 1, 5
       Do round = 1, 3
          Do dir = -1, 1, 2
             Write (what,'(A,3(1X,I0))') 'layout round dir', layout, round, dir
             c%nsun = round; c%dir = dir; c%mb = 12; c%wide = .false.
             Call new_model(layout, c)
             Call reference(c, .true.)
             Call cut(c)
             Call both_widths(c, clean, what)
             Do l = 1, NLARGE
                magnify = exponents(l)
                Call both_widths(c, res, what)
                magnify = 0
                Do iw = 1, 2
                   Call compare_large(c, res(iw), l, what)
                Enddo
             Enddo
             ! A lost phase is 0/0 or an overflow on purpose: a build with -ffpe-trap must not stop in this loop
             Call ieee_get_halting_mode(ieee_usual, halt)
             Call ieee_set_halting_mode(ieee_usual, .false.)
             Do plant = 1, 3
                first = first_lost(c)
                Call both_widths(c, res, what)
                Do iw = 1, 2
                   lost_it = res(iw)%accept(2,first) == 1 .and. res(iw)%phase_ok(2,first) == 0
                   If (plant == 3 .and. res(iw)%accept(2,first) == 0) lost_it = res(iw)%phase_ok(2,first) == 1
                   Call note(LOST, lost_it, what//' not reported')
                   Call note(LOST, all(res(iw)%phase_ok(2,:first-1) == 1), what//' reported too early')
                   Do w = 1, NW
                      If (w == 2) Cycle
                      Call note(LOST, all(res(iw)%phase_ok(w,:) == 1) .and. all(res(iw)%accept(w,:) == clean(iw)%accept(w,:)) &
                           & .and. all(same(res(iw)%phase(w,:), clean(iw)%phase(w,:))) &
                           & .and. all(same(res(iw)%G(:,:,:,w), clean(iw)%G(:,:,:,w))), what//' other walker')
                   Enddo
                Enddo
             Enddo
             plant = 0
             Call ieee_set_flag(ieee_usual, .false.)
             Call ieee_set_halting_mode(ieee_usual, halt)
             Call Clear_Ham_state()
          Enddo
       Enddo
    Enddo
    Do l = 1, NLARGE
       d = 10.d0**exponents(l)
       Write (*,'(A,I0,A,2ES12.1E3,A,I0,2(A,ES10.2))') 'ratios times 1e', exponents(l), ': accepted |R| from ', &
            & large_ratio(1,l)*d, large_ratio(2,l)*d, ', decisions that differ ', large_flipped(l), ', phase ', large_phase(l), &
            & ', weight ', large_weight(l)
    Enddo
  End Subroutine check_large

  !> res(1): four groups of one, res(2): one group of four
  Subroutine both_widths(c, res, what)
    Type (slice_t), intent(in) :: c
    Type (result_t), intent(inout) :: res(2)
    Character (len=*), intent(in) :: what
    Integer :: w
    Do w = 1, 2
       res(w)%active = -1
       res(w)%G = nan
    Enddo
    Do w = 1, NW
       Call run(c, 1, w-1, .false., .false., res(1), what)
    Enddo
    Call run(c, NW, 0, .false., .false., res(2), what)
  End Subroutine both_widths

  !> The visit of walker 2 at which the planted fault costs the phase: 1 the first accepted one, 2 and 3 the first proposal
  Integer Function first_lost(c)
    Type (slice_t), intent(in) :: c
    Integer :: v
    first_lost = 0
    Do v = NV, 1, -1
       If (c%proposed(2,v) .and. (plant > 1 .or. c%accept(2,v))) first_lost = v
    Enddo
  End Function first_lost

  Subroutine compare_large(c, res, l, what)
    Type (slice_t), intent(in) :: c
    Type (result_t), intent(in) :: res
    Integer, intent(in) :: l
    Character (len=*), intent(in) :: what
    Integer :: w, v
    Real (dp) :: d, factor
    Logical :: ok
    factor = 10.d0**exponents(l)
    Do w = 1, NW
       Do v = 1, NV
          ok = res%accept(w,v) == merge(1, 0, c%accept(w,v))
          If (.not. ok) large_flipped(l) = large_flipped(l) + 1
          Call note(LARGE, ok .and. res%phase_ok(w,v) == 1, what//' decision')
          If (c%accept(w,v)) Then
             large_ratio(1,l) = min(large_ratio(1,l), abs(c%ratio(w,v)))
             large_ratio(2,l) = max(large_ratio(2,l), abs(c%ratio(w,v)))
          Endif
          d = dist(res%phase(w,v), c%phase(w,v))
          large_phase(l) = max(large_phase(l), d)
          Call note(LARGE, d <= TOL, what//' phase')
          Call note(LARGE, dist(res%ratio(w,v)/factor, c%ratio(w,v)) <= TOL, what//' ratio')
          d = dist(cmplx(res%weight(w,v), 0.d0, dp), cmplx(c%weight(w,v), 0.d0, dp))
          large_weight(l) = max(large_weight(l), d)
          Call note(LARGE, d <= TOL, what//' weight')
       Enddo
    Enddo
  End Subroutine compare_large

  !> The rule for the weights of single updates on the proposals of a set
  Subroutine judge_weights(set)
    Integer, intent(in) :: set
    Character (len=8), parameter :: set_name(2) = [Character (len=8) :: 'ordinary', 'wide']
    Real (dp) :: green, limit, limit_clipped, largest(0:2), bulk(0:2)
    Integer :: iw
    green = green_sum/dble(green_n)
    Do iw = 0, 2
       Call sort(raw(1:nrec_host,iw))
       largest(iw) = raw(nrec_host,iw)
       bulk(iw) = raw(1 + (99*nrec_host)/100,iw)   ! position floor(0.99 n) counted from 0
    Enddo
    limit = max(1.d-11, 100.d0*green, 30.d0*largest(0))
    limit_clipped = max(1.d-11, 100.d0*green, 30.d0*clipped(0))
    Write (*,'(3A,I0,A,ES9.2,A,ES9.2)') 'weights, set ', set_name(set), ': proposals ', nrec_host, ', largest S0 ', s0_largest, &
         & ', PG ', green
    Write (*,'(A,3ES10.2,A,ES10.2)') '   raw error, largest:  host pair, width 1, width 4', largest, '  limit', limit
    Write (*,'(A,3ES10.2,A,ES10.2)') '   clipped error, largest                          ', clipped, '  limit', limit_clipped
    Write (*,'(A,3ES10.2,A,ES10.2)') '   raw error, 99 % quantile                        ', bulk, '  limit', 10.d0*bulk(0)
    Do iw = 1, 2
       Call note(WEIGHT_K, nrec_dev(iw) == nrec_host, 'number of weights')
       Call note(WEIGHT_K, largest(iw) <= limit, 'largest raw error '//set_name(set))
       Call note(WEIGHT_K, clipped(iw) <= limit_clipped, 'largest clipped error '//set_name(set))
       Call note(WEIGHT_K, bulk(iw) <= 10.d0*bulk(0), '99 % quantile '//set_name(set))
    Enddo
  End Subroutine judge_weights

  !> increasing order (Shell)
  Subroutine sort(x)
    Real (dp), intent(inout) :: x(:)
    Integer :: gap, j, l
    Real (dp) :: y
    gap = size(x)/2
    Do While (gap > 0)
       Do j = gap + 1, size(x)
          y = x(j)
          l = j - gap
          Do While (l > 0)
             If (x(l) <= y) Exit
             x(l+gap) = x(l)
             l = l - gap
          Enddo
          x(l+gap) = y
       Enddo
       gap = gap/2
    Enddo
  End Subroutine sort

  Subroutine report()
    Integer :: l
    Do l = 1, NKIND
       Write (*,'(2A,I9,A,I7)') names(l), ': checks', checks(l), '  failed', bad(l)
    Enddo
    Write (*,'(4(A,I0))') 'decisions per width ', decisions, ', accepted ', accepted, ', after an accepted visit of the block ', &
         & interior, ', proposals of field types 1 to 4:'
    Write (*,'(4I8,A,8I6)') by_type, '   of rank 1 to 8 (largest flavour):', by_rank
    Write (*,'(2(A,I0))') 'decisions that differ: width 1 ', flipped(1), ', width 4 ', flipped(2)
    Write (*,'(2(A,I0))') 'ratios beyond the bound: width 1 ', wrong(1), ', width 4 ', wrong(2)
    Write (*,'(A,2ES10.2)') 'largest |x-y|/max(1,|y|): ratio against Std_ratio, dense   ', worst(1), worst(2)
    Write (*,'(A,ES10.2)')  '                          phase                            ', worst(3)
    Write (*,'(A,2ES10.2)') '                          G against Std_accept, dense      ', worst(4), worst(5)
    If (mode == 'check') Then
       If (all(bad == 0) .and. all(checks > 0) .and. interior > 0) Then
          Write (*,'(A)') 'tile chain test PASSED'
       Else
          Write (*,'(A)') 'tile chain test FAILED'
       Endif
    Else If (all(flipped > 0) .and. (mode /= 'order' .or. all(wrong > 0))) Then
       Write (*,'(A)') 'tile chain fault CAUGHT at widths 1 and 4'
    Else
       Write (*,'(A)') 'tile chain fault NOT CAUGHT'
    Endif
  End Subroutine report

  Subroutine note(kind_no, ok, what)
    Integer, intent(in) :: kind_no
    Logical, intent(in) :: ok
    Character (len=*), intent(in) :: what
    checks(kind_no) = checks(kind_no) + 1
    If (ok) Return
    bad(kind_no) = bad(kind_no) + 1
    printed = printed + 1
    If (printed <= 12 .and. mode == 'check') Write (*,'(4A)') 'FAIL: ', trim(names(kind_no)), ' ', what
  End Subroutine note

  !> equality of the bits: tells NaN, also with fast math
  Elemental Logical Function same(x, y)
    Complex (dp), intent(in) :: x, y
    same = transfer(dble(x), 0_i8) == transfer(dble(y), 0_i8) .and. transfer(aimag(x), 0_i8) == transfer(aimag(y), 0_i8)
  End Function same

  !> |x - y| / max(1, |y|), huge if x is not finite (bits, for fast math)
  Elemental Real (dp) Function dist(x, y)
    Complex (dp), intent(in) :: x, y
    Integer (i8), parameter :: expo = int(z'7FF0000000000000', i8)
    If (iand(transfer(dble(x), 0_i8), expo) == expo .or. iand(transfer(aimag(x), 0_i8), expo) == expo) Then
       dist = huge(1.d0)
    Else
       dist = abs(x - y)/max(1.d0, abs(y))
    Endif
  End Function dist

  !> own generator (Park and Miller, 48271 mod 2**31 - 1): every compiler tests the same visits
  Real (dp) Function uniform()
    state = mod(48271_i8*state, 2147483647_i8)
    uniform = dble(state)/2147483647.d0
  End Function uniform

  Function rnd(n1, n2) Result(x)
    Integer, intent(in) :: n1, n2
    Complex (dp) :: x(n1,n2)
    Real (dp) :: re
    Integer :: j, l
    Do l = 1, n2
       Do j = 1, n1
          re = uniform() - 0.5d0
          x(j,l) = cmplx(re, uniform() - 0.5d0, dp)
       Enddo
    Enddo
  End Function rnd

  ! ---------------------------------------------------------------- the model

  !> Layouts: 1, 2, 3 flavours computed; 4: flavour 1 of 2 is the conjugate of 2; 5: flavour 2 of 3 is the conjugate of 1
  Subroutine new_model(layout, c)
    Integer, intent(in) :: layout
    Type (slice_t), intent(inout) :: c
    Type (Operator), allocatable :: Op_T(:,:), Op_Vin(:,:)
    Integer :: nf, n, m, r, j, perm(NS)
    Logical :: calc(MAXFL)
    Complex (dp), allocatable :: O(:,:), L(:,:), H(:,:)
    c%nfl = nfl_of(layout)
    flavour_src = 0
    If (layout == 4) flavour_src(1) = 2
    If (layout == 5) flavour_src(2) = 1
    calc = flavour_src == 0
    c%nfe = 0
    c%src = 0
    c%conj_src = 0
    Do nf = 1, c%nfl
       If (calc(nf)) Then
          c%nfe = c%nfe + 1
          c%flav(c%nfe) = nf
          c%src(nf) = c%nfe
       Endif
    Enddo
    Do nf = 1, c%nfl
       If (.not. calc(nf)) Then
          c%src(nf) = c%src(flavour_src(nf))
          c%conj_src(nf) = 1
       Endif
    Enddo
    Allocate (Op_T(1,c%nfl), Op_Vin(NV,c%nfl))
    Omat = zero
    Do n = 1, NV
       perm = permutation(NS)
       Do nf = 1, c%nfl
          m = vsize(n)
          r = vrank(n)
          If (nf == c%nfl .and. calc(nf) .and. nf > 1 .and. (n == 5 .or. n == 8 .or. n == 11)) m = m + 1  ! larger in one flavour
          Allocate (O(m,m), L(m,r), H(r,r))
          If (vdiag(n)) Then
             O = zero
             Do j = 1, m
                O(j,j) = cmplx(0.4d0 + 0.6d0*uniform(), 0.d0, dp)
             Enddo
          Else
             L = rnd(m, r)
             H = rnd(r, r)
             H = H + conjg(transpose(H))
             O = matmul(L, matmul(H, conjg(transpose(L))))
             O = 0.5d0*(O + conjg(transpose(O)))
             O = O/maxval(sum(abs(O), dim=1))
             Do j = 1, m
                O(j,j) = cmplx(dble(O(j,j)), 0.d0, dp)
             Enddo
          Endif
          gv(n,nf) = cmplx(0.25d0*(uniform() - 0.5d0), 0.25d0*(uniform() - 0.5d0), dp)
          If (vtype(n) == 1 .or. vtype(n) == 3) gv(n,nf) = 3.d0*gv(n,nf)
          av(n,nf) = cmplx(uniform() - 0.5d0, 0.d0, dp)
          If (.not. calc(nf) .and. flavour_src(nf) < nf) Then   ! the conjugate of an earlier flavour
             O = conjg(Omat(perm(1:m),perm(1:m),n,flavour_src(nf)))
             gv(n,nf) = conjg(gv(n,flavour_src(nf)))
             av(n,nf) = conjg(av(n,flavour_src(nf)))
          Else If (any(flavour_src(1:nf) == nf)) Then           ! an earlier flavour is the conjugate of this one
             j = findloc(flavour_src, nf, dim=1)
             O = conjg(Omat(perm(1:m),perm(1:m),n,j))
             gv(n,nf) = conjg(gv(n,j))
             av(n,nf) = conjg(av(n,j))
          Endif
          Omat(perm(1:m),perm(1:m),n,nf) = O
          Call Op_make(Op_Vin(n,nf), m)
          Op_Vin(n,nf)%P = perm(1:m)
          Op_Vin(n,nf)%O = O
          Op_Vin(n,nf)%g = gv(n,nf)
          Op_Vin(n,nf)%alpha = av(n,nf)
          Op_Vin(n,nf)%type = vtype(n)
          Call Op_set(Op_Vin(n,nf))
          Deallocate (O, L, H)
       Enddo
    Enddo
    Do nf = 1, c%nfl
       Call Op_make(Op_T(1,nf), 1)
       Op_T(1,nf)%P(1) = 1
       Call Op_set(Op_T(1,nf))
    Enddo
    Call Set_model_for_testing(NS, c%nfl, c%nsun, 1, 0, .false., .false., Op_T, Op_Vin, calc(1:c%nfl))
    Call Setup_flavor_map()
  End Subroutine new_model

  Function permutation(n) Result(perm)
    Integer, intent(in) :: n
    Integer :: perm(n), j, m, tmp
    perm = [(j, j=1,n)]
    Do j = 1, n - 1
       m = min(n, j + int(uniform()*(n-j+1)))
       tmp = perm(j); perm(j) = perm(m); perm(m) = tmp
    Enddo
  End Function permutation

  Complex (dp) Function random_field(t)
    Integer, intent(in) :: t
    Integer, parameter :: four(4) = [-2, -1, 1, 2]
    Integer :: j
    j = 1 + min(3, int(4*uniform()))
    Select Case (t)
    Case (1)
       random_field = cmplx(merge(1.d0, -1.d0, j > 2), 0.d0, dp)
    Case (2)
       random_field = cmplx(dble(four(j)), 0.d0, dp)
    Case (3)
       random_field = cmplx(2.d0*uniform() - 1.d0, 0.d0, dp)
    Case default
       random_field = cmplx(dble(four(j)), uniform() - 0.5d0, dp)
    End Select
  End Function random_field

  !> phi and Gama of a field value, written out here
  Real (dp) Function phi(t, f)
    Integer, intent(in) :: t
    Complex (dp), intent(in) :: f
    Select Case (t)
    Case (1, 3)
       phi = dble(f)
    Case default
       phi = sign(sqrt(2.d0*(3.d0 + merge(-1.d0, 1.d0, nint(abs(dble(f))) == 1)*sqrt(6.d0))), dble(f))
       If (t == 4) phi = phi*sqrt(1.d0 + aimag(f))
    End Select
  End Function phi

  Real (dp) Function gama(t, f)
    Integer, intent(in) :: t
    Complex (dp), intent(in) :: f
    gama = 1.d0
    If (t == 2 .or. t == 4) gama = 1.d0 + merge(1.d0, -1.d0, nint(abs(dble(f))) == 1)*sqrt(6.d0)/3.d0
  End Function gama

  ! ---------------------------------------------------------------- the reference

  !> Runs the slice walker by walker on the host with the routines of the standard update, next to the dense recomputation
  !> G = 1/(1 + X). Bare action ratio, draw and proposal are chosen here; the decision is the comparison written out.
  Subroutine reference(c, own)
    Type (slice_t), intent(inout) :: c
    Logical, intent(in) :: own
    Type (Fields), target :: sigma
    Type (local_update_t), target :: work
    Type (field_view_t) :: lane(1)
    Complex (dp) :: X(NS,NS,MAXFL), hs(1), prev(1), ratio(1), D(NS,NS), Gi(NS,NS), d1, d2, phase, old(NS,NS), back(NS,NS)
    Complex (dp) :: G1(NS,NS,MAXFL)
    Integer :: w, v, n, nf, before, later
    Logical :: acc(1), beside, any_s0
    Real (dp) :: w0, target_weight
    before = merge(1, 2, c%dir > 0)
    later = 3 - before
    c%G0 = nan; c%G = nan; c%Gdense = nan; c%Gwrap = nan
    c%s = dble(nan)
    c%weight = 0.d0; c%ratio = zero; c%dense = zero
    Do w = 1, NW
       If (w == 1 .or. own) Then
          c%order(:,w) = permutation(NV)
       Else
          c%order(:,w) = c%order(:,1)
       Endif
       Call sigma%make(NV, 1)
       sigma%local_type = vtype
       sigma%local_protocol = 1
       lane(1) = field_view_t(sigma=sigma, updates=work)
       Do nf = 1, c%nfl
          X(:,:,nf) = 0.5d0*rnd(NS, NS)
          If (flavour_src(nf) > 0 .and. flavour_src(nf) < nf) X(:,:,nf) = conjg(X(:,:,flavour_src(nf)))
          If (nf > 1) Then
             If (flavour_src(1) == nf) X(:,:,nf) = conjg(X(:,:,1))
          Endif
          Call inverse(X(:,:,nf), c%G0(:,:,nf,w), d1)
       Enddo
       Do n = 1, NV
          sigma%f(n,1) = random_field(vtype(n))
       Enddo
       G1(:,:,1:c%nfl) = c%G0(:,:,1:c%nfl,w)
       Do v = 1, NV                              ! the wraps alone, for the walker without proposals
          n = c%order(v,w)
          hs(1) = sigma%f(n,1)
          Call Upgrade_wrap_host(lane, G1, NS, c%nfl, 1, n, 1, hs, before, c%dir, .false.)
          Call Upgrade_wrap_host(lane, G1, NS, c%nfl, 1, n, 1, hs, later, c%dir, .false.)
       Enddo
       c%Gwrap(:,:,1:c%nfl,w) = G1(:,:,1:c%nfl)
       G1(:,:,1:c%nfl) = c%G0(:,:,1:c%nfl,w)
       phase = exp(cmplx(0.d0, 0.5d0*(w - 2.2d0), dp))
       c%phase0(w) = phase
       Do v = 1, NV
          n = c%order(v,w)
          hs(1) = sigma%f(n,1)
          c%f_old(w,v) = hs(1)
          Call Upgrade_wrap_host(lane, G1, NS, c%nfl, 1, n, 1, hs, before, c%dir, .false.)
          c%f_new(w,v) = random_field(vtype(n))
          If (vtype(n) == 1) c%f_new(w,v) = -hs(1)
          Do While (abs(c%f_new(w,v) - hs(1)) < 1.d-3)
             c%f_new(w,v) = random_field(vtype(n))
          Enddo
          c%proposed(w,v) = uniform() > 0.12d0   ! else the T0 draw rejected the proposal: the visit only wraps
          c%accept(w,v) = .false.
          If (c%proposed(w,v)) Then
             c%dense(w,v) = one
             Do nf = 1, c%nfl
                D = expm(gv(n,nf)*(phi(vtype(n),c%f_new(w,v)) - phi(vtype(n),hs(1)))*Omat(:,:,n,nf))
                If (c%dir > 0) Then
                   D = matmul(X(:,:,nf), D)
                Else
                   D = matmul(D, X(:,:,nf))
                Endif
                Call inverse(D, Gi, d2)
                Call inverse(X(:,:,nf), Gi, d1)
                c%dense(w,v) = c%dense(w,v)*(d2/d1)*exp(gv(n,nf)*av(n,nf)*(phi(vtype(n),c%f_new(w,v)) - phi(vtype(n),hs(1))))
             Enddo
             c%dense(w,v) = c%dense(w,v)**c%nsun*(gama(vtype(n),c%f_new(w,v))/gama(vtype(n),hs(1)))
             prev(1) = one
             hs(1) = c%f_new(w,v)
             Call Upgrade_ratio_host(lane, G1, NS, c%nfl, 1, n, 1, hs, prev, ratio, .false.)
             c%ratio(w,v) = ratio(1)
             If (c%wide .and. v == 1) Then       ! Re(phase R) = |R| sin(d), d from 1e-2 down to 1e-7.5
                phase = cmplx(0.d0, 1.d0, dp)*conjg(ratio(1))/abs(ratio(1))*exp(cmplx(0.d0, -10.d0**(-2.d0-5.5d0*uniform()), dp))
                c%phase0(w) = phase
             Endif
             w0 = abs(dble(phase*ratio(1))/dble(phase))
             c%s(TILE_GAMA_NEW,w,v) = gama(vtype(n), c%f_new(w,v))
             c%s(TILE_GAMA_OLD,w,v) = gama(vtype(n), c%f_old(w,v))
             c%s(TILE_T0,w,v) = 0.5d0 + uniform()
             c%s(TILE_DRAW,w,v) = 0.02d0 + 0.96d0*uniform()
             beside = uniform() < 0.5d0          ! draw first: a compiler may skip a call inside .and.
             If (c%wide) beside = .false.
             If (beside) Then
                target_weight = c%s(TILE_DRAW,w,v)*(1.d0 + merge(1.d-8, -1.d-8, uniform() < 0.5d0))
             Else
                target_weight = 1.6d0*uniform()
             Endif
             c%s(TILE_S0,w,v) = target_weight/(w0*c%s(TILE_T0,w,v))
             If (c%wide .and. v > 1) Then
                any_s0 = uniform() < 0.3d0
                If (any_s0) c%s(TILE_S0,w,v) = 10.d0**(7.5d0*uniform())
             Endif
             c%wdense(w,v) = c%s(TILE_S0,w,v)*c%s(TILE_T0,w,v)*abs(dble(phase*c%dense(w,v))/dble(phase))
             c%weight(w,v) = c%s(TILE_S0,w,v)*c%s(TILE_T0,w,v)*w0
             c%accept(w,v) = c%weight(w,v) > c%s(TILE_DRAW,w,v)
             acc(1) = c%accept(w,v)
             Call Upgrade_accept_host(lane, G1, NS, c%nfl, 1, n, 1, hs, acc, .false.)
             If (acc(1)) phase = phase*ratio(1)/abs(ratio(1))
          Endif
          c%phase(w,v) = phase
          hs(1) = sigma%f(n,1)                   ! the accept has stored the new field
          Call Upgrade_wrap_host(lane, G1, NS, c%nfl, 1, n, 1, hs, later, c%dir, .false.)
          Do nf = 1, c%nfl
             back = expm(-gv(n,nf)*phi(vtype(n),c%f_old(w,v))*Omat(:,:,n,nf))
             old = expm(gv(n,nf)*phi(vtype(n),hs(1))*Omat(:,:,n,nf))
             If (c%dir > 0) Then
                X(:,:,nf) = matmul(old, matmul(X(:,:,nf), back))
             Else
                X(:,:,nf) = matmul(back, matmul(X(:,:,nf), old))
             Endif
          Enddo
       Enddo
       c%G(:,:,1:c%nfl,w) = G1(:,:,1:c%nfl)
       Do nf = 1, c%nfl
          Call inverse(X(:,:,nf), c%Gdense(:,:,nf,w), d1)
       Enddo
       Call sigma%clear()
    Enddo
  End Subroutine reference

  !> 1/(1 + X) and det(1 + X), Gauss-Jordan with row pivots
  Subroutine inverse(X, Ainv, d)
    Complex (dp), intent(in) :: X(NS,NS)
    Complex (dp), intent(out) :: Ainv(NS,NS), d
    Complex (dp) :: W(NS,2*NS), tmp(2*NS)
    Integer :: c, r, p
    W = zero
    W(:,1:NS) = X
    Do c = 1, NS
       W(c,c) = W(c,c) + one
       W(c,NS+c) = one
    Enddo
    d = one
    Do c = 1, NS
       p = c - 1 + maxloc(abs(W(c:,c)), dim=1)
       If (p /= c) Then
          tmp = W(c,:); W(c,:) = W(p,:); W(p,:) = tmp
          d = -d
       Endif
       d = d*W(c,c)
       W(c,:) = W(c,:)/W(c,c)
       Do r = 1, NS
          If (r /= c) W(r,:) = W(r,:) - W(r,c)*W(c,:)
       Enddo
    Enddo
    Ainv = W(:,NS+1:)
  End Subroutine inverse

  !> exp(A) by the Taylor series with scaling and squaring
  Function expm(A) Result(R)
    Complex (dp), intent(in) :: A(NS,NS)
    Complex (dp) :: R(NS,NS), P(NS,NS), S(NS,NS)
    Integer :: j, squarings
    squarings = 0
    Do While (maxval(sum(abs(A), dim=1))/2.d0**squarings > 0.1d0)
       squarings = squarings + 1
    Enddo
    S = A/2.d0**squarings
    R = zero
    Do j = 1, NS
       R(j,j) = one
    Enddo
    P = R
    Do j = 1, 14
       P = matmul(P, S)/dble(j)
       R = R + P
    Enddo
    Do j = 1, squarings
       R = matmul(R, R)
    Enddo
  End Function expm

  ! ---------------------------------------------------------------- the list of visits

  !> Cuts the slice into blocks: a block ends for all walkers when the visit of one of them does not fit.
  Subroutine cut(c)
    Type (slice_t), intent(inout) :: c
    Integer :: place(NS,NW), pending, v, w, f, j, fresh, b, p, rank_v
    Logical :: fits
    If (allocated(c%sites)) Deallocate (c%sites)
    Allocate (c%sites(c%mb,NW,NV))
    c%sites = 1
    c%k = 0
    c%pos = -999
    b = 0
    pending = 0
    place = 0
    Do v = 1, NV
       fits = b > 0
       rank_v = 0
       Do w = 1, NW
          fresh = 0
          Do j = 1, NS
             If (place(j,w) == 0 .and. touched(c, w, v, j)) fresh = fresh + 1
          Enddo
          Do f = 1, c%nfe
             rank_v = max(rank_v, Op_V(c%order(v,w),c%flav(f))%N_non_zero)
          Enddo
          If (b > 0) fits = fits .and. Tile_visit_fits(c%mb, c%k(w,b), fresh, pending, rank_v, v - c%first(b))
       Enddo
       If (.not. fits) Then
          b = b + 1
          c%first(b) = v
          pending = 0
          place = 0
       Endif
       c%last(b) = v
       pending = pending + rank_v
       Do w = 1, NW
          Do f = 1, c%nfe
             Associate (Op => Op_V(c%order(v,w),c%flav(f)))
               Do j = 1, Op%N
                  p = Op%P(j)
                  If (place(p,w) == 0) Then
                     c%k(w,b) = c%k(w,b) + 1
                     place(p,w) = c%k(w,b)
                     c%sites(c%k(w,b),w,b) = p
                  Endif
                  c%pos(j,f,w,v) = place(p,w)
               Enddo
             End Associate
          Enddo
       Enddo
    Enddo
    c%nblk = b
  End Subroutine cut

  Logical Function touched(c, w, v, site)
    Type (slice_t), intent(in) :: c
    Integer, intent(in) :: w, v, site
    Integer :: f
    touched = .false.
    Do f = 1, c%nfe
       If (any(Op_V(c%order(v,w),c%flav(f))%P == site)) touched = .true.
    Enddo
  End Function touched

  !> Input of the walkers w0+1 .. w0+t%nw. Everything beyond the size or the rank, and every number of a visit without a
  !> proposal, is NaN or an invalid position.
  Subroutine fill(c, t, vs, w0, idle)
    Type (slice_t), intent(in) :: c
    Type (tile_work_t), intent(inout) :: t
    Type (tile_visits_t), intent(inout) :: vs
    Integer, intent(in) :: w0
    Logical, intent(in) :: idle       !< walker 2 of the group neither wraps nor proposes, walker 3 only wraps
    Integer :: v, w, f, u, m, r, slot, b
    Complex (dp) :: z1
    t%sites = -999
    Do b = 1, c%nblk
       t%k(:,b) = c%k(w0+1:w0+t%nw,b)
       t%kpad(b) = min(c%mb, NS)
       Do w = 1, t%nw
          t%sites(1:t%k(w,b),w,b) = c%sites(1:t%k(w,b),w0+w,b)
       Enddo
    Enddo
    vs%first = c%first(1:c%nblk)
    vs%last = c%last(1:c%nblk)
    vs%E_row = nan; vs%F_col = nan; vs%ex = nan; vs%ea = nan; vs%s = dble(nan); vs%pos = -999
    vs%phase = c%phase0(w0+1:w0+t%nw)
    vs%accept = -7; vs%phase_ok = -7
    vs%ratio = nan; vs%weight = dble(nan); vs%phase_after = nan; vs%X = nan; vs%Z = nan; vs%fac = dble(nan)
    Do v = 1, NV
       u = v                                     ! the visit whose input stands at place v of the list
       If (exchange) u = partner(c, v)
       Do w = 1, t%nw
          vs%proposed(w,v) = merge(1, 0, c%proposed(w0+w,u))
          If (idle .and. (w == 2 .or. w == 3)) vs%proposed(w,v) = 0
          If (vs%proposed(w,v) == 1) Then
             vs%s(:,w,v) = c%s(:,w0+w,u)
             vs%s(TILE_S0,w,v) = vs%s(TILE_S0,w,v)/10.d0**magnify
          Endif
          Do f = 1, c%nfe
             Associate (Op => Op_V(c%order(u,w0+w),c%flav(f)))
               m = Op%N
               r = Op%N_non_zero
               vs%sizes(f,w,v) = m
               vs%ranks(f,w,v) = r
               vs%pos(1:m,f,w,v) = c%pos(1:m,f,w0+w,u)
               If (vs%proposed(w,v) == 1) Then
                  z1 = Op%g*(phi(Op%type,c%f_new(w0+w,u)) - phi(Op%type,c%f_old(w0+w,u)))
                  vs%ex(1:r,f,w,v) = exp(z1*Op%E(1:r))
                  vs%ea(f,w,v) = exp(z1*Op%alpha)*10.d0**(dble(magnify)/dble(c%nsun*c%nfl))
               Endif
               Do slot = TILE_BEFORE, TILE_ACCEPTED
                  If (slot == TILE_ACCEPTED .and. vs%proposed(w,v) == 0) Then
                     vs%wrap(slot,f,w,v) = TILE_DENSE     ! never read
                     Cycle
                  Endif
                  Call wrap_matrices(Op, c%dir, slot, merge(c%f_new(w0+w,u), c%f_old(w0+w,u), slot == TILE_ACCEPTED), m, &
                       & vs%E_row(1,1,slot,f,w,v), vs%F_col(1,1,slot,f,w,v), vs%wrap(slot,f,w,v))
                  If (idle .and. w == 2) vs%wrap(slot,f,w,v) = TILE_NO_WRAP
               Enddo
               If (idle .and. w == 2) vs%wrap(TILE_ACCEPTED,f,w,v) = TILE_NO_WRAP
             End Associate
          Enddo
       Enddo
    Enddo
    If (plant > 0 .and. w0 < 2 .and. w0 + t%nw >= 2) Then
       w = 2 - w0
       v = first_lost(c)
       Select Case (plant)
       Case (1)
          vs%phase(w) = 0.1d0*vs%phase(w)
       Case (2)
          vs%ea(:,w,v) = zero
          vs%s(TILE_DRAW,w,v) = -1.d0
       Case (3)
          vs%ea(:,w,v) = cmplx(huge(1.d0), 0.d0, dp)
          vs%s(TILE_GAMA_NEW,w,v) = huge(1.d0)
          vs%s(TILE_DRAW,w,v) = -1.d0
       End Select
    Endif
    Do b = 1, c%nblk
       Call Tile_check_visits(vs, t, b)
    Enddo
  End Subroutine fill

  !> The first two visits of a block change places, the others stay.
  Integer Function partner(c, v)
    Type (slice_t), intent(in) :: c
    Integer, intent(in) :: v
    Integer :: b
    partner = v
    Do b = 1, c%nblk
       If (c%last(b) > c%first(b)) Then
          If (v == c%first(b)) partner = v + 1
          If (v == c%first(b) + 1) partner = v - 1
       Endif
    Enddo
  End Function partner

  !> G <- E G F of Op_Wrapup (dir > 0) or Op_Wrapdo: N_Type 1 or 2 before, the other one after the visit
  Subroutine wrap_matrices(Op, dir, slot, f, m, E, Fm, kind_of)
    Type (Operator), intent(in) :: Op
    Integer, intent(in) :: dir, slot, m
    Complex (dp), intent(in) :: f
    Complex (dp), intent(inout) :: E(NP,NP), Fm(NP,NP)
    Integer, intent(out) :: kind_of
    Complex (dp) :: up(m), down(m)
    Integer :: j, l
    Logical :: with_field
    with_field = (dir > 0) .eqv. (slot == TILE_BEFORE)
    up = exp(phi(Op%type,f)*Op%g*Op%E(1:m))
    down = exp(-phi(Op%type,f)*Op%g*Op%E(1:m))
    If (Op%diag) Then
       kind_of = merge(TILE_DIAGONAL, TILE_NO_WRAP, with_field)
       If (.not. with_field) Return
       Do j = 1, m
          E(j,j) = merge(up(j), down(j), dir > 0)
          Fm(j,j) = merge(down(j), up(j), dir > 0)
       Enddo
       Return
    Endif
    kind_of = TILE_DENSE
    Do l = 1, m
       Do j = 1, m
          If (dir > 0 .and. with_field) Then
             E(j,l) = up(j)*conjg(Op%U(l,j))
             Fm(j,l) = Op%U(j,l)*down(l)
          Else If (dir > 0) Then
             E(j,l) = Op%U(j,l)
             Fm(j,l) = conjg(Op%U(l,j))
          Else If (with_field) Then
             E(j,l) = Op%U(j,l)*down(l)
             Fm(j,l) = up(j)*conjg(Op%U(l,j))
          Else
             E(j,l) = conjg(Op%U(l,j))
             Fm(j,l) = Op%U(j,l)
          Endif
       Enddo
    Enddo
  End Subroutine wrap_matrices

  ! ---------------------------------------------------------------- the device

  !> All blocks of the slice for the walkers w0+1 .. w0+width as one group
  Subroutine run(c, width, w0, every, idle, res, what)
    Type (slice_t), intent(in) :: c
    Integer, intent(in) :: width, w0
    Logical, intent(in) :: every, idle
    Type (result_t), intent(inout) :: res
    Character (len=*), intent(in) :: what
    Type (tile_work_t) :: t
    Type (tile_visits_t) :: vs
    Complex (dp), allocatable :: G(:,:,:)
    Integer :: b, w, v, nf, p
    Allocate (G(NS,NS,c%nfl*width))
    Do w = 1, width
       Do nf = 1, c%nfl
          G(:,:,nf+(w-1)*c%nfl) = c%G0(:,:,nf,w0+w)
       Enddo
    Enddo
    Call t%alloc(NS, c%mb, c%flav(1:c%nfe), width, c%nblk)
    Call vs%alloc(t, NP, NV, c%src(1:c%nfl), c%conj_src(1:c%nfl), c%nsun)
    Call fill(c, t, vs, w0, idle)
    Call open_storage(t, vs, G)
    Do b = 1, c%nblk
       Call Tile_gather(t, b, G, NS, c%nfl)
       Call Tile_decide(t, vs, b)
       Call from_i(size(t%active), t%active)
       res%active(w0+1:w0+width,b) = t%active
       Call check_tile_padding(t, b, what)
       Call Tile_flush(t, b, G, NS, c%nfl, every)
    Enddo
    Call from_i(size(vs%accept), vs%accept)
    Call from_i(size(vs%phase_ok), vs%phase_ok)
    Call from_z(size(vs%ratio), vs%ratio)
    Call from_d(size(vs%weight), vs%weight)
    Call from_z(size(vs%phase_after), vs%phase_after)
    Call from_z(size(vs%phase), vs%phase)
    Call from_z(size(G), G)
    Do v = 1, NV
       p = v
       If (exchange) p = partner(c, v)
       res%accept(w0+1:w0+width,p) = vs%accept(:,v)
       res%phase_ok(w0+1:w0+width,p) = vs%phase_ok(:,v)
       res%ratio(w0+1:w0+width,p) = vs%ratio(:,v)
       res%weight(w0+1:w0+width,p) = vs%weight(:,v)
       res%phase(w0+1:w0+width,p) = vs%phase_after(:,v)
    Enddo
    res%last_phase(w0+1:w0+width) = vs%phase
    Do w = 1, width
       Do nf = 1, c%nfl
          res%G(:,:,nf,w0+w) = G(:,:,nf+(w-1)*c%nfl)
       Enddo
    Enddo
    Call close_storage(t, vs, G)
  End Subroutine run

  !> the kernel leaves the entries beyond k(w) alone
  Subroutine check_tile_padding(t, b, what)
    Type (tile_work_t), intent(inout) :: t
    Integer, intent(in) :: b
    Character (len=*), intent(in) :: what
    Integer :: w, k
    Logical :: ok
    Call from_z(size(t%A), t%A)
    Call from_z(size(t%K_RR), t%K_RR)
    Do w = 1, t%nw
       k = t%k(w,b)
       ok = all(dist(t%A(1:k,1:k,:,w), zero) < huge(1.d0)) .and. all(dist(t%K_RR(1:k,1:k,:,w), zero) < huge(1.d0))
       If (b == 1) ok = ok .and. all(same(t%A(k+1:,:,:,w), nan)) .and. all(same(t%K_RR(:,k+1:,:,w), nan))
       If (mode == 'check') Call note(PADDING, ok, what)
    Enddo
    If (initial) Return
    t%A = junk; t%K_RR = junk
  End Subroutine check_tile_padding

  Subroutine check_case(layout, round, dir, mb, own, wide)
    Integer, intent(in) :: layout, round, dir, mb
    Logical, intent(in) :: own, wide
    Type (slice_t), allocatable :: c
    Type (result_t), allocatable :: four, single, quiet
    Integer :: w, v
    Logical :: every, seen
    Character (len=80) :: what
    Write (what,'(A,6(1X,I0))') 'layout round dir mb own wide', layout, round, dir, mb, merge(1,0,own), merge(1,0,wide)
    Allocate (c, four, single, quiet)
    c%nsun = round
    c%wide = wide
    c%dir = dir
    c%mb = mb
    Call new_model(layout, c)
    Call reference(c, own)
    Call cut(c)
    Do w = 1, NW
       seen = .false.
       Do v = 1, NV
          If (any(c%first(1:c%nblk) == v)) seen = .false.
          If (.not. c%proposed(w,v)) Cycle
          decisions = decisions + 1
          If (seen) interior = interior + 1
          Call record(0, c%wdense(w,v), c%weight(w,v))
          s0_largest = max(s0_largest, c%s(TILE_S0,w,v))
          If (c%accept(w,v)) accepted = accepted + 1
          If (c%accept(w,v)) seen = .true.
          by_type(vtype(c%order(v,w))) = by_type(vtype(c%order(v,w))) + 1
          by_rank(max_rank(c, w, v)) = by_rank(max_rank(c, w, v)) + 1
       Enddo
    Enddo
    Do w = 1, NW
       Do v = 1, c%nfe
          green_sum = green_sum + sum(abs(c%G(:,:,c%flav(v),w) - c%Gdense(:,:,c%flav(v),w)))/dble(NS*NS)
          green_n = green_n + 1
       Enddo
    Enddo
    every = mod(round, 2) == 0
    four%active = -1; single%active = -1; quiet%active = -1
    four%G = nan; single%G = nan; quiet%G = nan
    Call run(c, NW, 0, every, .false., four, what)
    Call compare(c, four, 2, what)
    Do w = 1, NW
       Call run(c, 1, w-1, every, .false., single, what)
    Enddo
    Call compare(c, single, 1, what)
    Call note(GROUP, all(four%accept == single%accept) .and. all(four%phase_ok == single%phase_ok) .and. &
         & all(same(four%ratio, single%ratio)) .and. &
         & all(same(cmplx(four%weight,0.d0,dp), cmplx(single%weight,0.d0,dp))) .and. all(same(four%phase, single%phase)) .and. &
         & all(same(four%last_phase, single%last_phase)) .and. all(four%active == single%active), what)
    Call note(GROUP, all(same(four%G, single%G)), what//' G')
    If (.not. exchange) Then
       Call run(c, NW, 0, .false., .true., quiet, what)
       Call note(ACTIVE, all(quiet%active(2,1:c%nblk) == 0) .and. all(same(quiet%G(:,:,:,2), c%G0(:,:,:,2))), what//' idle')
       Call note(ACTIVE, all(quiet%active(3,1:c%nblk) == 1) .and. all(quiet%accept(2:3,:) == 0), what//' wraps only')
       Call note(ACTIVE, all(same(quiet%last_phase(2:3), c%phase0(2:3))), what//' phase')
       Do w = 1, c%nfe
          Call note(ACTIVE, all(dist(quiet%G(:,:,c%flav(w),3), c%Gwrap(:,:,c%flav(w),3)) <= TOL), what//' wrapped G')
       Enddo
    Endif
    Call Clear_Ham_state()
  End Subroutine check_case

  Integer Function max_rank(c, w, v)
    Type (slice_t), intent(in) :: c
    Integer, intent(in) :: w, v
    Integer :: f
    max_rank = 1
    Do f = 1, c%nfe
       max_rank = max(max_rank, Op_V(c%order(v,w),c%flav(f))%N_non_zero)
    Enddo
  End Function max_rank

  !> error of a weight x against that of the host variant y; column 0: the host pair
  Subroutine record(column, x, y)
    Integer, intent(in) :: column
    Real (dp), intent(in) :: x, y
    Integer :: n
    If (column == 0) Then
       nrec_host = nrec_host + 1
       n = nrec_host
    Else
       nrec_dev(column) = nrec_dev(column) + 1
       n = nrec_dev(column)
    Endif
    raw(n,column) = dist(cmplx(x, 0.d0, dp), cmplx(y, 0.d0, dp))
    clipped(column) = max(clipped(column), dist(cmplx(min(1.d0, x), 0.d0, dp), cmplx(min(1.d0, y), 0.d0, dp)))
  End Subroutine record

  Subroutine compare(c, res, iw, what)
    Type (slice_t), intent(in) :: c
    Type (result_t), intent(in) :: res
    Integer, intent(in) :: iw          !< 1: groups of one, 2: group of four
    Character (len=*), intent(in) :: what
    Integer :: w, v, f, nf
    Real (dp) :: d(2)
    Logical :: ok
    Do w = 1, NW
       Do v = 1, NV
          ok = res%accept(w,v) == merge(1, 0, c%accept(w,v))
          If (.not. ok) flipped(iw) = flipped(iw) + 1
          Call note(DECISION, ok, what)
          d(1) = dist(res%ratio(w,v), c%ratio(w,v))
          d(2) = dist(res%ratio(w,v), c%dense(w,v))
          If (c%proposed(w,v)) Then
             Call record(iw, res%weight(w,v), c%weight(w,v))
          Else
             Call note(WEIGHT_K, same(cmplx(res%weight(w,v), 0.d0, dp), zero), what//' weight without a proposal')
          Endif
          worst(1:2) = max(worst(1:2), d(1:2))
          If (max(d(1), d(2)) > TOL) wrong(iw) = wrong(iw) + 1
          Call note(RATIO_K, max(d(1), d(2)) <= TOL, what)
          worst(3) = max(worst(3), dist(res%phase(w,v), c%phase(w,v)))
          Call note(PHASE_K, dist(res%phase(w,v), c%phase(w,v)) <= TOL, what)
       Enddo
       Call note(PHASE_K, same(res%last_phase(w), res%phase(w,NV)), what//' last')
       Call note(PHASE_K, all(res%phase_ok(w,:) == 1), what//' phase_ok')
       Do f = 1, c%nfe
          nf = c%flav(f)
          d(1) = maxval(dist(res%G(:,:,nf,w), c%G(:,:,nf,w)))
          d(2) = maxval(dist(res%G(:,:,nf,w), c%Gdense(:,:,nf,w)))
          worst(4:5) = max(worst(4:5), d(1:2))
          Call note(GREEN, max(d(1), d(2)) <= TOL, what)
       Enddo
       Do nf = 1, c%nfl
          If (c%conj_src(nf) == 1) Call note(PADDING, all(same(res%G(:,:,nf,w), c%G0(:,:,nf,w))), what//' other flavour')
       Enddo
       Call note(ACTIVE, all(res%active(w,1:c%nblk) == 1), what)
    Enddo
  End Subroutine compare

  Subroutine trace()
    Type (slice_t), allocatable :: c
    Type (tile_work_t) :: t
    Type (tile_visits_t) :: vs
    Complex (dp), allocatable :: G(:,:,:)
    Integer :: b, w, nf
    Allocate (c)
    c%nsun = 2; c%dir = 1; c%mb = 12; c%wide = .false.
    Call new_model(2, c)
    Call reference(c, .false.)
    Call cut(c)
    Allocate (G(NS,NS,c%nfl*NW))
    Do w = 1, NW
       Do nf = 1, c%nfl
          G(:,:,nf+(w-1)*c%nfl) = c%G0(:,:,nf,w)
       Enddo
    Enddo
    Call t%alloc(NS, c%mb, c%flav(1:c%nfe), NW, c%nblk)
    Call vs%alloc(t, NP, NV, c%src(1:c%nfl), c%conj_src(1:c%nfl), c%nsun)
    Call fill(c, t, vs, 0, .false.)
    Call open_storage(t, vs, G)
    Do b = 1, c%nblk
       Call mark('gather', b)
       Call Tile_gather(t, b, G, NS, c%nfl)
       Call mark('decide', b)
       Call Tile_decide(t, vs, b)
       Call mark('flush', b)
       Call Tile_flush(t, b, G, NS, c%nfl, .true.)
       Call mark('end', b)
    Enddo
    Call mark('download (test)', 0)
    Call from_i(size(vs%accept), vs%accept)
    Call mark('end of trace', 0)
    Write (*,'(3(A,I0))') 'tile chain trace done: blocks ', c%nblk, ', visits ', NV, ', walkers ', NW
    Call close_storage(t, vs, G)
  End Subroutine trace

  Subroutine mark(what, b)
    Character (len=*), intent(in) :: what
    Integer, intent(in) :: b
    Write (error_unit,'(3A,I0)') '#MARK ', what, ' block ', b
    Flush (error_unit)
  End Subroutine mark

  Subroutine refuse()
    Type (tile_work_t) :: t
    Type (tile_visits_t) :: vs
    Integer :: flavours(1), none(1)
    flavours = 1
    none = 0
    Call t%alloc(NS, 12, flavours, 1, 1)
    Call vs%alloc(t, 9, 1, flavours, none, 1)
    Write (*,'(A)') 'NOT STOPPED'
  End Subroutine refuse

  Subroutine open_storage(t, vs, G)
    Type (tile_work_t), intent(inout) :: t
    Type (tile_visits_t), intent(inout) :: vs
    Complex (dp), intent(inout) :: G(:,:,:)
    t%active = -5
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
    Call map_i(size(vs%src), vs%src)
    Call map_i(size(vs%conj_src), vs%conj_src)
    Call map_i(size(vs%sizes), vs%sizes)
    Call map_i(size(vs%ranks), vs%ranks)
    Call map_i(size(vs%pos), vs%pos)
    Call map_i(size(vs%wrap), vs%wrap)
    Call map_i(size(vs%proposed), vs%proposed)
    Call map_i(size(vs%accept), vs%accept)
    Call map_i(size(vs%phase_ok), vs%phase_ok)
    Call map_z(size(vs%E_row), vs%E_row)
    Call map_z(size(vs%F_col), vs%F_col)
    Call map_z(size(vs%ex), vs%ex)
    Call map_z(size(vs%ea), vs%ea)
    Call map_z(size(vs%phase), vs%phase)
    Call map_z(size(vs%ratio), vs%ratio)
    Call map_z(size(vs%phase_after), vs%phase_after)
    Call map_z(size(vs%X), vs%X)
    Call map_z(size(vs%Z), vs%Z)
    Call map_d(size(vs%s), vs%s)
    Call map_d(size(vs%weight), vs%weight)
    Call map_d(size(vs%fac), vs%fac)
    If (initial) Return
    t%sites = 1; t%active = 7                    ! flav, k, kpad, first and last are read on the host too
    t%GS = junk; t%A = junk; t%B = junk; t%K_RR = junk; t%C = junk; t%R = junk; t%W = junk
    G = junk
    vs%src = 1; vs%conj_src = 0; vs%sizes = 0; vs%ranks = 0; vs%pos = 1; vs%wrap = 0; vs%proposed = 0; vs%accept = 7
    vs%phase_ok = 7
    vs%E_row = junk; vs%F_col = junk; vs%ex = junk; vs%ea = junk; vs%phase = junk; vs%ratio = junk; vs%phase_after = junk
    vs%X = junk; vs%Z = junk; vs%s = 5.d0; vs%weight = 5.d0; vs%fac = 5.d0
  End Subroutine open_storage

  Subroutine close_storage(t, vs, G)
    Type (tile_work_t), intent(inout) :: t
    Type (tile_visits_t), intent(inout) :: vs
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
    Call unmap_i(size(vs%src), vs%src)
    Call unmap_i(size(vs%conj_src), vs%conj_src)
    Call unmap_i(size(vs%sizes), vs%sizes)
    Call unmap_i(size(vs%ranks), vs%ranks)
    Call unmap_i(size(vs%pos), vs%pos)
    Call unmap_i(size(vs%wrap), vs%wrap)
    Call unmap_i(size(vs%proposed), vs%proposed)
    Call unmap_i(size(vs%accept), vs%accept)
    Call unmap_i(size(vs%phase_ok), vs%phase_ok)
    Call unmap_z(size(vs%E_row), vs%E_row)
    Call unmap_z(size(vs%F_col), vs%F_col)
    Call unmap_z(size(vs%ex), vs%ex)
    Call unmap_z(size(vs%ea), vs%ea)
    Call unmap_z(size(vs%phase), vs%phase)
    Call unmap_z(size(vs%ratio), vs%ratio)
    Call unmap_z(size(vs%phase_after), vs%phase_after)
    Call unmap_z(size(vs%X), vs%X)
    Call unmap_z(size(vs%Z), vs%Z)
    Call unmap_d(size(vs%s), vs%s)
    Call unmap_d(size(vs%weight), vs%weight)
    Call unmap_d(size(vs%fac), vs%fac)
    Call vs%dealloc()
    Call t%dealloc()
  End Subroutine close_storage

  Subroutine map_z(m, x)
    Integer, intent(in) :: m
    Complex (dp), intent(inout) :: x(m)
    !$omp target enter data map(to: x)
  End Subroutine map_z

  Subroutine map_d(m, x)
    Integer, intent(in) :: m
    Real (dp), intent(inout) :: x(m)
    !$omp target enter data map(to: x)
  End Subroutine map_d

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

  Subroutine unmap_d(m, x)
    Integer, intent(in) :: m
    Real (dp), intent(inout) :: x(m)
    !$omp target exit data map(delete: x)
  End Subroutine unmap_d

  Subroutine unmap_i(m, x)
    Integer, intent(in) :: m
    Integer, intent(inout) :: x(m)
    !$omp target exit data map(delete: x)
  End Subroutine unmap_i

  Subroutine from_z(m, x)
    Integer, intent(in) :: m
    Complex (dp), intent(inout) :: x(m)
    !$omp target update from(x)
  End Subroutine from_z

  Subroutine from_d(m, x)
    Integer, intent(in) :: m
    Real (dp), intent(inout) :: x(m)
    !$omp target update from(x)
  End Subroutine from_d

  Subroutine from_i(m, x)
    Integer, intent(in) :: m
    Integer, intent(inout) :: x(m)
    !$omp target update from(x)
  End Subroutine from_i

End Program tile_chain_test
