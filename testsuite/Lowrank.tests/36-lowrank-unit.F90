! 36-lowrank-unit: unit-level harness for low-rank (delayed / submatrix) local updates.
!
! Reference engine: the real Upgrade2 in mode "Intermediate" (returns the full ratio
! in Prev_Ratiotot and always accepts), applied to G_ref (accepted proposals) or to a
! copy of G_ref (rejected proposals).
! Candidate engines are dispatched through cand_init / cand_hook / cand_propose /
! cand_accept / cand_flush (select case on the scheme id). Adding a scheme means adding
! one branch to each of these routines plus its state; the driver stays unchanged.
!
! Per vertex the driver mirrors WRAPGRUP / WRAPGRDO (Prog/montecarlo/propagation/Wrapgr_mod.F90):
!   up  : pre_wrap -> Op_Wrapup type 1 (old phi) -> hook(1,+1) -> propose -> decide
!         -> Op_Wrapup type 2 -> hook(2,+1)
!   down: pre_wrap -> Op_Wrapdo type 2 -> hook(2,-1) -> propose -> decide
!         -> Op_Wrapdo type 1 (new phi) -> hook(1,-1)
! The hook is called after both wraps of every eligible vertex (kind = N_type of the wrap just done).
! pre_wrap flushes a low-rank candidate before an ineligible vertex; such a vertex then gets no
! hook and the standard Upgrade2 on the candidate's G.
! Eligibility (Lowrank_init): delayed = support max_f Op_V(n,f)%N <= 8; submatrix = diagonal rank-1
! while SUBMATRIX_RANKN = .false. (project 1), the delayed rule once it is .true.; checked per case.
! Case mixed: Mz vertices with interleaved V_SUN bonds (eligible for delayed, not for rank-1 submatrix).
! Case asym: flavour 2's vertex sites are another permutation than flavour 1's (the per-flavour
! pending sets S differ), and every 8th vertex has g = 0 in flavour 2, so Delta = 0 exactly there.
! Case repeat_skip = repeat with a deterministic skip mask: some vertices are wrapped (and hooked) but not
! proposed (no propose/accept, as when the T0/Propose_S0 proposal is rejected before Upgrade), so the
! hook rescale of the pending state stays in use without a following flush.
! Rank-N cases (Mz on-site vertices interleaved unless stated): jz (Predefined_Int_Jz, diagonal N = 2),
! sasb_zz (Predefined_Int_SaSb('z','z'), diagonal N = 4, N_FL = 1 spin-orbital layout), tv_bond (V_SUN ring
! bonds), kondo_j (V_SUN and VJ_SUN between c and f sites), ising1 (Ising_SUN, field type 1), sp_type4
! (type-4 bonds, flip_protocol 2), nd_zero (O = (1 1; 1 1)/2: r = 1 < N_P), asym_rn (flavour 1 V_SUN,
! flavour 2 cycles through nd_zero, V_SUN with g = 0 and a diagonal N = 2 operator), gt_bonds (bonds with
! g_t), diag_e0 (diagonal N = 3 with one E = 0), bonds_skip (tv_bond with the skip mask), bonds_illcond
! (tv_bond's structure at Ndim = 32 with the ill-conditioned similarity S = I + 0.2 R), rep_mixed (rank-1 and bonds revisiting sites within a
! slice), padcap (overlapping bonds only), bigop (diagonal N = 9 vertices: ineligible for both schemes).
! Between slices: flush, compare, then the same dense similarity G <- S G S^{-1} on every G,
! S = I + 0.1 R / sqrt(Ndim) (R complex Gaussian). Cases mz_illcond / bonds_illcond use S = I + 0.1 R /
! S = I + 0.2 R, which drive cond(1+A) to ~1e8: deliberately hard cases with their own tolerance TOL_ILL.
! Each engine receives the same initial configuration. Every call sees the OLD field, and
! the driver sets the field after the decision.
!
! The standard path's own drift is measured against an exact recomputation (1+A)^{-1},
! with A tracked explicitly (cf. docs/scripts/check_formulas.py).
!
! Build with -DLOWRANK_UNIT_SELFTEST to perturb one candidate G entry by 1e-8
! (case mz, up, first N_delay, end of slice 1): the harness must then fail.

module lowrank_unit_harness
  Use field_state_mod, only: field_view_t, local_update_t

   use Hamiltonian_main, only: N_FL_eff, Calc_Fl_map, Set_model_for_testing, Setup_flavor_map, &
        &                      Clear_Ham_state
   use Operator_mod
   use Fields_mod
   use Predefined_Int
   use upgrade_mod
   use Random_Wrap
   Use walker_report_mod, only: walker_report_t
   use Lowrank_update_mod, only: Lowrank_init, Lowrank_finalize, Lowrank_propose, Lowrank_accept, &
        &                        Lowrank_wrap_hook, Lowrank_flush, Lowrank_eligible, &
        &                        Lowrank_pending, Lowrank_max_pending_cols, Lowrank_current_G, &
        &                        Lowrank_current_N_delay, Lowrank_set_N_delay
   implicit none
   Type(local_update_t), target :: work_local
   Type(legacy_rng_t), target :: test_rng
   Type(walker_report_t), target :: test_report

   integer, parameter :: dp = kind(0.d0)

   ! File to which Lowrank_init appends its scheme line (its default; main passes Temp_<igroup>/info)
   character(len=*), parameter :: info_path = 'info'

   ! The model is built here and then published to Hamiltonian_main, whose state is PROTECTED
   ! (publish_model). Op_V shares the pointer components with the published copy.
   integer :: Ndim, N_FL, N_SUN
   type(Operator), allocatable :: Op_V(:,:)
   logical :: model_published = .false.

   ! Tolerances: TOL_UNIT for the well-conditioned cases,
   ! TOL_ILL for mz_illcond and bonds_illcond (cond(1+A) ~ 1e8, errors scale ~ cond * eps).
   real(dp), parameter :: TOL_UNIT = 1.0d-10
   real(dp), parameter :: TOL_ILL  = 1.0d-8

   integer, parameter :: N_CASES = 23
   integer, parameter :: CASE_MZ = 1, CASE_DENSITY = 2, CASE_CONTINUOUS = 3, CASE_REPEAT = 4
   integer, parameter :: CASE_MZ_ILLCOND = 5   ! mz with the unnormalised S = I + 0.1 R
   integer, parameter :: CASE_MIXED = 6        ! Mz vertices with interleaved V_SUN bonds
   integer, parameter :: CASE_ASYM = 7         ! flavour-dependent site permutations, Delta = 0 vertices
   integer, parameter :: CASE_REPEAT_SKIP = 8  ! repeat, with unproposed (skipped) vertices
   ! Rank-N cases (see the header)
   integer, parameter :: CASE_JZ = 9, CASE_SASB_ZZ = 10, CASE_TV_BOND = 11, CASE_KONDO_J = 12
   integer, parameter :: CASE_ISING1 = 13, CASE_SP_TYPE4 = 14, CASE_ND_ZERO = 15, CASE_ASYM_RN = 16
   integer, parameter :: CASE_GT_BONDS = 17, CASE_DIAG_E0 = 18, CASE_BONDS_SKIP = 19
   integer, parameter :: CASE_BONDS_ILLCOND = 20, CASE_REP_MIXED = 21, CASE_PADCAP = 22, CASE_BIGOP = 23
   character(len=13), parameter :: case_name(N_CASES) = &
        & [character(len=13) :: 'mz', 'density', 'continuous', 'repeat', 'mz_illcond', 'mixed', 'asym', &
        &  'repeat_skip', 'jz', 'sasb_zz', 'tv_bond', 'kondo_j', 'ising1', 'sp_type4', 'nd_zero', 'asym_rn', &
        &  'gt_bonds', 'diag_e0', 'bonds_skip', 'bonds_illcond', 'rep_mixed', 'padcap', 'bigop']
   integer, parameter :: ASYM_ZERO_PERIOD = 8  ! case asym: vertex n has g = 0 in flavour 2 iff mod(n, 8) == 3
   integer, parameter :: MIXED_BOND_PERIOD = 9 ! case mixed: vertex n is a bond iff mod(n, 9) == 5

   ! Submatrix expectations: .false. = project 1 (eligible iff diagonal rank-1 in every flavour; the
   ! repeated-site flush in Lowrank_propose is asserted); .true. = rank-N submatrix (Task 5: eligibility
   ! as delayed, no repeated-site flush).
   logical, parameter :: SUBMATRIX_RANKN = .true.
   integer, parameter :: N_P_LIM_TEST = 8      ! Lowrank_update_mod's N_P_LIM (support limit)

   ! Candidate schemes
   integer, parameter :: N_SCHEMES = 3
   integer, parameter :: SCHEME_STANDARD = 1, SCHEME_DELAYED = 2, SCHEME_SUBMATRIX = 3
   character(len=10), parameter :: scheme_name(N_SCHEMES) = &
        & [character(len=10) :: 'standard', 'delayed', 'submatrix']
   ! Row labels of the cross-slice variant (delayed, submatrix with cross_slice = .true.)
   character(len=10), parameter :: scheme_name_cs(N_SCHEMES) = &
        & [character(len=10) :: 'standrd_cs', 'delayed_cs', 'submat_cs']

   integer, parameter :: N_NDELAY = 5
   integer, parameter :: N_DELAY_LIST(N_NDELAY) = [1, 2, 7, 32, 1000]

   integer, parameter :: N_SLICES = 3
   real(dp), parameter :: DTAU = 0.1d0, U_HUB = 4.d0
   real(dp), parameter :: ACCEPT_FRACTION = 0.6d0
   real(dp), parameter :: Q_SCALE = 0.3d0     ! Q = I + Q_SCALE * R / sqrt(Ndim)
   real(dp), parameter :: S_SCALE = 0.1d0     ! S = I + S_SCALE * R / sqrt(Ndim)
                                              ! (mz_illcond: S = I + S_SCALE * R)
   ! bonds_illcond: tv_bond's structure at Ndim = 32 with S = I + S_SCALE_BONDS_ILL * R. At Ndim = 16 with the
   ! mz_illcond similarity (0.1) cond(1+A) reached only 7.9e5 (0.2-0.5: <= 2e7); Ndim = 32 with 0.2 gives
   ! cond(1+A) = 6.8e7 (down) / 2.7e8 (up) at the last slice, the regime of mz_illcond (1.9e8).
   real(dp), parameter :: S_SCALE_BONDS_ILL = 0.2d0
   ! Rank-N cases: couplings chosen so that cond(1+A) stays <= ~1e8 (the TOL_UNIT regime of the project-1
   ! cases); stronger real couplings on many overlapping bonds drive cond(1+A) to 1e10-1e16 within 3 slices,
   ! where the double-precision reference itself drifts (measured 2026-10-31: padcap with V = 1: 1.2e8,
   ! rep_mixed with V = 1: 9.6e12, nd_zero with g = 0.5: 1.1e10).
   real(dp), parameter :: V_BOND = 0.25d0     ! V_SUN / VJ_SUN with real coupling g = sqrt(DTAU V)
   real(dp), parameter :: G_ND   = 0.25d0     ! nd_zero operator (1 1; 1 1)/2
   real(dp), parameter :: U_REP  = 2.d0       ! rep_mixed: two Mz vertices per site and slice (U = 4: cond 5.6e8)

   integer :: M_ops                            ! number of vertices per slice

   ! Diagnostics of the last run_case
   integer  :: n_proposals, n_accepted
   real(dp) :: cond_Q_max, cond_S_max
   real(dp) :: cond_1pA_last                   ! max_f cond_2(1+A_f) at the last slice end
   integer  :: n_repeat_flush                  ! proposals at which Lowrank_propose flushed (pending dropped)
   integer  :: n_skipped                       ! vertices wrapped but not proposed (cases repeat_skip, bonds_skip)
   integer  :: n_elig_bad                      ! vertices whose Lowrank_eligible differs from the expectation
   integer  :: n_lowrank_vertices              ! vertices the candidate updates with its low-rank kernel
   integer  :: n_cap_bad                       ! accepts after which the pending rank exceeded max(N_delay, r)
   integer  :: max_pend_cols                   ! largest pending rank seen right after an accept

   ! ---- candidate state -------------------------------------------------
   integer :: cand_scheme = 0, cand_N_delay = 0
   ! Kept for the driver; always 0 in this version
   ! (low-rank schemes); cand_N_delay is then the value in use (Lowrank_current_N_delay)
   ! Auto section: if > 0, cand_init calls Lowrank_set_N_delay(cand_set_nd) right after Lowrank_init
   ! (low-rank schemes); cand_N_delay is then the value in use (Lowrank_current_N_delay)
   integer :: cand_set_nd = 0
   logical :: cand_cross = .false.                  ! cross-slice variant (low-rank schemes only)
   complex(dp), allocatable :: std_Gwork(:,:,:)     ! standard: Upgrade2 on a work copy

contains
  include "../upgrade_one.inc"


   ! =====================================================================
   ! Candidate interface
   ! =====================================================================
   subroutine cand_init(scheme, N_delay, cross_slice)
      integer, intent(in) :: scheme, N_delay
      logical, intent(in) :: cross_slice
      cand_scheme  = scheme
      cand_N_delay = N_delay
      cand_cross   = .false.   ! the cross-slice delay is not part of this version
      ! Every scheme needs the work copy: low-rank schemes use Upgrade2 at ineligible vertices.
      if (allocated(std_Gwork)) deallocate(std_Gwork)
      allocate(std_Gwork(Ndim, Ndim, N_FL))
      select case (scheme)
      case (SCHEME_STANDARD)
      case (SCHEME_DELAYED)
         ! Works on the driver's Gc (= G0 between flushes); prints the scheme info line.
         call Lowrank_init('delayed', N_delay)
      case (SCHEME_SUBMATRIX)
         call Lowrank_init('submatrix', N_delay)
      case default
         error stop 'cand_init: unknown scheme'
      end select
      if (scheme /= SCHEME_STANDARD) then
         if (cand_set_nd > 0) call Lowrank_set_N_delay(cand_set_nd)
         ! capacity assertion (CAP) against the value in use (N_delay <= 0: the automatic value)
         cand_N_delay = Lowrank_current_N_delay()
      endif
   end subroutine cand_init

   subroutine cand_finalize()
      if (allocated(std_Gwork)) deallocate(std_Gwork)
      select case (cand_scheme)
      case (SCHEME_DELAYED, SCHEME_SUBMATRIX)
         call Lowrank_finalize()
      end select
   end subroutine cand_finalize

   ! True iff the candidate updates vertex n_op with its low-rank kernel (as WRAPGRUP/WRAPGRDO).
   logical function cand_lowrank(n_op)
      integer, intent(in) :: n_op
      select case (cand_scheme)
      case (SCHEME_DELAYED, SCHEME_SUBMATRIX)
         cand_lowrank = Lowrank_eligible(n_op)
      case default
         cand_lowrank = .false.
      end select
   end function cand_lowrank

   ! Called at the start of every vertex, before any wrap: a low-rank candidate is flushed
   ! before an ineligible vertex (WRAPGRUP/WRAPGRDO: flush, then the standard path).
   subroutine cand_pre_wrap(Gc, n_op)
      complex(dp), intent(inout) :: Gc(:,:,:)
      integer,     intent(in)    :: n_op
      select case (cand_scheme)
      case (SCHEME_DELAYED, SCHEME_SUBMATRIX)
         if (.not. Lowrank_eligible(n_op)) call Lowrank_flush(work_local%pending, Gc)
      end select
   end subroutine cand_pre_wrap

   ! Called after every wrap of vertex n_op: kind = N_type of the wrap just done (1 or 2),
   ! dir = +1 up, -1 down. Unconditional for an eligible vertex (as WRAPGRUP/WRAPGRDO).
   subroutine cand_hook(Gc, n_op, nt, HS_field, kind, dir)
      complex(dp), intent(inout) :: Gc(:,:,:)
      integer,     intent(in)    :: n_op, nt, kind, dir
      complex(dp), intent(in)    :: HS_field
      if (cand_lowrank(n_op)) call Lowrank_wrap_hook(work_local%pending, n_op, nt, HS_field, kind, dir, Gc)
   end subroutine cand_hook

   ! Expected eligibility of vertex n_op for scheme (see the header)
   logical function expected_eligible(scheme, n_op)
      integer, intent(in) :: scheme, n_op
      integer :: nf
      logical :: small, diag_rank1_all
      small = .true.; diag_rank1_all = .true.
      do nf = 1, N_FL
         if (Op_V(n_op,nf)%N > N_P_LIM_TEST) small = .false.
         if (Op_V(n_op,nf)%N_non_zero > 1 .or. .not. Op_V(n_op,nf)%diag) diag_rank1_all = .false.
      enddo
      select case (scheme)
      case (SCHEME_DELAYED)
         expected_eligible = small
      case (SCHEME_SUBMATRIX)
         if (SUBMATRIX_RANKN) then
            expected_eligible = small
         else
            expected_eligible = diag_rank1_all
         endif
      case default
         expected_eligible = .false.
      end select
   end function expected_eligible

   ! Returns the full Upgrade2-style ratio. trial%f(n_op,nt) holds the OLD field.
   subroutine cand_propose(trial, Gc, n_op, nt, HS_new, ratio)
      use Fields_mod, only: Fields
     Type(Fields), intent(inout), target :: trial
      complex(dp), intent(inout) :: Gc(:,:,:)
      integer,     intent(in)    :: n_op, nt
      complex(dp), intent(in)    :: HS_new
      complex(dp), intent(out)   :: ratio
      complex(dp)        :: phase
      logical            :: toggle
      character(len=64)  :: mode
      integer            :: pend_before
      if (.not. cand_lowrank(n_op)) then
         ! standard scheme, or an ineligible vertex of a low-rank scheme (flushed by cand_pre_wrap)
         std_Gwork = Gc
         ratio = cmplx(1.d0, 0.d0, dp)
         phase = cmplx(1.d0, 0.d0, dp)
         mode  = "Intermediate"
         call Upgrade_one([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], std_Gwork, n_op, nt, phase, HS_new, ratio, 1.d0, 1.d0, toggle, mode)
         return
      endif
      ! delayed or submatrix. A drop of the pending count = a flush inside Lowrank_propose
      ! (project-1 submatrix only: the site is already in the block; never with SUBMATRIX_RANKN).
      pend_before = Lowrank_pending()
      call Lowrank_propose(work_local%pending, trial, Gc, n_op, nt, HS_new, ratio)
      if (Lowrank_pending() < pend_before) n_repeat_flush = n_repeat_flush + 1
   end subroutine cand_propose

   ! Called only for accepted proposals, right after cand_propose.
   ! trial%f(n_op,nt) holds the OLD field.
   subroutine cand_accept(trial, Gc, n_op, nt, HS_new)
      use Fields_mod, only: Fields
     Type(Fields), intent(inout), target :: trial
      complex(dp), intent(inout) :: Gc(:,:,:)
      integer,     intent(in)    :: n_op, nt
      complex(dp), intent(in)    :: HS_new
      integer :: nf, r_last, p_after
      if (.not. cand_lowrank(n_op)) then
         Gc = std_Gwork
      else
         call Lowrank_accept(work_local%pending, trial, Gc, n_op, nt, HS_new)   ! sets trial%f(n_op,nt); the driver resets it
         ! Capacity rule (D5): with the flush before an accept (p > 0 and p + r > N_delay), the pending
         ! rank right after the append never exceeds max(N_delay, r) (r = this vertex's N_non_zero)
         r_last = 0
         do nf = 1, N_FL
            r_last = max(r_last, Op_V(n_op,nf)%N_non_zero)
         enddo
         p_after = Lowrank_max_pending_cols(work_local%pending)
         max_pend_cols = max(max_pend_cols, p_after)
         if (p_after > max(cand_N_delay, r_last)) n_cap_bad = n_cap_bad + 1
      endif
   end subroutine cand_accept

   ! Called at the end of every slice; afterwards Gc must hold the full G.
   subroutine cand_flush(Gc)
      complex(dp), intent(inout) :: Gc(:,:,:)
      select case (cand_scheme)
      case (SCHEME_STANDARD)
         ! no-op
      case (SCHEME_DELAYED, SCHEME_SUBMATRIX)
         call Lowrank_flush(work_local%pending, Gc)
      end select
   end subroutine cand_flush

   ! Upgrade2 (mode Final) through a low-rank variant of the slot local_update: the variant's operations are the same
   ! for delayed, submatrix and auto (Lowrank_init chose the scheme); the standard variant is picked again afterwards.
   subroutine upgrade_lr(trial, G, n_op, nt, phase, hs_new, toggle)
      use Fields_mod, only: Fields
      use accelerate_mod, only: Local_update_pick
     Type(Fields), intent(inout), target :: trial
      complex(dp), intent(inout) :: G(:,:,:), phase
      integer,     intent(in)    :: n_op, nt
      complex(dp), intent(in)    :: hs_new
      logical,     intent(out)   :: toggle
      complex(dp)       :: prev
      character(len=64) :: mode
      prev = cmplx(1.d0, 0.d0, dp)
      mode = "Final"
      call Local_update_pick('delayed')
      call Upgrade_one([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, n_op, nt, phase, hs_new, prev, 1.d0, 1.d0, toggle, mode, .false.)
      call Local_update_pick('standard')
   end subroutine upgrade_lr

   ! =====================================================================
   ! Linear algebra helpers
   ! =====================================================================
   subroutine invert(A)
      complex(dp), intent(inout) :: A(:,:)
      integer :: n, info, lwork
      integer, allocatable :: ipiv(:)
      complex(dp), allocatable :: work(:)
      n = size(A, 1)
      lwork = 64 * n
      allocate(ipiv(n), work(lwork))
      call ZGETRF(n, n, A, n, ipiv, info)
      if (info /= 0) error stop 'invert: ZGETRF failed'
      call ZGETRI(n, A, n, ipiv, work, lwork, info)
      if (info /= 0) error stop 'invert: ZGETRI failed'
   end subroutine invert

   real(dp) function cond2(A)
      use, intrinsic :: ieee_exceptions, only: ieee_get_halting_mode, ieee_set_halting_mode, &
           &                                   ieee_set_flag, ieee_usual
      complex(dp), intent(in) :: A(:,:)
      complex(dp), allocatable :: B(:,:), work(:)
      complex(dp) :: dummy(1,1)
      real(dp), allocatable :: s(:), rwork(:)
      integer :: n, info, lwork
      logical :: halt(size(ieee_usual))
      n = size(A, 1)
      lwork = 8 * n
      allocate(B(n,n), work(lwork), s(n), rwork(5*n))
      B = A
      ! Reference LAPACK's ZGESVD raises IEEE flags internally; a build with -ffpe-trap (CI debug
      ! job) must not stop there. Halting is restored right after the call.
      call ieee_get_halting_mode(ieee_usual, halt)
      call ieee_set_halting_mode(ieee_usual, .false.)
      call ZGESVD('N', 'N', n, n, B, n, s, dummy, 1, dummy, 1, work, lwork, rwork, info)
      call ieee_set_flag(ieee_usual, .false.)
      call ieee_set_halting_mode(ieee_usual, halt)
      if (info /= 0) error stop 'cond2: ZGESVD failed'
      cond2 = s(1) / s(n)
   end function cond2

   complex(dp) function crandn()
      real(dp) :: x, y
      x = test_rng%gaussian()
      y = test_rng%gaussian()
      crandn = cmplx(x, y, dp) / sqrt(2.d0)
   end function crandn

   ! Random G0 = (1+A)^{-1}, A = Q diag(e^{x_i}) Q^{-1}, x_i ~ U[-4,4].
   subroutine random_initial_G(G, A)
      complex(dp), intent(out) :: G(:,:), A(:,:)
      complex(dp), allocatable :: Q(:,:), Qinv(:,:)
      integer :: i, j, n
      real(dp) :: x
      n = size(G, 1)
      allocate(Q(n,n), Qinv(n,n))
      do j = 1, n
         do i = 1, n
            Q(i,j) = Q_SCALE * crandn() / sqrt(real(n, dp))
         enddo
         Q(j,j) = Q(j,j) + 1.d0
      enddo
      cond_Q_max = max(cond_Q_max, cond2(Q))
      Qinv = Q
      call invert(Qinv)
      do j = 1, n
         x = 8.d0 * test_rng%uniform() - 4.d0
         Q(:,j) = Q(:,j) * exp(x)
      enddo
      A = matmul(Q, Qinv)
      G = A
      do i = 1, n
         G(i,i) = G(i,i) + 1.d0
      enddo
      call invert(G)
   end subroutine random_initial_G

   ! Exact G = (1+A)^{-1}
   subroutine exact_G(A, G)
      complex(dp), intent(in)  :: A(:,:)
      complex(dp), intent(out) :: G(:,:)
      integer :: i
      G = A
      do i = 1, size(A, 1)
         G(i,i) = G(i,i) + 1.d0
      enddo
      call invert(G)
   end subroutine exact_G

   ! =====================================================================
   ! Case setup
   ! =====================================================================
   subroutine publish_model()
      type(Operator), allocatable :: Op_V_pub(:,:), Op_T_pub(:,:)
      Op_V_pub = Op_V
      allocate(Op_T_pub(0, N_FL))
      call Set_model_for_testing(Ndim, N_FL, N_SUN, N_SLICES, 0, .false., .false., Op_T_pub, Op_V_pub)
      call Setup_flavor_map()
      model_published = .true.
   end subroutine publish_model

   subroutine clear_case(trial)
      use Fields_mod, only: Fields
     Type(Fields), intent(inout), target :: trial
      integer :: n, nf
      if (model_published) then
         call Clear_Ham_state()   ! clears the operators shared with Op_V
         deallocate(Op_V)
         model_published = .false.
      elseif (allocated(Op_V)) then
         do nf = 1, size(Op_V, 2)
            do n = 1, size(Op_V, 1)
               call Op_clear(Op_V(n,nf), Op_V(n,nf)%N)
            enddo
         enddo
         deallocate(Op_V)
      endif
      if (allocated(trial%f)) call trial%clear()
   end subroutine clear_case

   subroutine random_permutation(perm)
      integer, intent(out) :: perm(:)
      integer :: i, j, tmp
      perm = [(i, i = 1, size(perm))]
      do i = size(perm), 2, -1
         j = 1 + int(real(i, dp) * test_rng%uniform())
         if (j > i) j = i
         tmp = perm(i); perm(i) = perm(j); perm(j) = tmp
      enddo
   end subroutine random_permutation

   ! Case mixed: vertex n is a V_SUN bond (rank 2, not diagonal)
   logical function mixed_bond(case_id, n)
      integer, intent(in) :: case_id, n
      mixed_bond = (case_id == CASE_MIXED .and. mod(n, MIXED_BOND_PERIOD) == 5)
   end function mixed_bond

   subroutine setup_case(trial, case_id)
      use Fields_mod, only: Fields
     Type(Fields), intent(inout), target :: trial
      integer, intent(in) :: case_id
      integer, allocatable :: sites(:), base(:), pairs(:), sites2(:)
      type(Operator) :: Op_tmp
      integer :: n, nf, nt, k, i_mz, i_bond
      real(dp), parameter :: disc(4) = [-2.d0, -1.d0, 1.d0, 2.d0]

      call clear_case(trial)
      if (case_id >= CASE_JZ) then
         call setup_rankn_vertices(case_id)
      else
      select case (case_id)
      case (CASE_MZ, CASE_MZ_ILLCOND, CASE_ASYM)
         Ndim = 64; N_FL = 2; N_SUN = 1; M_ops = Ndim
      case (CASE_DENSITY)
         Ndim = 64; N_FL = 1; N_SUN = 2; M_ops = Ndim
      case (CASE_CONTINUOUS)
         Ndim = 48; N_FL = 2; N_SUN = 1; M_ops = Ndim
      case (CASE_REPEAT, CASE_REPEAT_SKIP)
         Ndim = 32; N_FL = 2; N_SUN = 1; M_ops = 2 * Ndim
      case (CASE_MIXED)
         ! Ndim Mz vertices plus one bond after every 8 of them (n = 5, 14, 23, ...)
         Ndim = 48; N_FL = 2; N_SUN = 1; M_ops = Ndim + Ndim / (MIXED_BOND_PERIOD - 1)
      case default
         error stop 'setup_case: unknown case'
      end select

      ! Vertex -> site: a fixed random permutation (repeat: of the doubled site list)
      allocate(sites(M_ops))
      if (case_id == CASE_REPEAT .or. case_id == CASE_REPEAT_SKIP) then
         allocate(base(M_ops))
         call random_permutation(base)
         do n = 1, M_ops
            sites(n) = mod(base(n) - 1, Ndim) + 1
         enddo
      elseif (case_id == CASE_MIXED) then
         ! sites(1:Ndim): the Mz vertices; pairs: the bond endpoints
         call random_permutation(sites(1:Ndim))
         allocate(pairs(Ndim))
         call random_permutation(pairs)
      else
         call random_permutation(sites)
      endif
      if (case_id == CASE_ASYM) then
         ! flavour 2: another permutation (re-drawn until it differs from flavour 1's at every vertex)
         allocate(sites2(M_ops))
         do
            call random_permutation(sites2)
            if (all(sites2 /= sites)) exit
         enddo
      endif

      allocate(Op_V(M_ops, N_FL))
      i_mz = 0; i_bond = 0
      do n = 1, M_ops
         if (mixed_bond(case_id, n)) then
            i_bond = i_bond + 1
            do nf = 1, N_FL
               call Predefined_Int_V_SUN(Op_V(n,nf), pairs(2*i_bond-1), pairs(2*i_bond), N_SUN, DTAU, 1.d0)
               if (Op_V(n,nf)%diag .or. Op_V(n,nf)%N_non_zero /= 2) &
                    & error stop 'setup_case: expected a non-diagonal rank-2 bond'
            enddo
            cycle
         endif
         i_mz = i_mz + 1
         select case (case_id)
         case (CASE_MZ, CASE_REPEAT, CASE_MZ_ILLCOND, CASE_REPEAT_SKIP)
            call Predefined_Int_U_MZ(Op_V(n,1), Op_V(n,2), sites(n), DTAU, U_HUB)
         case (CASE_ASYM)
            ! flavour 1 from site sites(n), flavour 2 from site sites2(n)
            call Predefined_Int_U_MZ(Op_V(n,1), Op_tmp, sites(n), DTAU, U_HUB)
            call Op_clear(Op_tmp, Op_tmp%N)
            ! every 8th vertex: U = 0 gives g = 0 (E_exp is set from g in Op_set), so Delta = 0 exactly in flavour 2
            if (mod(n, ASYM_ZERO_PERIOD) == 3) then
               call Predefined_Int_U_MZ(Op_tmp, Op_V(n,2), sites2(n), DTAU, 0.d0)
            else
               call Predefined_Int_U_MZ(Op_tmp, Op_V(n,2), sites2(n), DTAU, U_HUB)
            endif
            call Op_clear(Op_tmp, Op_tmp%N)
         case (CASE_MIXED)
            call Predefined_Int_U_MZ(Op_V(n,1), Op_V(n,2), sites(i_mz), DTAU, U_HUB)
         case (CASE_DENSITY)
            ! g = sqrt(-DTAU*U/N_SUN) is purely imaginary for U > 0
            call Predefined_Int_U_SUN(Op_V(n,1), sites(n), N_SUN, DTAU, U_HUB)
         case (CASE_CONTINUOUS)
            call Predefined_Int_U_MZ_continuous_HS(Op_V(n,1), Op_V(n,2), sites(n), DTAU, U_HUB)
         end select
         do nf = 1, N_FL
            if (.not. Op_V(n,nf)%diag .or. Op_V(n,nf)%N /= 1 .or. Op_V(n,nf)%N_non_zero /= 1) &
                 & error stop 'setup_case: expected diagonal rank-1 vertices'
         enddo
      enddo
      if (case_id == CASE_MIXED .and. (i_mz /= Ndim .or. i_bond /= M_ops - Ndim)) &
           & error stop 'setup_case: mixed vertex count'
      if (case_id == CASE_DENSITY) then
         if (abs(aimag(Op_V(1,1)%g)) < 1.d-12) error stop 'setup_case: density g is not complex'
      endif
      endif   ! project-1 cases
      call publish_model()

      ! Fields per operator type: 1 (Ising) +-1; 2 {+-1, +-2}; 3 continuous real; 4 discrete real part
      ! {+-1, +-2} plus a continuous imaginary part (Spin_Peierls), flip_protocol from the operator (2).
      ! (Op_Wrapup uses E_Exp(nint(real(HS))) for types 1 and 2.)
      call trial%make(M_ops, N_SLICES)
      do n = 1, M_ops
         trial%local_type(n) = Op_V(n,1)%type
         trial%local_protocol(n) = Op_V(n,1)%flip_protocol
      enddo
      do nt = 1, N_SLICES
         do n = 1, M_ops
            select case (trial%local_type(n))
            case (1)
               if (test_rng%uniform() < 0.5d0) then
                  trial%f(n,nt) = cmplx(-1.d0, 0.d0, dp)
               else
                  trial%f(n,nt) = cmplx( 1.d0, 0.d0, dp)
               endif
            case (2)
               k = 1 + int(4.d0 * test_rng%uniform())
               if (k > 4) k = 4
               trial%f(n,nt) = cmplx(disc(k), 0.d0, dp)
            case (4)
               k = 1 + int(4.d0 * test_rng%uniform())
               if (k > 4) k = 4
               ! |Im| <= 0.4 initially, one flip (Amplitude 1) moves it by <= 0.5: 1 + Im > 0 (real phi)
               trial%f(n,nt) = cmplx(disc(k), 0.8d0 * test_rng%uniform() - 0.4d0, dp)
            case default
               trial%f(n,nt) = cmplx(3.d0 * test_rng%uniform() - 1.5d0, 0.d0, dp)
            end select
         enddo
      enddo
   end subroutine setup_case

   ! Hand-built operator on sites P with matrix O, coupling g, field type optype (type 4: flip_protocol 2),
   ! optional time-dependent coupling g_t (allocated before Op_set, as the Hamiltonians do).
   subroutine make_op(Op, P, O, g, optype, g_t)
      type(Operator), intent(inout)        :: Op
      integer,        intent(in)           :: P(:), optype
      complex(dp),    intent(in)           :: O(:,:), g
      complex(dp),    intent(in), optional :: g_t(:)
      call Op_make(Op, size(P))
      Op%P     = P
      Op%O     = O
      Op%g     = g
      Op%alpha = cmplx(0.d0, 0.d0, dp)
      Op%type  = optype
      if (optype == 4) Op%flip_protocol = 2
      if (present(g_t)) then
         allocate(Op%g_t(size(g_t)))
         Op%g_t = g_t
      endif
      call Op_set(Op)
   end subroutine make_op

   ! Rank-N cases: sizes, Calc_Fl_map and Op_V (fields are set by setup_case). Unless stated otherwise
   ! the vertex list is, per site s = 1..Ndim: an Mz vertex on site perm(s), then the case's bond on
   ! (s, s+1) (ring).
   subroutine setup_rankn_vertices(case_id)
      integer, intent(in) :: case_id
      integer, allocatable :: perm(:)
      integer     :: n, nf, s, s1, s2, Ns, i
      complex(dp) :: Ooff(2,2), Ond(2,2), Odiag2(2,2), O3(3,3), O9(9,9), gt(N_SLICES)
      complex(dp), parameter :: c0 = (0.d0, 0.d0)

      select case (case_id)
      case (CASE_SASB_ZZ)
         ! spin-orbital layout: up orbitals 1..Ns, down orbitals Ns+1..2Ns; N_FL = 1
         Ndim = 16; N_FL = 1; N_SUN = 1; M_ops = 3 * (Ndim / 2)
      case (CASE_KONDO_J)
         ! c sites 1..Ns, f sites Ns+1..2Ns
         Ndim = 16; N_FL = 2; N_SUN = 1; M_ops = 3 * (Ndim / 2)
      case (CASE_REP_MIXED)
         Ndim = 16; N_FL = 2; N_SUN = 1; M_ops = 4 * Ndim
      case (CASE_PADCAP)
         Ndim = 16; N_FL = 2; N_SUN = 1; M_ops = 2 * Ndim
      case (CASE_BIGOP)
         Ndim = 12; N_FL = 2; N_SUN = 1; M_ops = Ndim + 3
      case (CASE_BONDS_ILLCOND)
         ! larger than tv_bond: the ill-conditioned similarity needs Ndim >= 32 (see S_SCALE_BONDS_ILL)
         Ndim = 32; N_FL = 2; N_SUN = 1; M_ops = 2 * Ndim
      case default
         Ndim = 16; N_FL = 2; N_SUN = 1; M_ops = 2 * Ndim
      end select

      allocate(perm(Ndim))
      call random_permutation(perm)
      allocate(Op_V(M_ops, N_FL))

      Ooff = c0; Ooff(1,2) = 1.d0; Ooff(2,1) = 1.d0              ! V_SUN-like bond
      Ond  = cmplx(0.5d0, 0.d0, dp)                               ! (1 1; 1 1)/2: eigenvalues 1, 0
      Odiag2 = c0; Odiag2(1,1) = 1.d0; Odiag2(2,2) = -1.d0       ! diagonal N = 2
      O3 = c0; O3(1,1) = 1.d0; O3(3,3) = -1.d0                    ! diagonal N = 3 with E = 0 in the middle
      O9 = c0
      do i = 1, 9
         O9(i,i) = real(1 - 2 * mod(i, 2), dp) * (1.d0 + 0.1d0 * i)
      enddo

      select case (case_id)
      case (CASE_SASB_ZZ)
         Ns = Ndim / 2
         do s = 1, Ns
            s2 = mod(s, Ns) + 1
            n  = 3 * (s - 1)
            call Predefined_Int_U_SUN(Op_V(n+1,1), s,      N_SUN, DTAU, U_HUB)
            call Predefined_Int_U_SUN(Op_V(n+2,1), s + Ns, N_SUN, DTAU, U_HUB)
            call Predefined_Int_SaSb(Op_V(n+3,1), 'z', 'z', s, s2, s + Ns, s2 + Ns, 1.d0, DTAU, 0.d0)
            if (.not. Op_V(n+3,1)%diag .or. Op_V(n+3,1)%N_non_zero /= 4) error stop 'setup: SaSb zz not diagonal rank 4'
         enddo
      case (CASE_KONDO_J)
         Ns = Ndim / 2
         do s = 1, Ns
            n = 3 * (s - 1)
            call Predefined_Int_U_MZ(Op_V(n+1,1), Op_V(n+1,2), s + Ns, DTAU, U_HUB)
            do nf = 1, N_FL
               call Predefined_Int_V_SUN (Op_V(n+2,nf), s, s + Ns, N_SUN, DTAU, V_BOND)
               call Predefined_Int_VJ_SUN(Op_V(n+3,nf), s, s + Ns, N_SUN, DTAU, V_BOND)
            enddo
         enddo
      case (CASE_REP_MIXED)
         ! per s: Mz(s), V_SUN(s, s+1), Jz(s, s+2), Mz(s+1); the next group starts with Mz(s+1) again
         do s = 1, Ndim
            s1 = mod(s, Ndim) + 1
            s2 = mod(s + 1, Ndim) + 1
            n  = 4 * (s - 1)
            call Predefined_Int_U_MZ(Op_V(n+1,1), Op_V(n+1,2), s, DTAU, U_REP)
            do nf = 1, N_FL
               call Predefined_Int_V_SUN(Op_V(n+2,nf), s, s1, N_SUN, DTAU, V_BOND)
            enddo
            call Predefined_Int_Jz(Op_V(n+3,1), Op_V(n+3,2), s, s2, DTAU, 1.d0)
            call Predefined_Int_U_MZ(Op_V(n+4,1), Op_V(n+4,2), s1, DTAU, U_REP)
         enddo
      case (CASE_PADCAP)
         ! bonds only: (s, s+1) for all s, then (s, s+3): every bond overlaps several earlier ones
         do s = 1, Ndim
            s1 = mod(s, Ndim) + 1
            s2 = mod(s + 2, Ndim) + 1
            do nf = 1, N_FL
               call Predefined_Int_V_SUN(Op_V(s,nf),        s, s1, N_SUN, DTAU, V_BOND)
               call Predefined_Int_V_SUN(Op_V(Ndim + s,nf), s, s2, N_SUN, DTAU, V_BOND)
            enddo
         enddo
      case (CASE_BIGOP)
         ! Mz on perm(1:4), bigop on sites 1..9, Mz on perm(5:8), V_SUN(2,7), Mz on perm(9:12), bigop on 4..12
         n = 0
         do i = 1, Ndim
            n = n + 1
            call Predefined_Int_U_MZ(Op_V(n,1), Op_V(n,2), perm(i), DTAU, U_HUB)
            if (i == 4) then
               n = n + 1
               do nf = 1, N_FL
                  call make_op(Op_V(n,nf), [(s, s = 1, 9)], O9, cmplx(0.2d0 * (3 - 2 * nf), 0.d0, dp), 2)
               enddo
            elseif (i == 8) then
               n = n + 1
               do nf = 1, N_FL
                  call Predefined_Int_V_SUN(Op_V(n,nf), 2, 7, N_SUN, DTAU, V_BOND)
               enddo
            elseif (i == Ndim) then
               n = n + 1
               do nf = 1, N_FL
                  call make_op(Op_V(n,nf), [(s, s = 4, 12)], O9, cmplx(0.2d0, 0.d0, dp), 2)
               enddo
            endif
         enddo
         if (n /= M_ops) error stop 'setup: bigop vertex count'
      case default
         do s = 1, Ndim
            s1 = mod(s, Ndim) + 1
            s2 = mod(s + 1, Ndim) + 1
            n  = 2 * s
            call Predefined_Int_U_MZ(Op_V(n-1,1), Op_V(n-1,2), perm(s), DTAU, U_HUB)
            select case (case_id)
            case (CASE_JZ)
               call Predefined_Int_Jz(Op_V(n,1), Op_V(n,2), s, s1, DTAU, 1.d0)
            case (CASE_TV_BOND, CASE_BONDS_SKIP, CASE_BONDS_ILLCOND)
               ! V = -1: imaginary coupling g (as the tV model with ham_V = -1)
               do nf = 1, N_FL
                  call Predefined_Int_V_SUN(Op_V(n,nf), s, s1, N_SUN, DTAU, -1.d0)
               enddo
            case (CASE_ISING1)
               do nf = 1, N_FL
                  call Predefined_Int_Ising_SUN(Op_V(n,nf), s, s1, DTAU, 2.d0)
               enddo
            case (CASE_SP_TYPE4)
               do nf = 1, N_FL
                  call make_op(Op_V(n,nf), [s, s1], Ooff, cmplx(0.5d0 * sqrt(DTAU), 0.d0, dp), 4)
               enddo
            case (CASE_ND_ZERO)
               call make_op(Op_V(n,1), [s, s1], Ond, cmplx( G_ND, 0.d0, dp), 2)
               call make_op(Op_V(n,2), [s, s1], Ond, cmplx(-G_ND, 0.d0, dp), 2)
               do nf = 1, N_FL
                  if (Op_V(n,nf)%diag .or. Op_V(n,nf)%N_non_zero /= 1) error stop 'setup: nd_zero not rank 1'
               enddo
            case (CASE_ASYM_RN)
               ! flavour 1: V_SUN (non-diagonal, r = 2); flavour 2 cycles through nd_zero on the swapped
               ! pair (r = 1), V_SUN with g = 0 (Delta = 0: no columns) and a diagonal N = 2 operator (r = 2)
               call Predefined_Int_V_SUN(Op_V(n,1), s, s1, N_SUN, DTAU, V_BOND)
               select case (mod(s, 3))
               case (0)
                  call make_op(Op_V(n,2), [s1, s], Ond, cmplx(G_ND, 0.d0, dp), 2)
                  if (Op_V(n,2)%diag .or. Op_V(n,2)%N_non_zero /= 1) error stop 'setup: asym_rn nd_zero'
               case (1)
                  call Predefined_Int_V_SUN(Op_V(n,2), s, s1, N_SUN, DTAU, 0.d0)
                  if (abs(Op_V(n,2)%g) /= 0.d0) error stop 'setup: asym_rn g /= 0'
               case default
                  call make_op(Op_V(n,2), [s, s1], Odiag2, cmplx(0.2d0, 0.d0, dp), 2)
                  if (.not. Op_V(n,2)%diag .or. Op_V(n,2)%N_non_zero /= 2) error stop 'setup: asym_rn diag'
               end select
            case (CASE_GT_BONDS)
               do nf = 1, N_FL
                  gt = [(cmplx((3 - 2 * nf) * sqrt(DTAU * V_BOND) * (0.6d0 + 0.3d0 * i), 0.d0, dp), i = 1, N_SLICES)]
                  call make_op(Op_V(n,nf), [s, s1], Ooff, gt(1), 2, gt)
                  if (.not. Op_V(n,nf)%get_g_t_alloc()) error stop 'setup: g_t not allocated'
               enddo
            case (CASE_DIAG_E0)
               call make_op(Op_V(n,1), [s, s1, s2], O3, cmplx( 0.4d0, 0.d0, dp), 2)
               call make_op(Op_V(n,2), [s, s1, s2], O3, cmplx(-0.4d0, 0.d0, dp), 2)
               do nf = 1, N_FL
                  if (.not. Op_V(n,nf)%diag .or. Op_V(n,nf)%N_non_zero /= 3) error stop 'setup: diag_e0 N_non_zero'
               enddo
            case default
               error stop 'setup_rankn_vertices: unknown case'
            end select
         enddo
      end select
   end subroutine setup_rankn_vertices

   ! =====================================================================
   ! Exact tracker in the site frame. Diagonal rank-1 vertices (vertex frame = site frame):
   ! scalar factors on row/column p. Other vertices (multi-site, non-diagonal): the N x N block
   ! e^{z O} = U e^{z E} U^dagger (Op_exp) on rows/columns P, z with g or g_t(nt).
   ! =====================================================================
   logical function diag_rank1(Op)
      type(Operator), intent(in) :: Op
      diag_rank1 = Op%diag .and. Op%N == 1
   end function diag_rank1

   ! A <- e^{dir g phi O} A e^{-dir g phi O}; diagonal rank-1: T = diag(t at p), t = exp(dir * g * phi * E(1))
   subroutine exact_wrap(trial, A, n_op, nt, dir)
      use Fields_mod, only: Fields
     Type(Fields), intent(inout), target :: trial
      complex(dp), intent(inout) :: A(:,:,:)
      integer, intent(in) :: n_op, nt, dir
      integer :: nf, p, nb
      complex(dp) :: t, phi, g_loc
      complex(dp), allocatable :: Eb(:,:)
      phi = trial%Phi(n_op, nt)
      do nf = 1, N_FL
         g_loc = Op_V(n_op,nf)%g
         if (Op_V(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
         if (diag_rank1(Op_V(n_op,nf))) then
            p = Op_V(n_op,nf)%P(1)
            t = exp(real(dir, dp) * g_loc * phi * Op_V(n_op,nf)%E(1))
            A(p,:,nf) = A(p,:,nf) * t
            A(:,p,nf) = A(:,p,nf) / t
         else
            nb = Op_V(n_op,nf)%N
            allocate(Eb(nb,nb))
            call Op_exp(real(dir, dp) * g_loc * phi, Op_V(n_op,nf), Eb)
            A(Op_V(n_op,nf)%P,:,nf) = matmul(Eb, A(Op_V(n_op,nf)%P,:,nf))
            call Op_exp(-real(dir, dp) * g_loc * phi, Op_V(n_op,nf), Eb)
            A(:,Op_V(n_op,nf)%P,nf) = matmul(A(:,Op_V(n_op,nf)%P,nf), Eb)
            deallocate(Eb)
         endif
      enddo
   end subroutine exact_wrap

   ! Accepted flip: A <- e^{g (phi_new - phi_old) O} A; diagonal rank-1: (1 + Delta e_p e_p^T) A
   ! (g = g_t(nt) if allocated)
   subroutine exact_flip(A, n_op, nt, phi_old, phi_new)
      complex(dp), intent(inout) :: A(:,:,:)
      integer, intent(in) :: n_op, nt
      complex(dp), intent(in) :: phi_old, phi_new
      integer :: nf, p, nb
      complex(dp) :: delta, g_loc
      complex(dp), allocatable :: Eb(:,:)
      do nf = 1, N_FL
         g_loc = Op_V(n_op,nf)%g
         if (Op_V(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
         if (diag_rank1(Op_V(n_op,nf))) then
            p = Op_V(n_op,nf)%P(1)
            delta = exp(g_loc * (phi_new - phi_old) * Op_V(n_op,nf)%E(1)) - 1.d0
            A(p,:,nf) = A(p,:,nf) * (1.d0 + delta)
         else
            nb = Op_V(n_op,nf)%N
            allocate(Eb(nb,nb))
            call Op_exp(g_loc * (phi_new - phi_old), Op_V(n_op,nf), Eb)
            A(Op_V(n_op,nf)%P,:,nf) = matmul(Eb, A(Op_V(n_op,nf)%P,:,nf))
            deallocate(Eb)
         endif
      enddo
   end subroutine exact_flip

   ! =====================================================================
   ! Driver
   ! =====================================================================
   ! Deterministic skip mask (cases repeat_skip, bonds_skip): vertex n at slice nt is wrapped but not proposed
   logical function skip_vertex(case_id, n, nt)
      integer, intent(in) :: case_id, n, nt
      skip_vertex = ((case_id == CASE_REPEAT_SKIP .or. case_id == CASE_BONDS_SKIP) .and. mod(n + 2 * nt, 3) == 0)
   end function skip_vertex

   ! Ill-conditioned inter-slice similarity S = I + 0.1 R (tolerance TOL_ILL)
   logical function illcond_case(case_id)
      integer, intent(in) :: case_id
      illcond_case = (case_id == CASE_MZ_ILLCOND .or. case_id == CASE_BONDS_ILLCOND)
   end function illcond_case

   subroutine run_case(case_id, scheme, N_delay, direction, max_ratio_err, max_G_err, std_drift, cross_slice)
      use Fields_mod, only: Fields
      type(Fields), target :: trial
      type(field_view_t) :: lane(1)
      integer,          intent(in)  :: case_id, scheme, N_delay
      character(len=*), intent(in)  :: direction
      real(dp),         intent(out) :: max_ratio_err, max_G_err
      real(dp),         intent(out), optional :: std_drift
      logical,          intent(in),  optional :: cross_slice   ! cross-slice variant (see the header)

      complex(dp), allocatable :: Gref(:,:,:), Gc(:,:,:), Gtmp(:,:,:), Aex(:,:,:), Gex(:,:)
      complex(dp), allocatable :: S(:,:), Sinv(:,:)
      integer,     allocatable :: rng_state(:)
      integer :: islice, nt, iv, n, nf, dir, i, j, k_seed
      complex(dp) :: hs_old, hs_new, phi_old, phi_new, R_ref, R_c, phase
      logical :: accept, toggle
      character(len=64) :: mode
      real(dp) :: drift, gmax
      logical  :: cross

      cross = .false.
      if (present(cross_slice)) cross = cross_slice
      if (direction == 'up') then
         dir = +1
      elseif (direction == 'down') then
         dir = -1
      else
         error stop 'run_case: direction must be up or down'
      endif

      ! The configuration depends on the case only (mz_illcond reuses mz's configuration;
      ! bonds_skip reuses tv_bond's; bonds_illcond uses tv_bond's seed at its own Ndim).
      if (case_id == CASE_MZ_ILLCOND) then
         call test_rng%fresh(1000 + 17 * CASE_MZ,0,0)
      elseif (case_id == CASE_BONDS_SKIP .or. case_id == CASE_BONDS_ILLCOND) then
         call test_rng%fresh(1000 + 17 * CASE_TV_BOND,0,0)
      else
         call test_rng%fresh(1000 + 17 * case_id,0,0)
      endif
      call setup_case(trial, case_id)
      lane(1)%sigma => trial
      lane(1)%updates => work_local
      lane(1)%report => test_report
      lane(1)%rng => test_rng
      lane(1)%logical_id = 0
      n_proposals = 0; n_accepted = 0; n_repeat_flush = 0; n_skipped = 0
      cond_Q_max = 0.d0; cond_S_max = 0.d0; cond_1pA_last = 0.d0

      allocate(Gref(Ndim,Ndim,N_FL), Gc(Ndim,Ndim,N_FL), Gtmp(Ndim,Ndim,N_FL), Aex(Ndim,Ndim,N_FL))
      allocate(Gex(Ndim,Ndim), S(Ndim,Ndim), Sinv(Ndim,Ndim))
      do nf = 1, N_FL
         call random_initial_G(Gref(:,:,nf), Aex(:,:,nf))
      enddo
      Gc = Gref
      call Get_seed_Len(k_seed)
      allocate(rng_state(k_seed))

      call cand_init(scheme, N_delay, cross)
      ! Eligibility as expected for this scheme (standard: no vertex is low-rank)
      n_elig_bad = 0; n_lowrank_vertices = 0; n_cap_bad = 0; max_pend_cols = 0
      do n = 1, M_ops
         if (cand_lowrank(n)) n_lowrank_vertices = n_lowrank_vertices + 1
         if (cand_lowrank(n) .neqv. expected_eligible(scheme, n)) n_elig_bad = n_elig_bad + 1
      enddo
      mode = "Intermediate"
      max_ratio_err = 0.d0; max_G_err = 0.d0; drift = 0.d0

      do islice = 1, N_SLICES
         if (dir == 1) then
            nt = islice
         else
            nt = N_SLICES + 1 - islice
         endif
         do iv = 1, M_ops
            if (dir == 1) then
               n = iv
            else
               n = M_ops + 1 - iv
            endif

            hs_old = trial%f(n,nt)
            call cand_pre_wrap(Gc, n)
            if (dir == 1) then
               do nf = 1, N_FL
                  call Op_Wrapup(Gref(:,:,nf), Op_V(n,nf), hs_old, Ndim, 1, nt)
                  call Op_Wrapup(Gc(:,:,nf),   Op_V(n,nf), hs_old, Ndim, 1, nt)
               enddo
               call exact_wrap(trial, Aex, n, nt, +1)
               call cand_hook(Gc, n, nt, hs_old, 1, +1)
            else
               do nf = 1, N_FL
                  call Op_Wrapdo(Gref(:,:,nf), Op_V(n,nf), hs_old, Ndim, 2, nt)
                  call Op_Wrapdo(Gc(:,:,nf),   Op_V(n,nf), hs_old, Ndim, 2, nt)
               enddo
               call cand_hook(Gc, n, nt, hs_old, 2, -1)
            endif

            ! ---- skipped vertex: no propose, no accept (nothing between the two wraps) ----
            if (skip_vertex(case_id, n, nt)) then
               n_skipped = n_skipped + 1
            else
            ! ---- proposal (drawn once, shared) and fixed decision ----
            hs_new = trial%flip(n,nt,test_rng)
            accept = test_rng%uniform() < ACCEPT_FRACTION
            n_proposals = n_proposals + 1
            if (accept) n_accepted = n_accepted + 1
            ! Engines may consume random numbers (Upgrade2 does); keep the proposal
            ! stream independent of the engines.
            call test_rng%export(rng_state)

            ! ---- reference: Upgrade2 Intermediate on G_ref or a copy ----
            trial%f(n,nt) = hs_old
            R_ref = cmplx(1.d0, 0.d0, dp)
            phase = cmplx(1.d0, 0.d0, dp)
            if (accept) then
               call Upgrade_one(lane, Gref, n, nt, phase, hs_new, R_ref, 1.d0, 1.d0, toggle, mode)
            else
               Gtmp = Gref
               call Upgrade_one(lane, Gtmp, n, nt, phase, hs_new, R_ref, 1.d0, 1.d0, toggle, mode)
            endif
            if (.not. toggle) error stop 'run_case: Upgrade2 Intermediate did not accept'

            ! ---- candidate ----
            trial%f(n,nt) = hs_old
            call cand_propose(trial, Gc, n, nt, hs_new, R_c)
            trial%f(n,nt) = hs_old
            if (accept) then
               call cand_accept(trial, Gc, n, nt, hs_new)
               trial%f(n,nt) = hs_old
            endif
            max_ratio_err = max(max_ratio_err, abs(R_c - R_ref) / abs(R_ref))

            ! ---- decision ----
            if (accept) then
               phi_old = trial%Phi(n,nt)
               trial%f(n,nt) = hs_new
               phi_new = trial%Phi(n,nt)
               call exact_flip(Aex, n, nt, phi_old, phi_new)
            else
               trial%f(n,nt) = hs_old
            endif
            call test_rng%restore(rng_state,0,0)
            endif   ! not skipped

            if (dir == 1) then
               do nf = 1, N_FL
                  call Op_Wrapup(Gref(:,:,nf), Op_V(n,nf), hs_old, Ndim, 2, nt)
                  call Op_Wrapup(Gc(:,:,nf),   Op_V(n,nf), hs_old, Ndim, 2, nt)
               enddo
               call cand_hook(Gc, n, nt, hs_old, 2, +1)
            else
               hs_new = trial%f(n,nt)       ! post-decision field
               do nf = 1, N_FL
                  call Op_Wrapdo(Gref(:,:,nf), Op_V(n,nf), hs_new, Ndim, 1, nt)
                  call Op_Wrapdo(Gc(:,:,nf),   Op_V(n,nf), hs_new, Ndim, 1, nt)
               enddo
               call exact_wrap(trial, Aex, n, nt, -1)
               call cand_hook(Gc, n, nt, hs_new, 1, -1)
            endif
         enddo

         ! ---- slice end: flush, compare (cross-slice variant: compare the current G, flush only at the end) ----
         gmax = maxval(abs(Gref))
         if (cand_cross .and. islice < N_SLICES) then
            do nf = 1, N_FL
               call Lowrank_current_G(work_local%pending, Gc, nf, Gtmp(:,:,nf))
            enddo
            max_G_err = max(max_G_err, maxval(abs(Gtmp - Gref)) / gmax)
         else
            call cand_flush(Gc)
#ifdef LOWRANK_UNIT_SELFTEST
            if (case_id == CASE_MZ .and. dir == 1 .and. N_delay == N_DELAY_LIST(1) .and. islice == 1) &
                 & Gc(1,1,1) = Gc(1,1,1) + 1.0d-8
#endif
            max_G_err = max(max_G_err, maxval(abs(Gc - Gref)) / gmax)
         endif
         do nf = 1, N_FL
            call exact_G(Aex(:,:,nf), Gex)
            drift = max(drift, maxval(abs(Gref(:,:,nf) - Gex)) / gmax)
            if (islice == N_SLICES) then
               Gtmp(:,:,1) = Aex(:,:,nf)
               do i = 1, Ndim
                  Gtmp(i,i,1) = Gtmp(i,i,1) + 1.d0
               enddo
               cond_1pA_last = max(cond_1pA_last, cond2(Gtmp(:,:,1)))
            endif
         enddo

         ! ---- between slices: the same dense similarity on every G (and on A) ----
         if (islice < N_SLICES) then
            do j = 1, Ndim
               do i = 1, Ndim
                  if (case_id == CASE_BONDS_ILLCOND) then
                     S(i,j) = S_SCALE_BONDS_ILL * crandn()
                  else
                     S(i,j) = S_SCALE * crandn()
                     if (.not. illcond_case(case_id)) S(i,j) = S(i,j) / sqrt(real(Ndim, dp))
                  endif
               enddo
               S(j,j) = S(j,j) + 1.d0
            enddo
            cond_S_max = max(cond_S_max, cond2(S))
            Sinv = S
            call invert(Sinv)
            ! Cross-slice: carry the pending state through G <- S G S^{-1} (reads Gc = G0 before it is transformed)
            do nf = 1, N_FL
               Gref(:,:,nf) = matmul(S, matmul(Gref(:,:,nf), Sinv))
               Gc(:,:,nf)   = matmul(S, matmul(Gc(:,:,nf),   Sinv))
               Aex(:,:,nf)  = matmul(S, matmul(Aex(:,:,nf),  Sinv))
            enddo
         endif
      enddo

      call cand_finalize()
      if (present(std_drift)) std_drift = drift
   end subroutine run_case

end module lowrank_unit_harness


! Eligibility section: Lowrank_init on hand-built vertex lists, independent of the
! candidate-dispatch table above. Delayed: a vertex is eligible iff its support
! max_f Op_V(n,f)%N <= 8, whatever its structure. Submatrix: iff Op_V(n,nf)%N_non_zero <= 1 and
! Op_V(n,nf)%diag in every flavour while SUBMATRIX_RANKN = .false., the delayed rule otherwise.
! A vertex with support > 8 (bigop: diagonal N = 9) is ineligible for both schemes, and the
! delayed scheme reports it with exactly one info line.
module lowrank_eligibility_section
  Use field_state_mod, only: field_view_t, local_update_t
   use lowrank_unit_harness, only: work_local, test_rng, test_report, dp, clear_case, info_path, SUBMATRIX_RANKN, Op_V, Ndim, N_FL, publish_model
   use Operator_mod
   use Predefined_Int
   use Lowrank_update_mod, only: Lowrank_init, Lowrank_finalize, Lowrank_active, &
        &                        Lowrank_eligible, Lowrank_pending
   implicit none

   real(dp), parameter :: ELIG_DTAU = 0.1d0, ELIG_U = 4.d0

contains

   subroutine elig_check(ok, label, n_fail)
      logical,          intent(in)    :: ok
      character(len=*), intent(in)    :: label
      integer,          intent(inout) :: n_fail
      if (ok) then
         write(6,'(A,A)') '  eligibility: ok   ', label
      else
         write(6,'(A,A)') '  eligibility: FAIL ', label
         n_fail = n_fail + 1
      endif
   end subroutine elig_check

   ! Non-diagonal rank-1 operator on sites (i,j): O = (1 1; 1 1)/2, eigenvalues 1 and 0.
   subroutine make_nondiag_rank1(Op, i, j)
      type(Operator), intent(inout) :: Op
      integer,        intent(in)    :: i, j
      call Op_make(Op, 2)
      Op%P = [i, j]
      Op%O = cmplx(0.5d0, 0.d0, dp)
      Op%g     = cmplx(sqrt(ELIG_DTAU), 0.d0, dp)
      Op%alpha = cmplx(0.d0, 0.d0, dp)
      Op%type  = 2
      call Op_set(Op)
   end subroutine make_nondiag_rank1

   ! Diagonal rank-1 operator on site i (O = 1).
   subroutine make_diag_rank1(Op, i)
      type(Operator), intent(inout) :: Op
      integer,        intent(in)    :: i
      call Op_make(Op, 1)
      Op%P(1)   = i
      Op%O(1,1) = cmplx(1.d0, 0.d0, dp)
      Op%g      = cmplx(sqrt(ELIG_DTAU), 0.d0, dp)
      Op%alpha  = cmplx(0.d0, 0.d0, dp)
      Op%type   = 2
      call Op_set(Op)
   end subroutine make_diag_rank1

   ! Diagonal operator on the sites P, O = diag(+1, -1, +1, ...): support size(P), N_non_zero = size(P).
   subroutine make_diag_n(Op, P)
      type(Operator), intent(inout) :: Op
      integer,        intent(in)    :: P(:)
      integer :: i
      call Op_make(Op, size(P))
      Op%P = P
      do i = 1, size(P)
         Op%O(i,i) = cmplx(real(1 - 2 * mod(i + 1, 2), dp), 0.d0, dp)
      enddo
      Op%g     = cmplx(sqrt(ELIG_DTAU), 0.d0, dp)
      Op%alpha = cmplx(0.d0, 0.d0, dp)
      Op%type  = 2
      call Op_set(Op)
   end subroutine make_diag_n

   ! Number of lines of the file info equal (after trimming) to want.
   integer function info_count_line(want)
      character(len=*), intent(in) :: want
      character(len=256) :: line
      integer :: u, ios
      logical :: ex
      info_count_line = 0
      inquire(file=info_path, exist=ex)
      if (.not. ex) return
      open(newunit=u, file=info_path, status='old', action='read')
      do
         read(u, '(A)', iostat=ios) line
         if (ios /= 0) exit
         if (trim(adjustl(line)) == want) info_count_line = info_count_line + 1
      enddo
      close(u)
   end function info_count_line

   ! True iff the file 'info' contains a line equal (after trimming) to want.
   logical function info_has_line(want)
      character(len=*), intent(in) :: want
      info_has_line = (info_count_line(want) > 0)
   end function info_has_line

   subroutine run_eligibility_section(n_fail)
      use Fields_mod, only: Fields
     Type(Fields), target :: trial
      integer, intent(inout) :: n_fail
      integer :: nf, u, n, c0
      logical :: info_existed, all_elig, sub_ok
      character(len=*), parameter :: big_line = 'Sequential scheme DELAYED: 1 of 4 vertices have a support '// &
           & 'larger than 8; they use the standard update (first: n=2)'
      character(len=*), parameter :: big_line_sub = 'Sequential scheme SUBMATRIX: 1 of 4 vertices have a support '// &
           & 'larger than 8; they use the standard update (first: n=2)'

      write(6,'(A)') '36-lowrank-unit: eligibility section'
      call clear_case(trial)
      Ndim = 8; N_FL = 2

      ! Vertices: 1, 2 = Mz (diagonal rank-1); 3 = V_SUN bond (non-diagonal rank 2);
      ! 4 = diagonal rank-1 in flavour 1 but non-diagonal rank-1 in flavour 2; 5 = Jz (diagonal rank 2).
      allocate(Op_V(5, N_FL))
      call Predefined_Int_U_MZ(Op_V(1,1), Op_V(1,2), 1, ELIG_DTAU, ELIG_U)
      call Predefined_Int_U_MZ(Op_V(2,1), Op_V(2,2), 2, ELIG_DTAU, ELIG_U)
      do nf = 1, N_FL
         call Predefined_Int_V_SUN(Op_V(3,nf), 3, 4, 1, ELIG_DTAU, 1.d0)
      enddo
      call make_diag_rank1(Op_V(4,1), 7)
      call make_nondiag_rank1(Op_V(4,2), 5, 6)
      call Predefined_Int_Jz(Op_V(5,1), Op_V(5,2), 7, 8, ELIG_DTAU, 1.d0)
      call publish_model()

      ! The hand-built operators must have the intended structure.
      call elig_check(Op_V(3,1)%N_non_zero == 2 .and. .not. Op_V(3,1)%diag, &
           & 'V_SUN bond: N_non_zero = 2, not diagonal', n_fail)
      call elig_check(Op_V(4,1)%N_non_zero == 1 .and. Op_V(4,1)%diag, &
           & 'hand-built diagonal rank-1: N_non_zero = 1, diagonal', n_fail)
      call elig_check(Op_V(4,2)%N_non_zero == 1 .and. .not. Op_V(4,2)%diag, &
           & 'hand-built (1 1;1 1)/2: N_non_zero = 1, not diagonal', n_fail)
      call elig_check(Op_V(5,1)%N_non_zero == 2 .and. Op_V(5,1)%diag, &
           & 'Jz bond: N_non_zero = 2, diagonal', n_fail)

      inquire(file=info_path, exist=info_existed)

      ! Delayed, mixed-case name: every vertex has support <= 8
      call Lowrank_init('Delayed', 7)
      call elig_check(Lowrank_active(), "Lowrank_init('Delayed', 7): active", n_fail)
      call elig_check(Lowrank_pending() == 0, "Lowrank_init('Delayed', 7): pending = 0", n_fail)
      call elig_check(Lowrank_eligible(1) .and. Lowrank_eligible(2), 'delayed: Mz vertices 1, 2 eligible', n_fail)
      call elig_check(Lowrank_eligible(3), 'delayed: V_SUN bond vertex 3 eligible', n_fail)
      call elig_check(Lowrank_eligible(4), 'delayed: vertex 4 (non-diagonal rank-1 in flavour 2) eligible', n_fail)
      call elig_check(Lowrank_eligible(5), 'delayed: Jz bond vertex 5 eligible', n_fail)
      call elig_check(info_has_line('Sequential scheme: DELAYED, N_delay = 7'), &
           & "info contains 'Sequential scheme: DELAYED, N_delay = 7'", n_fail)
      call Lowrank_finalize()
      call elig_check(.not. Lowrank_active(), 'Lowrank_finalize: inactive', n_fail)

      ! auto: delayed when a non-diagonal vertex is in the sequential range, submatrix otherwise
      call Lowrank_init('auto', 7)
      call elig_check(Lowrank_active() .and. info_has_line('Sequential scheme: AUTO -> DELAYED, N_delay = 7'), &
           & "auto with bond vertices 3-5: info contains 'AUTO -> DELAYED'", n_fail)
      call Lowrank_finalize()
      call Lowrank_init('auto', 7, Nt_start=1, Nt_end=2)
      call elig_check(Lowrank_active() .and. info_has_line('Sequential scheme: AUTO -> SUBMATRIX, N_delay = 7'), &
           & "auto with only the Mz vertices 1-2 in range: info contains 'AUTO -> SUBMATRIX'", n_fail)
      call Lowrank_finalize()

      ! Re-init after finalize (re-init path), submatrix with a mixed-case name
      call Lowrank_init('Submatrix', 3)
      call elig_check(Lowrank_active() .and. Lowrank_pending() == 0, &
           & "Lowrank_init('Submatrix', 3) after finalize: active, pending = 0", n_fail)
      if (SUBMATRIX_RANKN) then
         all_elig = .true.
         do n = 1, 5
            all_elig = all_elig .and. Lowrank_eligible(n)
         enddo
         call elig_check(all_elig, 'submatrix (rank-N): every vertex eligible', n_fail)
      else
         call elig_check(Lowrank_eligible(1) .and. Lowrank_eligible(2) .and. .not. Lowrank_eligible(3) &
              & .and. .not. Lowrank_eligible(4) .and. .not. Lowrank_eligible(5), &
              & 'submatrix (rank-1): only the diagonal rank-1 vertices 1, 2 eligible', n_fail)
      endif
      call elig_check(info_has_line('Sequential scheme: SUBMATRIX, N_delay = 3'), &
           & "info contains 'Sequential scheme: SUBMATRIX, N_delay = 3'", n_fail)
      call Lowrank_finalize()

      ! Standard: nothing active, nothing pending
      call Lowrank_init('standard', 32)
      call elig_check(.not. Lowrank_active(), "Lowrank_init('standard', 32): not active", n_fail)
      call elig_check(Lowrank_pending() == 0, "Lowrank_init('standard', 32): pending = 0", n_fail)
      call Lowrank_finalize()

      ! bigop: Ndim = 12; 1 = Mz, 2 = diagonal N = 9 on sites 1..9, 3 = V_SUN bond, 4 = Mz.
      ! (Its agreement with the reference is checked by the driver, case bigop.)
      call clear_case(trial)
      Ndim = 12; N_FL = 2
      allocate(Op_V(4, N_FL))
      call Predefined_Int_U_MZ(Op_V(1,1), Op_V(1,2), 1, ELIG_DTAU, ELIG_U)
      do nf = 1, N_FL
         call make_diag_n(Op_V(2,nf), [(n, n = 1, 9)])
         call Predefined_Int_V_SUN(Op_V(3,nf), 10, 11, 1, ELIG_DTAU, 1.d0)
      enddo
      call Predefined_Int_U_MZ(Op_V(4,1), Op_V(4,2), 12, ELIG_DTAU, ELIG_U)
      call publish_model()
      call elig_check(Op_V(2,1)%N == 9 .and. Op_V(2,1)%diag .and. Op_V(2,1)%N_non_zero == 9, &
           & 'bigop: diagonal, N = N_non_zero = 9', n_fail)
      c0 = info_count_line(big_line)
      call Lowrank_init('delayed', 5)
      call elig_check(Lowrank_eligible(1) .and. .not. Lowrank_eligible(2) .and. Lowrank_eligible(3) &
           & .and. Lowrank_eligible(4), 'delayed: bigop vertex 2 ineligible, vertices 1, 3, 4 eligible', n_fail)
      call elig_check(info_count_line(big_line) == c0 + 1, &
           & "info contains '"//big_line//"' exactly once", n_fail)
      call Lowrank_finalize()
      c0 = info_count_line(big_line_sub)
      call Lowrank_init('submatrix', 5)
      if (SUBMATRIX_RANKN) then
         sub_ok = Lowrank_eligible(1) .and. .not. Lowrank_eligible(2) .and. Lowrank_eligible(3) &
              & .and. Lowrank_eligible(4) .and. info_count_line(big_line_sub) == c0 + 1
      else
         sub_ok = Lowrank_eligible(1) .and. .not. Lowrank_eligible(2) .and. .not. Lowrank_eligible(3) &
              & .and. Lowrank_eligible(4)
      endif
      call elig_check(sub_ok, 'submatrix: bigop vertex 2 ineligible (rank-N: reported once in info)', n_fail)
      call Lowrank_finalize()

      ! Remove the info file if this section created it.
      if (.not. info_existed) then
         open(newunit=u, file=info_path, status='old')
         close(u, status='delete')
      endif
      call clear_case(trial)
   end subroutine run_eligibility_section

end module lowrank_eligibility_section


! Kernel-equivalence section: from a flushed state with the same RNG state, N_PROP_EQ
! proposals (case mz, mode "Final", S0_ratio = T0_proposal_ratio = 1, proposals drawn once
! beforehand) through Upgrade2 with the standard variant of the slot local_update and with the low-rank one
! (delayed and submatrix),
! each on its own G copy and its own field values. The proposals hit random
! vertices, so sites repeat within a block (rank-N submatrix: no flush, one M-form accept formula). Asserted: identical toggle sequence and
! fields, |Delta Phase| <= PHASE_TOL, the same next test_rng%uniform() value (same RNG consumption),
! and G after the final flush (and Lowrank_current_G before it) within TOL_UNIT.
module lowrank_kernel_equiv_section
  Use field_state_mod, only: field_view_t, local_update_t
   use lowrank_unit_harness, only: Upgrade_one, work_local, test_rng, test_report, dp, TOL_UNIT, N_SLICES, N_DELAY_LIST, N_NDELAY, CASE_MZ, &
        &                          M_ops, setup_case, random_initial_G, clear_case, upgrade_lr
   use Hamiltonian_main, only: Ndim, N_FL
   use upgrade_mod
   use Random_Wrap
   use Lowrank_update_mod, only: Lowrank_init, Lowrank_finalize, Lowrank_flush, &
        &                        Lowrank_pending, Lowrank_current_G
   implicit none

   integer,  parameter :: N_PROP_EQ = 200
   real(dp), parameter :: PHASE_TOL = 1.0d-12

contains

   subroutine run_kernel_equivalence(n_fail)
      use Fields_mod, only: Fields
     Type(Fields), target :: trial
      integer, intent(inout) :: n_fail

      complex(dp), allocatable :: G0(:,:,:), Ga(:,:,:), Gb(:,:,:), Aex(:,:,:), Gcur(:,:)
      complex(dp), allocatable :: f_save(:,:), f_a(:,:)
      integer,     allocatable :: rng_state(:)
      integer     :: n_eq(N_PROP_EQ), nt_eq(N_PROP_EQ)
      complex(dp) :: hs_eq(N_PROP_EQ)
      logical     :: tog_a(N_PROP_EQ), tog_b(N_PROP_EQ)
      integer     :: id, k, nf, k_seed, n_acc, n_mis, n_pend_end, isch
      character(len=10), parameter :: eq_scheme(2) = [character(len=10) :: 'delayed', 'submatrix']
      complex(dp) :: phase0, phase_a, phase_b, prev
      real(dp)    :: next_a, next_b, dphase, gerr_cur, gerr, gmax
      character(len=64) :: mode
      character(len=4)  :: flag
      logical     :: same_f

      write(6,'(A,I0,A)') '36-lowrank-unit: kernel equivalence, Upgrade2(Final): standard vs low-rank variant, case mz, ', &
           & N_PROP_EQ, ' proposals'
      write(6,'(A10,1X,A7,1X,A5,1X,A8,1X,A8,1X,A10,1X,A22,1X,A22,1X,A11,1X,A11,1X,A6,1X,A4)') 'scheme', 'N_delay', &
           & 'acc', 'tog_mis', 'fld_same', '|dPhase|', 'next ranf (Upgrade2)', 'next ranf (lowrank)', 'G_cur_err', &
           & 'G_err', 'n_pend', ''
      mode = "Final"
      call Get_seed_Len(k_seed)
      allocate(rng_state(k_seed))
      do isch = 1, size(eq_scheme)
      do id = 1, N_NDELAY
         call test_rng%fresh(1000 + 17 * CASE_MZ,0,0)
         call setup_case(trial, CASE_MZ)
         allocate(G0(Ndim,Ndim,N_FL), Ga(Ndim,Ndim,N_FL), Gb(Ndim,Ndim,N_FL), Aex(Ndim,Ndim,N_FL), Gcur(Ndim,Ndim))
         do nf = 1, N_FL
            call random_initial_G(G0(:,:,nf), Aex(:,:,nf))
         enddo
         ! Proposals, drawn once (relative to the initial configuration)
         do k = 1, N_PROP_EQ
            n_eq(k)  = min(M_ops,    1 + int(real(M_ops, dp)    * test_rng%uniform()))
            nt_eq(k) = min(N_SLICES, 1 + int(real(N_SLICES, dp) * test_rng%uniform()))
            hs_eq(k) = trial%flip(n_eq(k), nt_eq(k),test_rng)
         enddo
         phase0 = cmplx(cos(0.3d0), sin(0.3d0), dp)
         f_save = trial%f
         call test_rng%export(rng_state)

         ! ---- pass A: Upgrade2, mode Final ----
         Ga = G0
         phase_a = phase0
         do k = 1, N_PROP_EQ
            prev = cmplx(1.d0, 0.d0, dp)
            call Upgrade_one([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], Ga, n_eq(k), nt_eq(k), phase_a, hs_eq(k), prev, 1.d0, 1.d0, tog_a(k), mode)
         enddo
         next_a = test_rng%uniform()
         f_a = trial%f

         ! ---- pass B: Upgrade2 through the low-rank variant, same RNG state and fields ----
         trial%f = f_save
         call test_rng%restore(rng_state,0,0)
         call Lowrank_init(trim(eq_scheme(isch)), N_DELAY_LIST(id))
         ! Poison the old generation. The first new proposal must start
         ! with an empty state and fresh work counts in either scheme.
         work_local%pending%counts%proposals = -100
         work_local%pending%counts%accepted = -100
         work_local%pending%counts%flushes = -100
         Gb = G0
         phase_b = phase0
         do k = 1, N_PROP_EQ
            call upgrade_lr(trial, Gb, n_eq(k), nt_eq(k), phase_b, hs_eq(k), tog_b(k))
         enddo
         next_b = test_rng%uniform()
         associate (c => work_local%pending%counts)
            if (c%proposals /= N_PROP_EQ .or. c%accepted /= count(tog_b) .or. c%flushes < 0) then
               write(6,*) "FAIL stale low-rank counts after reinitialisation", c%proposals, c%accepted, c%flushes
               n_fail = n_fail + 1
            endif
         end associate
         n_pend_end = Lowrank_pending()
         gmax = maxval(abs(Ga))
         gerr_cur = 0.d0
         do nf = 1, N_FL
            call Lowrank_current_G(work_local%pending, Gb, nf, Gcur)
            gerr_cur = max(gerr_cur, maxval(abs(Gcur - Ga(:,:,nf))) / gmax)
         enddo
         call Lowrank_flush(work_local%pending, Gb)
         gerr = maxval(abs(Gb - Ga)) / gmax
         same_f = all(trial%f == f_a)
         call Lowrank_finalize()
         trial%f = f_save

         n_acc  = count(tog_a)
         n_mis  = count(tog_a .neqv. tog_b)
         dphase = abs(phase_a - phase_b)
         flag = ''
         if (n_mis /= 0 .or. .not. same_f .or. .not. (dphase <= PHASE_TOL) .or. next_a /= next_b &
              & .or. .not. (gerr <= TOL_UNIT) .or. .not. (gerr_cur <= TOL_UNIT)) then
            flag = 'FAIL'
            n_fail = n_fail + 1
         endif
         write(6,'(A10,1X,I7,1X,I5,1X,I8,1X,L8,1X,ES10.3,1X,F22.17,1X,F22.17,1X,ES11.4,1X,ES11.4,1X,I6,1X,A4)') &
              & eq_scheme(isch), N_DELAY_LIST(id), n_acc, n_mis, same_f, dphase, next_a, next_b, gerr_cur, gerr, &
              & n_pend_end, flag
         deallocate(G0, Ga, Gb, Aex, Gcur)
      enddo
      enddo
      call clear_case(trial)
   end subroutine run_kernel_equivalence

end module lowrank_kernel_equiv_section


! Automatic N_delay section:
!  * Lowrank_static_N_delay against a table of hand-computed values (both schemes; Ndim x max_pend, plus rows at
!    the rounding boundaries of the two log2 rules);
!  * auto init (N_delay = 0 / -1): value in use, the exact info lines (incl. the K_ND suffix for submatrix with
!    non-diagonal vertices), Lowrank_set_N_delay down (n0/2) and up (2 n0) with a driver run at the new value
!    (errors <= TOL_UNIT, pending rank right after an accept reaches exactly the new value);
!  * the timed automatic N_delay (N_delay = -1) without main.F90: slice calls and sweep ends are driven by hand
!    through Lowrank_tune_slice_begin / _end (round-robin candidates, decision line after sweep 3, nothing after the
!    decision, no proposals, no-ops for N_delay = 0 and a single candidate).
! The pending-state and capacity checks of Lowrank_set_N_delay terminate the program: they run as separate ctest
! entries (arguments "pending" and "capacity", PASS_REGULAR_EXPRESSION on the error message), see
! lowrank_auto_terminate below.
module lowrank_auto_section
  Use field_state_mod, only: field_view_t, local_update_t
   use lowrank_unit_harness, only: work_local, test_rng, test_report, dp, TOL_UNIT, CASE_MZ, CASE_MIXED, M_ops, setup_case, random_initial_G, &
        &                          clear_case, run_case, cand_set_nd, n_cap_bad, max_pend_cols, info_path, upgrade_lr, &
        &                          H_DELAYED => SCHEME_DELAYED, H_SUBMATRIX => SCHEME_SUBMATRIX
   use lowrank_eligibility_section, only: info_has_line, info_count_line
   use Hamiltonian_main, only: Ndim, N_FL
   use Lowrank_update_mod, only: Lowrank_init, Lowrank_finalize, Lowrank_static_N_delay, Lowrank_set_N_delay, &
        &                        Lowrank_current_N_delay, Lowrank_tune_slice_begin, Lowrank_tune_slice_end, &
        &                        Lowrank_flush, &
        &                        LR_STANDARD => SCHEME_STANDARD, LR_DELAYED => SCHEME_DELAYED, &
        &                        LR_SUBMATRIX => SCHEME_SUBMATRIX
   implicit none

   integer, parameter :: N_AUTO_NDIM = 7, N_AUTO_MAXP = 4
   integer, parameter :: AUTO_NDIM(N_AUTO_NDIM) = [16, 64, 144, 400, 1600, 3600, 8000]
   integer, parameter :: AUTO_MAXP(N_AUTO_MAXP) = [0, 4, 12, 1000]
   ! Expected static values (rule A2 / plan "Static rule", computed by hand), (Ndim, max_pend) column-major.
   ! Delayed: raw = 2**nint(log2(Ndim/32)): Ndim/32 = 0.5, 2, 4.5, 12.5, 50, 112.5, 250 -> log2 = -1, 1, 2.17,
   !   3.64, 5.64, 6.81, 7.97 -> raw = 1, 2, 4, 16, 64, 128, 256; clamp [1, 128] -> 1 2 4 16 64 128 128.
   ! Submatrix: raw = 2**floor(log2(Ndim/12)): Ndim/12 = 1.33, 5.33, 12, 33.3, 133, 300, 667 -> raw = 1, 4, 8, 32,
   !   128, 256, 512; clamp [16, 256] -> 16 16 16 32 128 256 256 (all <= Ndim).
   ! Then min(n, max_pend) and round down to a power of two, >= 1: max_pend = 0 -> 1; 4 -> min(n, 4); 12 -> min(n, 8); 1000 -> as is.
   integer, parameter :: EXP_DELAYED(N_AUTO_NDIM, N_AUTO_MAXP) = reshape([ &
        &  1,  1,  1,  1,  1,   1,   1, &      ! max_pend = 0
        &  1,  2,  4,  4,  4,   4,   4, &      ! max_pend = 4
        &  1,  2,  4,  8,  8,   8,   8, &      ! max_pend = 12
        &  1,  2,  4, 16, 64, 128, 128], [N_AUTO_NDIM, N_AUTO_MAXP])   ! max_pend = 1000
   integer, parameter :: EXP_SUBMATRIX(N_AUTO_NDIM, N_AUTO_MAXP) = reshape([ &
        &  1,  1,  1,  1,   1,   1,   1, &
        &  4,  4,  4,  4,   4,   4,   4, &
        &  8,  8,  8,  8,   8,   8,   8, &
        & 16, 16, 16, 32, 128, 256, 256], [N_AUTO_NDIM, N_AUTO_MAXP])
   ! Extra rows (scheme, Ndim, max_pend, expected):
   !  delayed   1448 / 1449: Ndim/32 = 45.25 / 45.28, log2 = 5.4998 / 5.5003 (boundary 32*2^5.5 = 1448.15) -> 32 / 64
   !  delayed   512: Ndim/32 = 16 exactly -> 16;  delayed 12 (Ndim < 23): raw 1 -> 1 (lower clamp 1, no Ndim clamp for delayed)
   !  submatrix 383 / 384: Ndim/12 = 31.9 / 32 exactly -> 16 / 32 (floor at an exact power of two)
   !  submatrix 12: raw 1 -> 16, min(max_pend 1000, Ndim 12) = 12 -> 8;  submatrix 8 (Ndim < 12): 16 -> min 8 -> 8
   !  submatrix 3600 with max_pend 100: 256 -> 100 -> 64;  standard: 0 (not a low-rank scheme)
   integer, parameter :: N_EXTRA = 10
   integer, parameter :: EXTRA_ROWS(4, N_EXTRA) = reshape([ &
        & LR_DELAYED,   1448, 1000,  32, &
        & LR_DELAYED,   1449, 1000,  64, &
        & LR_DELAYED,    512, 1000,  16, &
        & LR_DELAYED,     12, 1000,   1, &
        & LR_SUBMATRIX,  383, 1000,  16, &
        & LR_SUBMATRIX,  384, 1000,  32, &
        & LR_SUBMATRIX,   12, 1000,   8, &
        & LR_SUBMATRIX,    8, 1000,   8, &
        & LR_SUBMATRIX, 3600,  100,  64, &
        & LR_STANDARD,   400, 1000,   0], [4, N_EXTRA])

contains

   subroutine auto_check(ok, label, n_fail)
      logical,          intent(in)    :: ok
      character(len=*), intent(in)    :: label
      integer,          intent(inout) :: n_fail
      if (ok) then
         write(6,'(A,A)') '  auto: ok   ', label
      else
         write(6,'(A,A)') '  auto: FAIL ', label
         n_fail = n_fail + 1
      endif
   end subroutine auto_check

   ! The last line of the info file that starts with prefix (after adjustl), '' if none.
   function info_last_with_prefix(prefix) result(found)
      character(len=*), intent(in) :: prefix
      character(len=256) :: found, line
      integer :: u, ios
      logical :: ex
      found = ''
      inquire(file=info_path, exist=ex)
      if (.not. ex) return
      open(newunit=u, file=info_path, status='old', action='read')
      do
         read(u, '(A)', iostat=ios) line
         if (ios /= 0) exit
         line = adjustl(line)
         if (len_trim(line) >= len(prefix)) then
            if (line(1:len(prefix)) == prefix) found = line
         endif
      enddo
      close(u)
   end function info_last_with_prefix

   ! Number of lines of the file info that start with prefix (after adjustl).
   integer function info_count_prefix(prefix)
      character(len=*), intent(in) :: prefix
      character(len=256) :: line
      integer :: u, ios
      logical :: ex
      info_count_prefix = 0
      inquire(file=info_path, exist=ex)
      if (.not. ex) return
      open(newunit=u, file=info_path, status='old', action='read')
      do
         read(u, '(A)', iostat=ios) line
         if (ios /= 0) exit
         line = adjustl(line)
         if (len_trim(line) >= len(prefix)) then
            if (line(1:len(prefix)) == prefix) info_count_prefix = info_count_prefix + 1
         endif
      enddo
      close(u)
   end function info_count_prefix

   ! One "slice" of the timing tests: every vertex of the current case proposed once, then the slice-end flush.
   subroutine tune_slice(trial, G, phase)
      use Fields_mod, only: Fields
     Type(Fields), intent(inout), target :: trial
      complex(dp), intent(inout) :: G(:,:,:), phase
      integer :: n
      logical :: toggle
      complex(dp) :: proposed
      do n = 1, M_ops
         proposed = trial%flip(n, 1,test_rng)
         call upgrade_lr(trial, G, n, 1, phase, proposed, toggle)
      enddo
      call Lowrank_flush(work_local%pending, G)
   end subroutine tune_slice

   character(len=16) function itoa(i)
      integer, intent(in) :: i
      write(itoa,'(I0)') i
   end function itoa

   subroutine run_auto_section(n_fail)
      use Fields_mod, only: Fields
     Type(Fields), target :: trial
      integer, intent(inout) :: n_fail
      integer :: is, i, j, got, want, nset, idir, k, n, c_before, nd_cur
      integer :: sch_lr(2), sch_h(2)
      character(len=9) :: sname(2)
      character(len=4), parameter :: dirs(2) = [character(len=4) :: 'up', 'down']
      character(len=256) :: line
      real(dp) :: rerr, gerr
      complex(dp), allocatable :: G(:,:,:), Aex(:,:,:)
      complex(dp) :: phase
      logical :: ok
      integer :: nd_seen(3)
      ! Static n0 on case mz (Ndim = 64, max_pend = 64): delayed raw = 2**nint(log2(64/32)) = 2 (lower clamp 1);
      ! submatrix raw = 2**floor(log2(64/12)) = 4, clamp [16, 256] -> 16. Timed candidates {n0/2, n0, 2 n0}.
      integer, parameter :: N0_MZ(2) = [2, 16]
      integer :: n0, cand(3)

      sch_lr = [LR_DELAYED, LR_SUBMATRIX]
      sch_h  = [H_DELAYED, H_SUBMATRIX]
      sname  = [character(len=9) :: 'DELAYED', 'SUBMATRIX']

      write(6,'(A)') '36-lowrank-unit: auto N_delay section'
      ! ---- static rule table ----
      write(6,'(A)') '  static rule: scheme Ndim max_pend computed expected'
      do is = 1, 2
         do j = 1, N_AUTO_MAXP
            do i = 1, N_AUTO_NDIM
               got = Lowrank_static_N_delay(sch_lr(is), AUTO_NDIM(i), AUTO_MAXP(j))
               if (is == 1) then
                  want = EXP_DELAYED(i, j)
               else
                  want = EXP_SUBMATRIX(i, j)
               endif
               write(6,'(A,A9,1X,I5,1X,I5,1X,I5,1X,I5)') '  static ', sname(is), AUTO_NDIM(i), AUTO_MAXP(j), got, want
               if (got /= want) then
                  write(6,'(A)') '  auto: FAIL static rule row above'
                  n_fail = n_fail + 1
               endif
            enddo
         enddo
      enddo
      do k = 1, N_EXTRA
         got = Lowrank_static_N_delay(EXTRA_ROWS(1,k), EXTRA_ROWS(2,k), EXTRA_ROWS(3,k))
         write(6,'(A,I1,1X,I5,1X,I5,1X,I5,1X,I5)') '  static extra scheme=', EXTRA_ROWS(1,k), EXTRA_ROWS(2,k), &
              & EXTRA_ROWS(3,k), got, EXTRA_ROWS(4,k)
         if (got /= EXTRA_ROWS(4,k)) then
            write(6,'(A)') '  auto: FAIL static rule extra row above'
            n_fail = n_fail + 1
         endif
      enddo

      ! ---- auto init on case mz (Ndim = 64, 64 diagonal rank-1 vertices: max_pend = 64, n0 = N0_MZ(is)) ----
      do is = 1, 2
         n0 = N0_MZ(is)
         call setup_case(trial, CASE_MZ)
         call Lowrank_init(trim(sname(is)), 0)
         call auto_check(Lowrank_current_N_delay() == n0, trim(sname(is))//' N_delay = 0 on mz: n0 = '//trim(itoa(n0)), n_fail)
         call auto_check(info_has_line('Sequential scheme: '//trim(sname(is))// &
              & ', N_delay = auto (static n0 = '//trim(itoa(n0))//', Ndim = 64)'), 'info: '//trim(sname(is))//' auto line', n_fail)
         ! N_delay = 0: capacity n0 (no timing), so only steps down within it
         call Lowrank_set_N_delay(n0 / 2)
         call auto_check(Lowrank_current_N_delay() == n0 / 2, trim(sname(is))//' N_delay = 0: set down to n0/2', n_fail)
         call Lowrank_set_N_delay(n0)
         call auto_check(Lowrank_current_N_delay() == n0, trim(sname(is))//' N_delay = 0: set back to n0 (capacity)', &
              & n_fail)
         call Lowrank_finalize()
         ! N_delay = -1: capacity 2 n0 (largest candidate)
         call Lowrank_init(trim(sname(is)), -1)
         call auto_check(Lowrank_current_N_delay() == n0, trim(sname(is))//' N_delay = -1 on mz: n0 = '//trim(itoa(n0)), n_fail)
         call auto_check(info_has_line('Sequential scheme: '//trim(sname(is))// &
              & ', N_delay = auto+tune (static n0 = '//trim(itoa(n0))//', Ndim = 64)'), 'info: '//trim(sname(is))//' auto+tune line', &
              & n_fail)
         call Lowrank_set_N_delay(n0 / 2)
         call auto_check(Lowrank_current_N_delay() == n0 / 2, trim(sname(is))//' N_delay = -1: set down to n0/2', n_fail)
         call Lowrank_set_N_delay(2 * n0)
         call auto_check(Lowrank_current_N_delay() == 2 * n0, trim(sname(is))//' N_delay = -1: set up to 2 n0 (capacity)', &
              & n_fail)
         call Lowrank_set_N_delay(n0)
         call auto_check(Lowrank_current_N_delay() == n0, trim(sname(is))//' N_delay = -1: set back to n0', n_fail)
         call Lowrank_finalize()
      enddo

      ! ---- driver runs after Lowrank_set_N_delay (init N_delay = 0 for the step down, -1 for the step up) ----
      write(6,'(A)') '  driver after Lowrank_set_N_delay: scheme init set dir max_ratio_err max_G_err pmax'
      do is = 1, 2
         do k = 1, 2
            nset = merge(N0_MZ(is) / 2, 2 * N0_MZ(is), k == 1)     ! n0/2 (step down), 2 n0 (step up)
            do idir = 1, 2
               cand_set_nd = nset
               call run_case(CASE_MZ, sch_h(is), 1 - k, trim(dirs(idir)), rerr, gerr)
               cand_set_nd = 0
               ok = rerr <= TOL_UNIT .and. gerr <= TOL_UNIT .and. n_cap_bad == 0 .and. max_pend_cols == nset
               write(6,'(A,A9,1X,I3,1X,I3,1X,A4,1X,ES11.4,1X,ES11.4,1X,I4,1X,A)') '  driver ', sname(is), 1 - k, &
                    & nset, dirs(idir), rerr, gerr, max_pend_cols, merge('ok  ', 'FAIL', ok)
               if (.not. ok) n_fail = n_fail + 1
            enddo
         enddo
      enddo

      ! ---- K_ND note: submatrix with non-diagonal eligible vertices (case mixed: Ndim = 48, max_pend = 60) ----
      call setup_case(trial, CASE_MIXED)
      call Lowrank_init('submatrix', 0)
      call Lowrank_finalize()
      call auto_check(info_has_line('Sequential scheme: SUBMATRIX, N_delay = auto (static n0 = 16, Ndim = 48)'// &
           & ' (K_ND = 1: non-diagonal blocks flush immediately)'), 'info: submatrix auto line with the K_ND note', n_fail)
      call Lowrank_init('delayed', 0)
      call Lowrank_finalize()
      ! delayed on Ndim = 48: 48/32 = 1.5, 48**2 = 2304 >= 2 * 32**2 = 2048 -> raw 2, so n0 = 2 (submatrix: 16)
      call auto_check(info_has_line('Sequential scheme: DELAYED, N_delay = auto (static n0 = 2, Ndim = 48)'), &
           & 'info: delayed auto line without the K_ND note', n_fail)

      ! ---- timing state machine (case mz, N_delay = -1: candidates n0/2 n0 2 n0); sweep 1: 2 slices, sweeps 2 and 3: 3 slices ----
      call setup_case(trial, CASE_MZ)
      allocate(G(Ndim, Ndim, N_FL), Aex(Ndim, Ndim, N_FL))
      do is = 1, 2
         n0 = N0_MZ(is)
         cand = [n0 / 2, n0, 2 * n0]
         do i = 1, N_FL
            call random_initial_G(G(:,:,i), Aex(:,:,i))
         enddo
         call Lowrank_init(trim(sname(is)), -1)
         phase = cmplx(1.d0, 0.d0, dp)
         nd_seen = 0
         ok = .true.
         do k = 1, 2                                  ! sweep 1: warm-up, N_delay stays n0
            call Lowrank_tune_slice_begin()
            ok = ok .and. Lowrank_current_N_delay() == n0
            call tune_slice(trial, G, phase)
            call Lowrank_tune_slice_end(k == 2)
         enddo
         call auto_check(ok, trim(sname(is))//' timing: sweep 1 is not timed (N_delay = n0)', n_fail)
         do j = 2, 3                                  ! sweeps 2 and 3
            do k = 1, 3
               call Lowrank_tune_slice_begin()
               if (j == 2) nd_seen(k) = Lowrank_current_N_delay()
               ok = ok .and. Lowrank_current_N_delay() == cand(k)
               call tune_slice(trial, G, phase)
               call Lowrank_tune_slice_end(k == 3)    ! the last slice of sweep 3 decides
            enddo
         enddo
         call auto_check(all(nd_seen == cand) .and. ok, &
              & trim(sname(is))//' timing: round-robin candidates n0/2 n0 2 n0 in sweeps 2 and 3', n_fail)
         nd_cur = Lowrank_current_N_delay()
         line = info_last_with_prefix('Auto N_delay: candidates '//trim(itoa(cand(1)))//' '//trim(itoa(cand(2)))//' '// &
              & trim(itoa(cand(3)))//': ')
         call auto_check(any(nd_cur == cand) .and. len_trim(line) > 0 .and. &
              & index(line, ' s/proposal, chosen '//trim(itoa(nd_cur))) > 0 .and. &
              & line(len_trim(line) - len_trim(itoa(nd_cur)) + 1:len_trim(line)) == trim(itoa(nd_cur)), &
              & trim(sname(is))//' timing: decision line "'//trim(line)//'"', n_fail)
         c_before = info_count_line(trim(line))
         do j = 4, 5                                  ! after the decision: no change, no second decision
            do k = 1, 3
               call Lowrank_tune_slice_begin()
               call tune_slice(trial, G, phase)
               call Lowrank_tune_slice_end(k == 3)
            enddo
         enddo
         call auto_check(Lowrank_current_N_delay() == nd_cur .and. info_count_line(trim(line)) == c_before, &
              & trim(sname(is))//' timing: inactive after the decision', n_fail)
         call Lowrank_finalize()
      enddo
      deallocate(G, Aex)

      ! no proposals in sweeps 2-3: n0 kept, logged once
      n0 = N0_MZ(1)
      c_before = info_count_line('Auto N_delay: tuning skipped (no proposals), N_delay = '//trim(itoa(n0)))
      call Lowrank_init('delayed', -1)
      do j = 1, 3
         call Lowrank_tune_slice_begin()
         call Lowrank_tune_slice_end(.true.)
      enddo
      call auto_check(Lowrank_current_N_delay() == n0 .and. &
           & info_count_line('Auto N_delay: tuning skipped (no proposals), N_delay = '//trim(itoa(n0))) == c_before + 1, &
           & 'timing without proposals: n0 kept, "no proposals" logged once', n_fail)
      call Lowrank_finalize()

      ! N_delay = 0: the timing calls are no-ops
      c_before = info_count_prefix('Auto N_delay:')
      call Lowrank_init('delayed', 0)
      do j = 1, 4
         call Lowrank_tune_slice_begin()
         call Lowrank_tune_slice_end(.true.)
      enddo
      call auto_check(Lowrank_current_N_delay() == n0 .and. info_count_prefix('Auto N_delay:') == c_before, &
           & 'N_delay = 0: timing calls change nothing and log nothing', n_fail)
      call Lowrank_finalize()

      ! single candidate: one sequential vertex (max_pend = 1): n0 = 1, candidates {1}: no timing
      call Lowrank_init('delayed', -1, Nt_start=1, Nt_end=1)
      do j = 1, 4
         call Lowrank_tune_slice_begin()
         call Lowrank_tune_slice_end(.true.)
      enddo
      call auto_check(Lowrank_current_N_delay() == 1 .and. &
           & info_has_line('Sequential scheme: DELAYED, N_delay = auto+tune (static n0 = 1, Ndim = 64), '// &
           & 'single candidate: no timing'), 'Nt_start = Nt_end = 1: n0 = 1, "single candidate", no timing', n_fail)
      call Lowrank_finalize()
      ! empty sequential range (Nt_end < Nt_start): max_pend = 0, n0 = 1
      call Lowrank_init('submatrix', 0, Nt_start=5, Nt_end=4)
      call auto_check(Lowrank_current_N_delay() == 1 .and. &
           & info_has_line('Sequential scheme: SUBMATRIX, N_delay = auto (static n0 = 1, Ndim = 64)'), &
           & 'Nt_end < Nt_start: max_pend = 0, n0 = 1', n_fail)
      call Lowrank_finalize()
      ! default range = 1 .. size(Op_V,1): the same as passing it explicitly
      call Lowrank_init('delayed', 0, Nt_start=1, Nt_end=M_ops)
      call auto_check(Lowrank_current_N_delay() == n0, 'explicit range 1..M: the static n0', n_fail)
      call Lowrank_finalize()

      ! timing calls without Lowrank_init (Langevin, Sequential = .F.) or with the standard scheme: no-ops
      call Lowrank_tune_slice_begin()
      call Lowrank_tune_slice_end(.true.)
      call Lowrank_init('standard', 0)
      do j = 1, 4
         call Lowrank_tune_slice_begin()
         call Lowrank_tune_slice_end(.true.)
      enddo
      call Lowrank_finalize()
      call auto_check(.true., 'timing calls without Lowrank_init / with "standard": no-op', n_fail)
      call clear_case(trial)

   end subroutine run_auto_section

   ! Must terminate with Lowrank_set_N_delay's error message (ctest PASS_REGULAR_EXPRESSION): "pending" calls it
   ! with one accepted vertex pending, "capacity" asks for 3 after an N_delay = 0 init of the delayed scheme on case mz (capacity n0 = 2).
   ! Returns only if the call did not terminate (no error message: the test fails).
   subroutine lowrank_auto_terminate(mode)
      use Fields_mod, only: Fields
      use Lowrank_update_mod, only: Lowrank_propose, Lowrank_accept, Lowrank_pending
     Type(Fields), target :: trial
      character(len=*), intent(in) :: mode
      complex(dp), allocatable :: G(:,:,:), Aex(:,:,:)
      complex(dp) :: ratio, hs_new
      integer :: nf
      call setup_case(trial, CASE_MZ)
      allocate(G(Ndim, Ndim, N_FL), Aex(Ndim, Ndim, N_FL))
      do nf = 1, N_FL
         call random_initial_G(G(:,:,nf), Aex(:,:,nf))
      enddo
      call Lowrank_init('delayed', 0)
      select case (mode)
      case ('pending')
         hs_new = trial%flip(1, 1,test_rng)
         call Lowrank_propose(work_local%pending, trial, G, 1, 1, hs_new, ratio)
         call Lowrank_accept(work_local%pending, trial, G, 1, 1, hs_new)
         if (Lowrank_pending() /= 1) then
            write(6,'(A,I0)') '36-lowrank-unit pending: SETUP FAILED, pending = ', Lowrank_pending()
            return
         endif
         write(6,'(A)') '36-lowrank-unit pending: Lowrank_set_N_delay(8) with 1 accepted vertex pending (must terminate)'
         call Lowrank_set_N_delay(8)
      case ('capacity')
         write(6,'(A)') '36-lowrank-unit capacity: Lowrank_set_N_delay(3) above the N_delay = 0 capacity n0 = 2'// &
              & ' (must terminate)'
         call Lowrank_set_N_delay(3)
      case default
         write(6,'(A,A)') '36-lowrank-unit: unknown argument ', trim(mode)
         return
      end select
      write(6,'(A)') '36-lowrank-unit '//trim(mode)//': Lowrank_set_N_delay returned (NOT terminated)'
   end subroutine lowrank_auto_terminate

end module lowrank_auto_section


! Seam S3 of the slot local_update (ticket #22; ctest slot-local-update = argument "slot"): every low-rank variant
! (delayed, submatrix, auto) against the host variant standard, both through the slot. The driver is the vertex loop
! of WRAPGRUP / WRAPGRDO without MALA and S0: the Local_flush slice bracket, Local_wrap N_Type 1 / 2, the proposal
! trial%flip, a draw that skips some vertices, Upgrade2 in mode Final with explicit_g = .false.; N_SLICES slices from
! a random G0 (random_initial_G), up and down. Asserted per row: the same accept / reject sequence and fields, the
! same next test_rng%uniform() value (same random-number consumption: the replay order), |Delta Phase| <= SLOT_TOL and the
! flushed G within SLOT_TOL (relative to max |G|). Control row: the candidate does the N_Type 1 wrap of the first vertex
! of the first slice in the wrong direction; that row must differ, else the comparison would not see a wrong variant.
module lowrank_slot_section
  Use field_state_mod, only: field_view_t, local_update_t
   use lowrank_unit_harness, only: Upgrade_one, work_local, test_rng, test_report, dp, N_SLICES, M_ops, setup_case, random_initial_G, clear_case, case_name, &
        &                          CASE_MZ, CASE_MIXED, CASE_ASYM, CASE_TV_BOND, CASE_KONDO_J, CASE_SP_TYPE4, CASE_BIGOP
   use Hamiltonian_main, only: Ndim, N_FL
   use Random_Wrap
   use Lowrank_update_mod, only: Lowrank_init, Lowrank_finalize
   use accelerate_mod, only: Local_wrap, Local_flush, Local_update_pick, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END
   implicit none
   private
   public :: run_slot_section

   real(dp), parameter :: SLOT_TOL = 1.0d-10
   real(dp), parameter :: PROPOSE_PROB = 0.8d0   ! the other vertices are wrapped but not proposed
   integer,  parameter :: SLOT_CASES(7) = [CASE_MZ, CASE_MIXED, CASE_ASYM, CASE_TV_BOND, CASE_KONDO_J, &
        &                                  CASE_SP_TYPE4, CASE_BIGOP]
   character(len=9), parameter :: VARIANTS(3) = [character(len=9) :: 'delayed', 'submatrix', 'auto']
   integer,  parameter :: SLOT_NDELAY(3) = [1, 3, 1000]
   integer,  parameter :: MAX_PROP = 8192

contains

   ! The vertex loop over N_SLICES slices through the slot (the picked variant), dir = +1 (WRAPGRUP) or -1 (WRAPGRDO).
   ! control = .true.: the N_Type 1 wrap of the first vertex of the first slice goes the wrong way.
   subroutine slot_run(trial, G, phase, dir, tog, nprop, control)
      use Fields_mod, only: Fields
     Type(Fields), intent(inout), target :: trial
      complex(dp), intent(inout) :: G(:,:,:), phase
      integer,     intent(in)    :: dir
      logical,     intent(out)   :: tog(MAX_PROP)
      integer,     intent(out)   :: nprop
      logical,     intent(in)    :: control
      integer     :: it, nt, i, n, d1
      complex(dp) :: hs(1), hs_new, prev
      logical     :: acc
      character(len=64) :: mode
      mode = "Final"
      nprop = 0
      do it = 1, N_SLICES
         nt = it
         if (dir < 0) nt = N_SLICES + 1 - it
         call Local_flush([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, Ndim, N_FL, 1, LOCAL_SLICE_BEGIN)
         do i = 1, M_ops
            n = i
            if (dir < 0) n = M_ops + 1 - i
            d1 = dir
            if (control .and. it == 1 .and. i == 1) d1 = -dir
            hs(1) = trial%f(n, nt)
            if (dir > 0) then
               Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, Ndim, N_FL, 1, n, nt, hs, 1, d1, .false.)
            else
               Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, Ndim, N_FL, 1, n, nt, hs, 2, -1, .false.)
            endif
            if (test_rng%uniform() < PROPOSE_PROB) then
               hs_new = trial%flip(n, nt,test_rng)
               prev = cmplx(1.d0, 0.d0, dp)
               call Upgrade_one([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, n, nt, phase, hs_new, prev, 1.d0, 1.d0, acc, mode, .false.)
               nprop = nprop + 1
               if (nprop > MAX_PROP) error stop 'slot_run: MAX_PROP too small'
               tog(nprop) = acc
            endif
            if (dir > 0) then
               Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, Ndim, N_FL, 1, n, nt, hs, 2, +1, .false.)
            else
               hs(1) = trial%f(n, nt)      ! the field after the update
               Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, Ndim, N_FL, 1, n, nt, hs, 1, d1, .false.)
            endif
         enddo
         call Local_flush([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, Ndim, N_FL, 1, LOCAL_SLICE_END)
      enddo
   end subroutine slot_run

   subroutine run_slot_section(n_fail)
      use Fields_mod, only: Fields
     Type(Fields), target :: trial
      integer, intent(inout) :: n_fail
      complex(dp), allocatable :: G0(:,:,:), Gr(:,:,:), Gc(:,:,:), Aex(:,:,:), f_save(:,:), f_ref(:,:)
      integer,     allocatable :: rng_state(:)
      logical     :: tog_r(MAX_PROP), tog_c(MAX_PROP), ok, ctrl
      integer     :: ic, iv, id, idir, dir, nf, k_seed, np_r, np_c, nd
      complex(dp) :: phase0, phase_r, phase_c
      real(dp)    :: next_r, next_c, gerr, dphase
      character(len=4) :: flag

      write(6,'(A,ES9.2)') '36-lowrank-unit slot: slot local_update, low-rank variants vs standard, tol ', SLOT_TOL
      write(6,'(A13,1X,A9,1X,A4,1X,A7,1X,A5,1X,A5,1X,A10,1X,A10,1X,A4)') 'case', 'variant', 'dir', 'N_delay', &
           & 'prop', 'acc', 'G_err', '|dPhase|', ''
      call Get_seed_Len(k_seed)
      allocate(rng_state(k_seed))
      do ic = 1, size(SLOT_CASES)
         call test_rng%fresh(2000 + 31 * SLOT_CASES(ic),0,0)
         call setup_case(trial, SLOT_CASES(ic))
         allocate(G0(Ndim,Ndim,N_FL), Gr(Ndim,Ndim,N_FL), Gc(Ndim,Ndim,N_FL), Aex(Ndim,Ndim,N_FL))
         do nf = 1, N_FL
            call random_initial_G(G0(:,:,nf), Aex(:,:,nf))
         enddo
         phase0 = cmplx(cos(0.3d0), sin(0.3d0), dp)
         f_save = trial%f
         call test_rng%export(rng_state)
         do idir = 1, 2
            dir = 3 - 2 * idir
            ! reference: the variant standard
            trial%f = f_save
            call test_rng%restore(rng_state,0,0)
            call Local_update_pick('standard')
            Gr = G0
            phase_r = phase0
            call slot_run(trial, Gr, phase_r, dir, tog_r, np_r, .false.)
            next_r = test_rng%uniform()
            f_ref = trial%f
            do iv = 1, size(VARIANTS)
               ! id = 0: the control row (delayed only, N_delay = 3, a wrong wrap)
               do id = 0, size(SLOT_NDELAY)
                  if (id == 0 .and. iv > 1) cycle
                  ctrl = (id == 0)
                  nd = 3
                  if (id > 0) nd = SLOT_NDELAY(id)
                  trial%f = f_save
                  call test_rng%restore(rng_state,0,0)
                  call Lowrank_init(trim(VARIANTS(iv)), nd)
                  call Local_update_pick(trim(VARIANTS(iv)))
                  Gc = G0
                  phase_c = phase0
                  call slot_run(trial, Gc, phase_c, dir, tog_c, np_c, ctrl)
                  next_c = test_rng%uniform()
                  call Lowrank_finalize()
                  call Local_update_pick('standard')
                  gerr = maxval(abs(Gc - Gr)) / maxval(abs(Gr))
                  dphase = abs(phase_c - phase_r)
                  ok = np_c == np_r .and. next_c == next_r .and. gerr <= SLOT_TOL .and. dphase <= SLOT_TOL
                  if (ok) ok = all(tog_c(1:np_c) .eqv. tog_r(1:np_r)) .and. all(trial%f == f_ref)
                  flag = ''
                  if (ctrl) then
                     flag = 'CTRL'
                     if (ok) flag = 'FAIL'     ! the control row must differ
                  elseif (.not. ok) then
                     flag = 'FAIL'
                  endif
                  if (flag == 'FAIL') n_fail = n_fail + 1
                  write(6,'(A13,1X,A9,1X,A4,1X,I7,1X,I5,1X,I5,1X,ES10.3,1X,ES10.3,1X,A4)') case_name(SLOT_CASES(ic)), &
                       & VARIANTS(iv), merge('up  ', 'down', dir > 0), nd, np_c, count(tog_c(1:np_c)), gerr, dphase, flag
               enddo
            enddo
         enddo
         trial%f = f_save
         deallocate(G0, Gr, Gc, Aex)
         call clear_case(trial)
      enddo
   end subroutine run_slot_section

end module lowrank_slot_section


! A walker group in the slot operations of delayed and submatrix (issue #503; ctest slot-local-update = argument "slot").
! The slot gets a group of 1 or of 4 walkers. The reference takes every walker alone through the kernels (Lowrank_flush,
! Op_Wrapup / Op_Wrapdo, Lowrank_wrap_hook, Lowrank_propose, Lowrank_accept) without a low-rank slot operation; a vertex that
! is not eligible takes the standard host operations. After every slice G, and at the end the fields, the random numbers and
! the counts of accepted moves and flushes are compared bit for bit. N_delay = 3 flushes at the capacity; in the middle of
! every slice an explicit LOCAL_FLUSH_NOW follows. An accept takes its walker's draw and a ratio away from zero (G stays
! well conditioned), so the walkers of a group accept at different vertices.
! N_delay = -1: three sweeps. The reference sets the N_delay of the documented schedule itself (sweep 1: n0, then the
! candidates in turn, one per slice call), so it does not use the timing. Layouts: one group of four, two groups of two
! that change after a sweep (main.F90), four groups of one that change after a slice (the loop over the walkers).
module lowrank_group_section
   use iso_fortran_env, only: int64
   use field_state_mod, only: field_view_t, local_update_t
   use lowrank_unit_harness, only: test_rng, dp, N_SLICES, M_ops, setup_case, random_initial_G, clear_case, case_name, &
        &                          CASE_MZ, CASE_MIXED, CASE_CONTINUOUS, CASE_KONDO_J, CASE_BIGOP
   use lowrank_auto_section, only: info_count_prefix
   use Fields_mod, only: Fields
   use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Op_V
   use Operator_mod, only: Op_Wrapup, Op_Wrapdo
   use upgrade_mod, only: Upgrade_ratio_host, Upgrade_accept_host
   use Random_Wrap, only: legacy_rng_t
   use Lowrank_update_mod, only: Lowrank_init, Lowrank_finalize, Lowrank_eligible, Lowrank_propose, Lowrank_accept, &
        &                        Lowrank_wrap_hook, Lowrank_flush, Lowrank_set_N_delay, Lowrank_current_N_delay
   use accelerate_mod, only: Local_wrap, Local_ratio, Local_accept, Local_flush, Local_update_pick, LOCAL_FLUSH_NOW, &
        &                    LOCAL_SLICE_ENTER, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_SWEEP_END
   implicit none
   private
   public :: run_group_section

   integer, parameter :: NW = 4
   ! Allocated together in run_group_section (checked nvfortran builds, KNOWN_ISSUES T343-4)
   type(Fields),         allocatable, target :: sig(:)
   type(local_update_t), allocatable, target :: work(:)
   type(legacy_rng_t),   allocatable, target :: rng(:)
   complex(dp), allocatable     :: G(:,:,:,:)

contains

   ! Slice call s of a sweep = up 1 .. N_SLICES, down N_SLICES .. 1
   subroutine slice_of(s, nt, dir, point)
      integer, intent(in)  :: s
      integer, intent(out) :: nt, dir, point
      integer :: k
      k = mod(s - 1, 2 * N_SLICES) + 1
      dir = merge(1, -1, k <= N_SLICES)
      nt  = merge(k, 2 * N_SLICES + 1 - k, dir > 0)
      point = merge(LOCAL_SWEEP_END, LOCAL_SLICE_END, k == 2 * N_SLICES)
   end subroutine slice_of

   subroutine start(trial, G0)
      type(Fields), intent(in) :: trial
      complex(dp),  intent(in) :: G0(:,:,:,:)
      integer :: w, n, nt
      G = G0
      do w = 1, NW
         sig(w)  = trial
         work(w) = local_update_t()
         call rng(w)%fresh(9000 + 17 * w, 0, w)
         do nt = 1, N_SLICES
            do n = 1, M_ops
               sig(w)%f(n,nt) = sig(w)%flip(n, nt, rng(w))
            enddo
         enddo
      enddo
   end subroutine start

   ! One slice of walkers a .. b in one call per slot operation
   subroutine slice_group(a, b, s)
      integer, intent(in) :: a, b, s
      type(field_view_t) :: lanes(b-a+1)
      complex(dp) :: hs(b-a+1), hs_new(b-a+1), prev(b-a+1), ratio(b-a+1)
      logical     :: acc(b-a+1)
      integer     :: i, n, nt, dir, point, w, m
      m = b - a + 1
      do w = 1, m
         lanes(w) = field_view_t(sig(a+w-1), rng(a+w-1), a+w-1, updates=work(a+w-1))
      enddo
      prev = cmplx(1.d0, 0.d0, dp)
      call slice_of(s, nt, dir, point)
      call Local_flush(lanes, G(:,:,:,a:b), Ndim, N_FL, m, LOCAL_SLICE_ENTER)
      call Local_flush(lanes, G(:,:,:,a:b), Ndim, N_FL, m, LOCAL_SLICE_BEGIN)
      do i = 1, M_ops
         n = merge(i, M_ops + 1 - i, dir > 0)
         do w = 1, m
            hs(w) = lanes(w)%sigma%f(n,nt)
         enddo
         call Local_wrap(lanes, G(:,:,:,a:b), Ndim, N_FL, m, n, nt, hs, merge(1, 2, dir > 0), dir, .false.)
         do w = 1, m
            hs_new(w) = lanes(w)%sigma%flip(n, nt, lanes(w)%rng)
         enddo
         call Local_ratio(lanes, G(:,:,:,a:b), Ndim, N_FL, m, n, nt, hs_new, prev, ratio, .false.)
         do w = 1, m
            acc(w) = take(ratio(w), lanes(w)%rng)
         enddo
         call Local_accept(lanes, G(:,:,:,a:b), Ndim, N_FL, m, n, nt, hs_new, acc, .false.)
         if (dir < 0) then
            do w = 1, m
               hs(w) = lanes(w)%sigma%f(n,nt)
            enddo
         endif
         call Local_wrap(lanes, G(:,:,:,a:b), Ndim, N_FL, m, n, nt, hs, merge(2, 1, dir > 0), dir, .false.)
         if (i == M_ops / 2) call Local_flush(lanes, G(:,:,:,a:b), Ndim, N_FL, m, LOCAL_FLUSH_NOW)
      enddo
      call Local_flush(lanes, G(:,:,:,a:b), Ndim, N_FL, m, point)
   end subroutine slice_group

   logical function take(ratio, stream)
      complex(dp), intent(in) :: ratio
      type(legacy_rng_t), intent(inout) :: stream
      real(dp) :: x
      x = stream%uniform()
      take = x < 0.6d0 .and. abs(ratio) > 0.3d0
   end function take

   ! The same slice of walker w alone, from the kernels
   subroutine slice_alone(w, s)
      integer, intent(in) :: w, s
      type(field_view_t) :: lane(1)
      complex(dp) :: hs, hs_new(1), one(1), ratio(1)
      logical     :: acc(1), lr
      integer     :: i, n, nt, dir, point
      lane(1) = field_view_t(sig(w), rng(w), w, updates=work(w))
      one = cmplx(1.d0, 0.d0, dp)
      call slice_of(s, nt, dir, point)
      do i = 1, M_ops
         n = merge(i, M_ops + 1 - i, dir > 0)
         lr = Lowrank_eligible(n)
         hs = sig(w)%f(n,nt)
         if (.not. lr) call Lowrank_flush(work(w)%pending, G(:,:,:,w))
         call wrap_alone(w, n, nt, hs, merge(1, 2, dir > 0), dir, lr)
         hs_new(1) = sig(w)%flip(n, nt, rng(w))
         if (lr) then
            call Lowrank_propose(work(w)%pending, sig(w), G(:,:,:,w), n, nt, hs_new(1), ratio(1))
         else
            call Upgrade_ratio_host(lane, G(:,:,:,w:w), Ndim, N_FL, 1, n, nt, hs_new, one, ratio, .false.)
         endif
         acc(1) = take(ratio(1), rng(w))
         if (.not. lr) then
            call Upgrade_accept_host(lane, G(:,:,:,w:w), Ndim, N_FL, 1, n, nt, hs_new, acc, .false.)
         elseif (acc(1)) then
            call Lowrank_accept(work(w)%pending, sig(w), G(:,:,:,w), n, nt, hs_new(1))
         endif
         if (dir < 0) hs = sig(w)%f(n,nt)
         call wrap_alone(w, n, nt, hs, merge(2, 1, dir > 0), dir, lr)
         if (i == M_ops / 2) call Lowrank_flush(work(w)%pending, G(:,:,:,w))
      enddo
      call Lowrank_flush(work(w)%pending, G(:,:,:,w))
   end subroutine slice_alone

   subroutine wrap_alone(w, n, nt, hs, kind_w, dir, lr)
      integer,     intent(in) :: w, n, nt, kind_w, dir
      complex(dp), intent(in) :: hs
      logical,     intent(in) :: lr
      integer :: nf, nf_eff
      do nf_eff = 1, N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         if (dir > 0) then
            call Op_Wrapup(G(:,:,nf,w), Op_V(n,nf), hs, Ndim, kind_w, nt)
         else
            call Op_Wrapdo(G(:,:,nf,w), Op_V(n,nf), hs, Ndim, kind_w, nt)
         endif
      enddo
      if (lr) call Lowrank_wrap_hook(work(w)%pending, n, nt, hs, kind_w, dir, G(:,:,:,w))
   end subroutine wrap_alone

   subroutine run_group_section(n_fail)
      integer, intent(inout) :: n_fail
      integer, parameter :: CASES(5) = [CASE_MZ, CASE_MIXED, CASE_CONTINUOUS, CASE_KONDO_J, CASE_BIGOP]
      integer, parameter :: NDELAY(4) = [1, 3, 1000, -1], WIDTH(3) = [1, 4, 2]
      character(len=9), parameter :: VARIANTS(2) = [character(len=9) :: 'delayed', 'submatrix']
      integer, parameter :: N0_MZ(2) = [2, 16]     ! static n0 of case mz, see run_auto_section
      type(Fields), target :: trial
      complex(dp), allocatable :: G0(:,:,:,:), Gref(:,:,:,:,:), Aex(:,:), fref(:,:,:)
      real(dp) :: next_ref(NW), next
      integer  :: ic, iv, id, il, s, w, first, gw, ns, nd, nf, c0, cand(3)
      integer(int64) :: acc_ref(NW), flush_ref(NW)
      logical  :: ok, tune
      character(len=4) :: flag

      allocate(sig(NW), work(NW), rng(NW))
      write(6,'(A)') '36-lowrank-unit slot: walker groups against every walker alone, bit for bit'
      write(6,'(A13,1X,A9,1X,A7,1X,A5,1X,A8,1X,A8,1X,A4)') 'case', 'variant', 'N_delay', 'width', 'accepted', 'flushes', ''
      do ic = 1, size(CASES)
         call test_rng%fresh(7000 + CASES(ic), 0, 0)
         call setup_case(trial, CASES(ic))
         allocate(G0(Ndim,Ndim,N_FL,NW), Aex(Ndim,Ndim))
         do w = 1, NW
            do nf = 1, N_FL
               call random_initial_G(G0(:,:,nf,w), Aex)
            enddo
         enddo
         do iv = 1, size(VARIANTS)
            cand = [N0_MZ(iv) / 2, N0_MZ(iv), 2 * N0_MZ(iv)]
            do id = 1, size(NDELAY)
               tune = NDELAY(id) == -1
               if (tune .and. CASES(ic) /= CASE_MZ) cycle
               ns = 2 * N_SLICES * merge(3, 1, tune)
               if (allocated(Gref)) deallocate(Gref)
               allocate(Gref(Ndim,Ndim,N_FL,NW,ns))
               ! every walker alone
               call start(trial, G0)
               call Lowrank_init(trim(VARIANTS(iv)), NDELAY(id))
               do w = 1, NW
                  do s = 1, ns
                     if (tune) then
                        nd = N0_MZ(iv)
                        if (s > 2 * N_SLICES) nd = cand(mod(s - 1, 3) + 1)   ! 6 slice calls per sweep
                        call Lowrank_set_N_delay(nd)
                     endif
                     call slice_alone(w, s)
                     Gref(:,:,:,w,s) = G(:,:,:,w)
                  enddo
                  next_ref(w)  = rng(w)%uniform()
                  acc_ref(w)   = work(w)%pending%counts%accepted
                  flush_ref(w) = work(w)%pending%counts%flushes
               enddo
               call Lowrank_finalize()
               if (allocated(fref)) deallocate(fref)
               allocate(fref(M_ops,N_SLICES,NW))
               do w = 1, NW
                  fref(:,:,w) = sig(w)%f
               enddo
               ok = all(abs(Gref) < 1.d6) .and. all(acc_ref > 0) .and. any(fref(:,:,1) /= fref(:,:,2))
               call report(ok, 0)
               ! in groups
               do il = 1, size(WIDTH)
                  gw = WIDTH(il)
                  call start(trial, G0)
                  c0 = info_count_prefix('Auto N_delay: candidates')
                  call Lowrank_init(trim(VARIANTS(iv)), NDELAY(id))
                  call Local_update_pick(trim(VARIANTS(iv)))
                  ok = .true.
                  if (gw == 1) then
                     do s = 1, ns
                        do w = 1, NW
                           call slice_group(w, w, s)
                           ok = ok .and. all(G(:,:,:,w) == Gref(:,:,:,w,s))
                        enddo
                     enddo
                  else
                     do nf = 0, ns - 1, 2 * N_SLICES                  ! a sweep of every group in turn
                        do first = 1, NW, gw
                           do s = nf + 1, nf + 2 * N_SLICES
                              call slice_group(first, first + gw - 1, s)
                              ok = ok .and. all(G(:,:,:,first:first+gw-1) == Gref(:,:,:,first:first+gw-1,s))
                           enddo
                        enddo
                     enddo
                  endif
                  do w = 1, NW
                     next = rng(w)%uniform()
                     ok = ok .and. all(sig(w)%f == fref(:,:,w)) .and. next == next_ref(w) .and. &
                          & work(w)%pending%counts%accepted == acc_ref(w) .and. work(w)%pending%counts%flushes == flush_ref(w)
                  enddo
                  if (tune) then     ! every group decided once, from proposals of every candidate
                     ok = ok .and. info_count_prefix('Auto N_delay: candidates') == c0 + NW / gw
                     do first = 1, NW, gw
                        ok = ok .and. any(cand == Lowrank_current_N_delay(first))
                     enddo
                  endif
                  call Lowrank_finalize()
                  call Local_update_pick('standard')
                  call report(ok, gw)
               enddo
            enddo
         enddo
         deallocate(G0, Aex)
         call clear_case(trial)
      enddo
      deallocate(sig, work, rng)

   contains
      subroutine report(good, width)      ! width 0: the reference itself
         logical, intent(in) :: good
         integer, intent(in) :: width
         flag = ''
         if (.not. good) then
            flag = 'FAIL'
            n_fail = n_fail + 1
         endif
         write(6,'(A13,1X,A9,1X,I7,1X,I5,1X,I8,1X,I8,1X,A4)') case_name(CASES(ic)), VARIANTS(iv), NDELAY(id), width, &
              & sum(acc_ref), sum(flush_ref), flag
      end subroutine report
   end subroutine run_group_section

end module lowrank_group_section


program lowrank_unit
  Use field_state_mod, only: field_view_t, local_update_t
   use lowrank_unit_harness
   use lowrank_eligibility_section, only: run_eligibility_section
   use lowrank_kernel_equiv_section, only: run_kernel_equivalence
   use lowrank_auto_section, only: run_auto_section, lowrank_auto_terminate
   use lowrank_slot_section, only: run_slot_section
   use lowrank_group_section, only: run_group_section
   use Lowrank_update_mod, only: Lowrank_declare_settings
   use accelerate_mod, only: Local_update_pick
#ifdef MPI
   use mpi
   use Hamiltonian_main, only: Set_Group_Comm
#endif
   implicit none
   integer :: ic, is, id, idir, n_fail, ics, is_first
   character(len=10) :: row_scheme
   real(dp) :: rerr, gerr, drift, max_drift, tol, drift_rel
   character(len=4), parameter :: dirs(2) = [character(len=4) :: 'up', 'down']
   character(len=4) :: flag
   logical :: info_existed
   integer :: u_info
   character(len=32) :: arg1
#ifdef MPI
   integer :: ierr
#endif

#ifdef MPI
   ! Lowrank_init queries the communicators: a single rank, group 0
   call MPI_Init(ierr)
   call Set_Group_Comm(MPI_COMM_WORLD)
#endif
   call test_rng%fresh(4711,0,0)
   call Fields_init(1.d0)
   ! The host variants of the slot local_update (no Setup_accel here); Upgrade2 runs the variant standard
   call Lowrank_declare_settings()
   call Local_update_pick('standard')
   n_fail = 0
   ! Lowrank_init (delayed candidate, eligibility section) appends to the file info_path.
   inquire(file=info_path, exist=info_existed)
   max_drift = 0.d0

   ! Argument "pending" / "capacity" (ctest 36-lowrank-unit-pending / -capacity, PASS_REGULAR_EXPRESSION on the
   ! error message): only the Lowrank_set_N_delay call that must terminate. If it returns, no message: the test fails.
   arg1 = ''
   if (command_argument_count() >= 1) call get_command_argument(1, arg1)
   if (trim(arg1) == 'slot') then
      ! Argument "slot" (ctest slot-local-update): only the S3 section of the slot local_update
      call run_slot_section(n_fail)
      call run_group_section(n_fail)
      if (n_fail > 0) then
         write(6,'(A,I0,A)') '36-lowrank-unit slot: ', n_fail, ' row(s) FAILED'
         error stop 1
      endif
      write(6,'(A)') '36-lowrank-unit slot: all rows passed'
#ifdef MPI
      call MPI_Finalize(ierr)
#endif
      stop
   endif
   if (len_trim(arg1) > 0) then
      call lowrank_auto_terminate(trim(arg1))
#ifdef MPI
      call MPI_Finalize(ierr)
#endif
      stop
   endif

   write(6,'(A,ES9.2,A,ES9.2,A)') '36-lowrank-unit: TOL_UNIT = ', TOL_UNIT, ', TOL_ILL = ', TOL_ILL, &
        & ' (mz_illcond, bonds_illcond; the bound on the drift of the standard path is not asserted there)'
   write(6,'(A,L1)') '  SUBMATRIX_RANKN = ', SUBMATRIX_RANKN
   write(6,'(A)') '  std_drift/ce = std_drift / (cond(1+A) * epsilon(1d0)); asserted <= 10 for every case'
   write(6,'(A)') '  rflush = flushes inside Lowrank_propose (site already pending); asserted > 0 iff submatrix,'// &
        & ' case repeat, repeat_skip or rep_mixed, N_delay > 1 (only while SUBMATRIX_RANKN = .false.;'// &
        & ' repeat/repeat_skip with N_delay = 2 not asserted)'
   write(6,'(A)') '  skip = vertices wrapped but not proposed; asserted > 0 iff case repeat_skip or bonds_skip'
   write(6,'(A)') '  lrv = vertices updated by the low-rank kernel; Lowrank_eligible asserted per vertex (flag ELG)'
   write(6,'(A)') '  pmax = largest pending rank right after an accept; asserted <= max(N_delay, r) per accept (flag CAP)'
   write(6,'(A13,1X,A10,1X,A4,1X,A7,1X,A13,1X,A13,1X,A13,1X,A10,1X,A12,1X,A7,1X,A6,1X,A6,1X,A6,1X,A5,1X,A4,1X,A4,1X,A4)') &
        & 'case', 'scheme', 'dir', 'N_delay', 'max_ratio_err', 'max_G_err', 'std_drift', &
        & 'cond(1+A)', 'std_drift/ce', 'acc', 'condQ', 'condS', 'rflush', 'skip', 'lrv', 'pmax', ''
   ! ics = 0: the main table (the cross-slice variant of the research version is not part of this code)
   do ics = 0, 0
   if (ics == 1) write(6,'(A)') '36-lowrank-unit: cross-slice variant (pending state carried through the '// &
        & 'inter-slice similarity by Lowrank_carry_similarity; flushed only at the last slice end)'
   is_first = 1
   if (ics == 1) is_first = SCHEME_DELAYED
   do ic = 1, N_CASES
      do idir = 1, 2
         do is = is_first, N_SCHEMES
            do id = 1, N_NDELAY
               call run_case(ic, is, N_DELAY_LIST(id), trim(dirs(idir)), rerr, gerr, drift, cross_slice=(ics == 1))
               row_scheme = scheme_name(is)
               if (ics == 1) row_scheme = scheme_name_cs(is)
               flag = ''
               tol = TOL_UNIT
               if (illcond_case(ic)) tol = TOL_ILL
               if (rerr > tol .or. gerr > tol .or. .not. (rerr == rerr .and. gerr == gerr)) then
                  flag = 'FAIL'
                  n_fail = n_fail + 1
               endif
               ! The low-rank errors above are measured against the standard path, not against the exact
               ! inverse, so the standard path's own drift enters only as a sanity bound. For the cases with
               ! cond(1+A) <~ 1e6 it must stay below TOL_UNIT/2; for the harder cases (nd_zero ~5e7,
               ! rep_mixed ~7e7) the exact inverse itself carries an error ~ cond*eps (1.1e-8 at 5e7), so the
               ! bound is relaxed to 0.1 * cond * eps. Measured drift/(cond*eps) is <= 0.34 for all cases
               ! (ifx -fp-model=fast=2 gives 1.7e-10 at nd_zero, ratio 0.015); the hard bound
               ! drift <= 10 * cond * eps is asserted below (flag COND). Not asserted for the ill-conditioned
               ! cases (cond ~1e8: the double-precision reference is unreliable there).
               if (.not. illcond_case(ic)) then
                  if (drift > max(0.5d0 * TOL_UNIT, 0.1d0 * cond_1pA_last * epsilon(1.d0)) .or. drift /= drift) then
                     flag = 'DRFT'
                     n_fail = n_fail + 1
                  endif
                  max_drift = max(max_drift, drift)
               endif
               ! Sanity: the standard path must sit at the double-precision floor,
               ! drift <= 10 * cond(1+A) * eps (cond at the last slice = the largest one).
               drift_rel = drift / (cond_1pA_last * epsilon(1.d0))
               if (drift_rel > 10.d0 .or. drift_rel /= drift_rel) then
                  flag = 'COND'
                  n_fail = n_fail + 1
               endif
               ! Repeated-site flush (project-1 submatrix only): only submatrix flushes in Lowrank_propose,
               ! and only when a site recurs within a block: cases repeat, repeat_skip (random order of the
               ! doubled site list; with N_delay = 2 no site of this configuration recurs within a block of
               ! two accepts, so N_delay = 2 is not asserted there) and rep_mixed (the last Mz vertex of a
               ! group and the first of the next share the site, so N_delay >= 2 suffices); N_delay = 1
               ! never leaves a block open. Not asserted for the rank-N submatrix (SUBMATRIX_RANKN = .true.).
               if (.not. SUBMATRIX_RANKN .and. .not. (is == SCHEME_SUBMATRIX .and. N_DELAY_LIST(id) == 2 .and. &
                    & (ic == CASE_REPEAT .or. ic == CASE_REPEAT_SKIP))) then
                  if ((n_repeat_flush > 0) .neqv. (is == SCHEME_SUBMATRIX .and. N_DELAY_LIST(id) > 1 .and. &
                       & (ic == CASE_REPEAT .or. ic == CASE_REPEAT_SKIP .or. ic == CASE_REP_MIXED))) then
                     flag = 'RFL'
                     n_fail = n_fail + 1
                  endif
               endif
               ! The skip mask must act exactly in cases repeat_skip, bonds_skip
               if ((n_skipped > 0) .neqv. (ic == CASE_REPEAT_SKIP .or. ic == CASE_BONDS_SKIP)) then
                  flag = 'SKP'
                  n_fail = n_fail + 1
               endif
               ! Lowrank_eligible must match the expected eligibility rule at every vertex
               if (n_elig_bad /= 0) then
                  flag = 'ELG'
                  n_fail = n_fail + 1
               endif
               ! Capacity rule: pending rank after every accept <= max(N_delay, r of that vertex)
               if (n_cap_bad /= 0) then
                  flag = 'CAP'
                  n_fail = n_fail + 1
               endif
               write(6,'(A13,1X,A10,1X,A4,1X,I7,1X,ES13.4,1X,ES13.4,1X,ES13.4,1X,ES10.2,1X,ES12.2,1X,F7.3,1X,F6.2,1X,F6.2,1X,I6,1X,I5,1X,I4,1X,I4,1X,A4)') &
                    & case_name(ic), row_scheme, dirs(idir), N_DELAY_LIST(id), rerr, gerr, drift, &
                    & cond_1pA_last, drift_rel, real(n_accepted, dp) / real(n_proposals, dp), cond_Q_max, cond_S_max, &
                    & n_repeat_flush, n_skipped, n_lowrank_vertices, max_pend_cols, flag
            enddo
         enddo
      enddo
   enddo
   enddo   ! ics
   write(6,'(A,ES10.3)') 'max std_drift_vs_exact (well-conditioned cases) = ', max_drift
   call run_eligibility_section(n_fail)
   call run_kernel_equivalence(n_fail)
   call run_auto_section(n_fail)
   if (.not. info_existed) then
      inquire(file=info_path, exist=info_existed)
      if (info_existed) then
         open(newunit=u_info, file=info_path, status='old')
         close(u_info, status='delete')
      endif
   endif
   if (n_fail > 0) then
      write(6,'(A,I0,A)') '36-lowrank-unit: ', n_fail, ' row(s) FAILED'
#ifdef MPI
      call MPI_Finalize(ierr)
#endif
      stop 1
   endif
   write(6,'(A)') '36-lowrank-unit: all rows passed'
#ifdef MPI
   call MPI_Finalize(ierr)
#endif
end program lowrank_unit
