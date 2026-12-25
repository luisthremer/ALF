! upgrade2-dense (issue #98): the local update Upgrade2 through the slot local_update (variants standard, delayed,
! submatrix) against a dense recomputation that uses no ALF routine (own Taylor expm, own Gauss-Jordan determinant and
! inverse, no LAPACK).
!
! Model: Ndim = 6 orbitals, N_FL = 2, N_SUN = 2, 10 vertices on one slice: 6 diagonal rank-1 site vertices (field type 2,
! complex g, alpha /= 0: non-trivial phase, Gama ratio, exp(g alpha dphi) factor), 3 non-diagonal rank-2 bonds (type 1),
! one rank-3 Hermitian complex vertex (type 2). Flavour 2 has other couplings than flavour 1.
! Start: a random X per flavour, G = (1 + X)^-1. Dense picture of one vertex with old field phi and new phi'
! (V = exp(g phi O) on the full space, D = exp(g (phi' - phi) O)):
!   up   (wrap type 1, Upgrade2, wrap type 2): ratio_fl = det(1 + X D) / det(1 + X),  X <- V' X V^-1
!   down (wrap type 2, Upgrade2, wrap type 1): ratio_fl = det(1 + D X) / det(1 + X),  X <- V^-1 X V'
!   W(C')/W(C) = [prod_fl ratio_fl exp(g_fl alpha_fl (phi' - phi))]^N_SUN Gama(phi') / Gama(phi);  rejected: phi' = phi.
! Checks per variant, direction and mode, over the 10 vertices of the slice:
!   Intermediate: the returned ratio against the dense ratio (relative 1e-10), every move accepted;
!   Both modes: compare every state word against one direct intrinsic draw after the gate.
!   Final: the decision input. The reference draw r uses a copy of the pre-decision state, and
!     S0_ratio = r / w (1 +- 1e-8), w = |Re(Phase R) / Re(Phase)| from the dense R: the code must accept (+) / reject
!     (-) as planned (alternating); after an accept the phase must be Phase R / |R| (1e-10);
!   after the slice (Local_flush SLICE_END): G against (1 + X)^-1 (1e-10 relative to max |G|) and the fields.
! usage: upgrade2-dense [planted]
!   planted: a test-only variant of the slot (the standard operations, ratio times 1 + 1e-6) replaces the three; the
!   program succeeds only if both the ratio check and the decision check catch it (negative control).
module upgrade2_dense_planted
  Use field_state_mod, only: field_view_t, local_update_t
   use upgrade_mod, only: Upgrade_ratio_host
   implicit none
   private
   public :: planted_ratio
contains
   !> @brief The ratio of the variant standard with a planted relative error of 1e-6.
   subroutine planted_ratio(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
     Use field_state_mod, only: field_view_t, local_update_t
     Type(field_view_t), intent(in) :: lanes(:)
      integer, intent(in) :: n, nfl, nw, n_op, nt
      complex(kind=kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
      complex(kind=kind(0.d0)), intent(in) :: hs_new(nw), prev(nw)
      complex(kind=kind(0.d0)), intent(out) :: ratio(nw)
      logical, intent(in) :: explicit_g
      call Upgrade_ratio_host(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
      ratio = ratio * (1.d0 + 1.d-6)
   end subroutine planted_ratio
end module upgrade2_dense_planted

program upgrade2_dense
  Use field_state_mod, only: field_view_t, local_update_t
  Use Fields_mod, only: Fields
#ifdef MPI
   use mpi
   use Hamiltonian_main, only: Set_Group_Comm
#endif
   use Hamiltonian_main, only: Set_model_for_testing, Setup_flavor_map, Clear_Ham_state, Op_V, N_FL, N_SUN
   use Operator_mod, only: Operator, Op_make, Op_set
   use Fields_mod, only: Fields_init
   use upgrade_mod, only: Upgrade_wrap_host, Upgrade_accept_host, Upgrade_flush_host, Upgrade_force_host, &
        &                  Upgrade_store_host, Upgrade_recall_host
   use Lowrank_update_mod, only: Lowrank_declare_settings, Lowrank_init, Lowrank_finalize
   use accelerate_mod, only: Local_wrap, Local_flush, Local_update_pick, Local_update_add, LOCAL_SLICE_BEGIN, &
        &                    LOCAL_SLICE_END
   use accel_config_mod, only: ACCEL_EXPERIMENTAL
   use Random_Wrap, only: legacy_rng_t, Get_seed_Len
   Use walker_report_mod, only: walker_report_t
   use upgrade2_dense_planted, only: planted_ratio
   use iso_fortran_env, only: error_unit
   implicit none
   Type(Fields), target :: trial
  Type(local_update_t), target :: work_local
  Type(legacy_rng_t), target :: test_rng
  Type(walker_report_t), target :: test_report

   integer, parameter :: dp = kind(0.d0), NS = 6, NFL = 2, NSUN = 2, L = 2, M = 10, NT = 1
   real(dp), parameter :: TOL_R = 1.d-10, TOL_G = 1.d-10, EPS_DEC = 1.d-8
   type(Operator), allocatable :: Op_T(:,:), Op_Vin(:,:)
   complex(dp) :: Ofull(NS, NS, M, NFL), gv(M, NFL), av(M, NFL)
   complex(dp) :: X0(NS, NS, NFL), X(NS, NS, NFL), G(NS, NS, NFL), Gd(NS, NS), dum
   integer :: ftype(M), f0(M), fd(M), nf, n, i, iv, idir, imode, k_seed, nvar
   integer, allocatable :: rng_state(:), next_state(:)
   integer :: lane_id
   integer :: n_fail, n_fail_ratio, n_fail_dec, n_fail_g
   character(len=16) :: arg, variants(3)
   character(len=64) :: mode
   logical :: planted
   real(dp) :: err_r, err_g, err_p
#ifdef MPI
   integer :: ierr
   call MPI_Init(ierr)
   call Set_Group_Comm(MPI_COMM_WORLD)       ! Lowrank_init queries the group communicator
#endif

   arg = ''
   if (command_argument_count() >= 1) call get_command_argument(1, arg)
   planted = trim(arg) == 'planted'
   n_fail = 0; n_fail_ratio = 0; n_fail_dec = 0; n_fail_g = 0

   call Fields_init(1.d0)
   call Lowrank_declare_settings()
   if (planted) then
      call Local_update_add('planted', Upgrade_wrap_host, planted_ratio, Upgrade_accept_host, Upgrade_flush_host, &
           &                Upgrade_force_host, Upgrade_store_host, Upgrade_recall_host, ACCEL_EXPERIMENTAL, .false.)
      variants(1) = 'planted'; nvar = 1
   else
      variants = [character(len=16) :: 'standard', 'delayed', 'submatrix']; nvar = 3
   endif
   call build_model()
   call test_rng%fresh(4711,0,0)
   do nf = 1, NFL
      do i = 1, NS
         do n = 1, NS
            X0(n, i, nf) = 0.4d0 * cmplx(test_rng%uniform() - 0.5d0, test_rng%uniform() - 0.5d0, dp)
         enddo
      enddo
   enddo
   call Get_seed_Len(k_seed)
   allocate(rng_state(k_seed),next_state(k_seed))
   lane_id = merge(1,0,trim(arg) == "foreign-stream")

   write(6, '(A)') 'upgrade2-dense: Upgrade2 through the slot local_update against a dense recomputation'
   write(6, '(A10,1X,A4,1X,A12,1X,A10,1X,A10,1X,A10,1X,A4)') 'variant', 'dir', 'mode', 'ratio_err', 'phase_err', &
        & 'G_err', ''
   do iv = 1, nvar
      do idir = 1, 2
         do imode = 1, 2
            mode = merge('Intermediate', 'Final       ', imode == 1)
            call run_slice(trim(variants(iv)), 3 - 2 * idir, trim(mode), err_r, err_p, err_g)
         enddo
      enddo
   enddo

   call trial%clear()
   call Clear_Ham_state()
   if (.not. planted) then
      if (n_fail > 0) then
         write(error_unit, '(A,I0,A)') 'upgrade2-dense: ', n_fail, ' check(s) FAILED'
         error stop 1
      endif
      write(6, '(A)') 'upgrade2-dense: PASS'
   else
      write(6, '(A,I0,A,I0,A,I0)') 'planted ratio defect: ratio checks failed ', n_fail_ratio, ', decisions failed ', &
           & n_fail_dec, ', G checks failed ', n_fail_g
      if (n_fail_ratio == 0 .or. n_fail_dec == 0) then
         write(error_unit, '(A)') 'upgrade2-dense planted: the planted ratio defect was NOT detected'
         error stop 1
      endif
      write(6, '(A)') 'upgrade2-dense planted: defect detected'
   endif
#ifdef MPI
   call MPI_Finalize(ierr)
#endif

contains
  include "../upgrade_one.inc"


   !> One slice: the vertex loop of WRAPGRUP (dir = +1) or WRAPGRDO (dir = -1) through the slot, every vertex proposed.
   subroutine run_slice(variant, dir, mode_s, max_r, max_p, gerr)
      character(len=*), intent(in) :: variant, mode_s
      integer, intent(in) :: dir
      real(dp), intent(out) :: max_r, max_p, gerr
      character(len=64) :: md
      complex(dp) :: hs(1), hs_new, prev, phase, phase_d, Rd, D(NS, NS), Vo(NS, NS), Vn(NS, NS), Voi(NS, NS)
      complex(dp) :: rfl, d1, d2, A(NS, NS)
      real(dp) :: w, r, s0, ph_o, ph_n
      logical :: toggle, plan, ok
      integer :: i, n, nf, k, nfail_before
      character(len=4) :: flag

      md = mode_s
      nfail_before = n_fail
      max_r = 0.d0; max_p = 0.d0
      X = X0
      fd = f0
      trial%f(:, NT) = cmplx(real(f0, dp), 0.d0, dp)
      do nf = 1, NFL
         call inv_det(id_plus(X(:, :, nf)), G(:, :, nf), dum)
      enddo
      phase = cmplx(cos(0.4d0), sin(0.4d0), dp)
      phase_d = phase
      if (variant == 'delayed' .or. variant == 'submatrix') call Lowrank_init(variant, 3)
      call Local_update_pick(variant)
      call Local_flush([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, NS, NFL, 1, LOCAL_SLICE_BEGIN)
      do i = 1, M
         n = merge(i, M + 1 - i, dir > 0)
         hs(1) = trial%f(n, NT)
         if (dir > 0) then
            Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, NS, NFL, 1, n, NT, hs, 1, +1, .false.)
         else
            Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, NS, NFL, 1, n, NT, hs, 2, -1, .false.)
         endif
         k = new_field(ftype(n), fd(n))
         hs_new = cmplx(real(k, dp), 0.d0, dp)
         ph_o = phi(ftype(n), fd(n)); ph_n = phi(ftype(n), k)
         ! dense ratio
         Rd = (1.d0, 0.d0)
         do nf = 1, NFL
            D = expm(gv(n, nf) * (ph_n - ph_o) * Ofull(:, :, n, nf))
            if (dir > 0) then
               A = matmul(X(:, :, nf), D)
            else
               A = matmul(D, X(:, :, nf))
            endif
            call inv_det(id_plus(A), Voi, d2)
            call inv_det(id_plus(X(:, :, nf)), Voi, d1)
            rfl = d2 / d1 * exp(gv(n, nf) * av(n, nf) * (ph_n - ph_o))
            Rd = Rd * rfl
         enddo
         Rd = Rd**NSUN * gama(ftype(n), k) / gama(ftype(n), fd(n))
         ! code
         ! Every attempted decision, including a rejected or intermediate
         ! vertex, consumes exactly one scalar after the proposal gate.
         call test_rng%export(rng_state)
         call random_seed(put=rng_state)
         call random_number(r)
         call random_seed(get=next_state)
         prev = (1.d0, 0.d0)
         if (mode_s == 'Intermediate') then
            plan = .true.
            call Upgrade_one([field_view_t(trial,test_rng,lane_id,updates=work_local,report=test_report)], G, n, NT, phase, hs_new, prev, 1.d0, 1.d0, toggle, md, .false.)
            err_r = abs(prev - Rd) / abs(Rd)
            max_r = max(max_r, err_r)
            if (.not. (err_r <= TOL_R) .or. .not. toggle) then
               n_fail = n_fail + 1; n_fail_ratio = n_fail_ratio + 1
            endif
         else
            plan = mod(i, 2) == 1
            w = abs(real(phase * Rd, dp) / real(phase, dp))
            s0 = r / w * merge(1.d0 + EPS_DEC, 1.d0 - EPS_DEC, plan)
            call Upgrade_one([field_view_t(trial,test_rng,lane_id,updates=work_local,report=test_report)], G, n, NT, phase, hs_new, prev, s0, 1.d0, toggle, md, .false.)
            if (toggle .neqv. plan) then
               n_fail = n_fail + 1; n_fail_dec = n_fail_dec + 1
            endif
            if (plan) phase_d = phase_d * Rd / abs(Rd)
            err_p = abs(phase - phase_d)
            max_p = max(max_p, err_p)
            if (.not. (err_p <= TOL_R)) n_fail = n_fail + 1
         endif
         call test_rng%export(rng_state)
         if (any(rng_state /= next_state)) then
            write(error_unit,*) 'wrong random state after decision',variant,dir,n,toggle
            n_fail = n_fail+1
         endif
         ! dense state follows the planned decision
         do nf = 1, NFL
            Vo = expm(gv(n, nf) * ph_o * Ofull(:, :, n, nf))
            Voi = expm(-gv(n, nf) * ph_o * Ofull(:, :, n, nf))
            Vn = Vo
            if (plan) Vn = expm(gv(n, nf) * ph_n * Ofull(:, :, n, nf))
            if (dir > 0) then
               X(:, :, nf) = matmul(Vn, matmul(X(:, :, nf), Voi))
            else
               X(:, :, nf) = matmul(Voi, matmul(X(:, :, nf), Vn))
            endif
         enddo
         if (plan) fd(n) = k
         if (dir > 0) then
            Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, NS, NFL, 1, n, NT, hs, 2, +1, .false.)
         else
            hs(1) = trial%f(n, NT)
            Call Local_wrap([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, NS, NFL, 1, n, NT, hs, 1, -1, .false.)
         endif
      enddo
      call Local_flush([field_view_t(trial,test_rng,0,updates=work_local,report=test_report)], G, NS, NFL, 1, LOCAL_SLICE_END)
      if (variant == 'delayed' .or. variant == 'submatrix') call Lowrank_finalize()
      call Local_update_pick('standard')
      gerr = 0.d0
      do nf = 1, NFL
         call inv_det(id_plus(X(:, :, nf)), Gd, dum)
         gerr = max(gerr, maxval(abs(G(:, :, nf) - Gd)) / maxval(abs(Gd)))
      enddo
      ok = gerr <= TOL_G .and. all(nint(real(trial%f(:, NT))) == fd)
      if (.not. ok) then
         n_fail = n_fail + 1; n_fail_g = n_fail_g + 1
      endif
      flag = merge('    ', 'FAIL', n_fail == nfail_before)
      write(6, '(A10,1X,A4,1X,A12,1X,ES10.2,1X,ES10.2,1X,ES10.2,1X,A4)') variant, merge('up  ', 'down', dir > 0), &
           & mode_s, max_r, max_p, gerr, flag
   end subroutine run_slice

   !> The model: Op_V from O, P, g, alpha, type given here (the dense side uses the same inputs, never E or U of Op_set).
   subroutine build_model()
      complex(dp) :: O1(1, 1), O2(2, 2), O3(3, 3)
      integer :: n, nf, P3(3)
      integer, parameter :: F2VALS(4) = [-2, -1, 1, 2]
      allocate(Op_T(1, NFL), Op_Vin(M, NFL))
      do nf = 1, NFL
         call Op_make(Op_T(1, nf), 1)
         Op_T(1, nf)%P(1) = 1
         Op_T(1, nf)%O = (0.d0, 0.d0)
         Op_T(1, nf)%g = (0.d0, 0.d0)
         call Op_set(Op_T(1, nf))
      enddo
      O1 = (1.d0, 0.d0)
      O2 = (0.d0, 0.d0); O2(1, 2) = (1.d0, 0.d0); O2(2, 1) = (1.d0, 0.d0)
      O3 = (0.d0, 0.d0)
      O3(1, 1) = (1.d0, 0.d0); O3(3, 3) = (-0.7d0, 0.d0); O3(2, 2) = (0.2d0, 0.d0)
      O3(1, 2) = (0.d0, 0.5d0); O3(2, 1) = conjg(O3(1, 2))
      O3(2, 3) = (0.3d0, -0.1d0); O3(3, 2) = conjg(O3(2, 3))
      P3 = [1, 3, 5]
      Ofull = (0.d0, 0.d0)
      do nf = 1, NFL
         do n = 1, NS                      ! site vertices, type 2
            gv(n, nf) = merge(cmplx(0.35d0, 0.15d0, dp), cmplx(-0.30d0, 0.10d0, dp), nf == 1)
            av(n, nf) = (-0.5d0, 0.d0)
            call make_op(Op_Vin(n, nf), [n], O1, gv(n, nf), av(n, nf), 2)
         enddo
         do n = NS + 1, NS + 3             ! bonds (k, k + 2), type 1
            gv(n, nf) = merge(cmplx(0.30d0, 0.d0, dp), cmplx(0.20d0, 0.10d0, dp), nf == 1)
            av(n, nf) = (0.d0, 0.d0)
            call make_op(Op_Vin(n, nf), [n - NS, n - NS + 2], O2, gv(n, nf), av(n, nf), 1)
         enddo
         n = M                             ! rank 3, type 2
         gv(n, nf) = merge(cmplx(0.20d0, 0.05d0, dp), cmplx(0.15d0, -0.05d0, dp), nf == 1)
         av(n, nf) = (0.1d0, 0.d0)
         call make_op(Op_Vin(n, nf), P3, O3, gv(n, nf), av(n, nf), 2)
      enddo
      do n = 1, M
         ftype(n) = Op_Vin(n, 1)%type
      enddo
      do nf = 1, NFL
         do n = 1, M
            call embed(n, nf, Op_Vin(n, nf)%P, Op_Vin(n, nf)%O)
         enddo
      enddo
      call Set_model_for_testing(NS, NFL, NSUN, L, 0, .false., .false., Op_T, Op_Vin)
      call Setup_flavor_map()
      call trial%make(M, L)
      do n = 1, M
         trial%local_type(n) = Op_V(n, 1)%type
         trial%local_protocol(n) = Op_V(n, 1)%flip_protocol
         f0(n) = merge(F2VALS(mod(n, 4) + 1), merge(1, -1, mod(n, 2) == 0), ftype(n) == 2)
      enddo
   end subroutine build_model

   subroutine make_op(Op, P, O, g, alpha, optype)
      type(Operator), intent(inout) :: Op
      integer, intent(in) :: P(:), optype
      complex(dp), intent(in) :: O(:, :), g, alpha
      call Op_make(Op, size(P))
      Op%P = P
      Op%O = O
      Op%g = g
      Op%alpha = alpha
      Op%type = optype
      call Op_set(Op)
   end subroutine make_op

   subroutine embed(n, nf, P, O)
      integer, intent(in) :: n, nf, P(:)
      complex(dp), intent(in) :: O(:, :)
      integer :: a, b
      do a = 1, size(P)
         do b = 1, size(P)
            Ofull(P(a), P(b), n, nf) = O(a, b)
         enddo
      enddo
   end subroutine embed

   !> A new field that changes phi (and for type 2 also Gama): type 1 -f; type 2 -2 -> 1, -1 -> 2, 1 -> -2, 2 -> -1.
   integer function new_field(t, f)
      integer, intent(in) :: t, f
      if (t == 1) then
         new_field = -f
      else
         new_field = -sign(3 - abs(f), f)
      endif
   end function new_field

   real(dp) function phi(t, f)
      integer, intent(in) :: t, f
      if (t == 1) then
         phi = real(f, dp)
      else
         phi = sign(sqrt(2.d0 * (3.d0 + merge(-1.d0, 1.d0, abs(f) == 1) * sqrt(6.d0))), real(f, dp))
      endif
   end function phi

   real(dp) function gama(t, f)
      integer, intent(in) :: t, f
      if (t == 1) then
         gama = 1.d0
      else
         gama = merge(1.d0 + sqrt(6.d0) / 3.d0, 1.d0 - sqrt(6.d0) / 3.d0, abs(f) == 1)
      endif
   end function gama

   function id_plus(A) result(B)
      complex(dp), intent(in) :: A(NS, NS)
      complex(dp) :: B(NS, NS)
      integer :: k
      B = A
      do k = 1, NS
         B(k, k) = B(k, k) + 1.d0
      enddo
   end function id_plus

   !> exp(A) by Taylor series with scaling and squaring.
   function expm(A) result(R)
      complex(dp), intent(in) :: A(NS, NS)
      complex(dp) :: R(NS, NS), Ms(NS, NS), P(NS, NS)
      integer :: k, sq, mm
      real(dp) :: nrm
      nrm = maxval(sum(abs(A), dim=2))
      sq = 0
      do while (nrm / 2.d0**sq > 0.1d0)
         sq = sq + 1
      enddo
      Ms = A / 2.d0**sq
      R = (0.d0, 0.d0); P = (0.d0, 0.d0)
      do k = 1, NS
         R(k, k) = (1.d0, 0.d0); P(k, k) = (1.d0, 0.d0)
      enddo
      do mm = 1, 30
         P = matmul(P, Ms) / real(mm, dp)
         R = R + P
      enddo
      do k = 1, sq
         R = matmul(R, R)
      enddo
   end function expm

   !> Inverse and determinant by Gauss-Jordan with partial pivoting.
   subroutine inv_det(A, Ainv, d)
      complex(dp), intent(in) :: A(NS, NS)
      complex(dp), intent(out) :: Ainv(NS, NS), d
      complex(dp) :: W(NS, 2*NS), tmp(2*NS)
      integer :: c, r, p
      W = (0.d0, 0.d0)
      W(:, 1:NS) = A
      do c = 1, NS
         W(c, NS + c) = (1.d0, 0.d0)
      enddo
      d = (1.d0, 0.d0)
      do c = 1, NS
         p = c
         do r = c + 1, NS
            if (abs(W(r, c)) > abs(W(p, c))) p = r
         enddo
         if (p /= c) then
            tmp = W(c, :); W(c, :) = W(p, :); W(p, :) = tmp
            d = -d
         endif
         d = d * W(c, c)
         W(c, :) = W(c, :) / W(c, c)
         do r = 1, NS
            if (r /= c) W(r, :) = W(r, :) - W(r, c) * W(c, :)
         enddo
      enddo
      Ainv = W(:, NS + 1:2*NS)
   end subroutine inv_det

end program upgrade2_dense
