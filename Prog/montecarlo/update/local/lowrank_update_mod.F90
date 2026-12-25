!  Copyright (C) 2026 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.
!

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Low-rank (delayed / submatrix) variants of the sequential local update.
!>
!> @details
!> HOW IT WORKS (read this first)
!>
!> The standard sequential update (Upgrade2 in upgrade_mod) proposes a change of the auxiliary field of
!> one vertex n at time slice nt, computes the determinant ratio from the small block G(P,P) of the
!> Green function (P = the r = Op_V(n,nf)%N sites the vertex acts on) and, if the move is accepted,
!> updates the whole Green function by a rank-r correction G <- G - a b^T, a cost of Ndim^2 per accepted
!> move. Here the correction is not applied at once but kept in a low-rank form. G is never formed
!> explicitly; it is represented as
!>
!>    delayed   :  G = G0 - X Y^T                       X, Y of size Ndim x p   (p = pending rank)
!>    submatrix :  G = G0 - G0(:,S) M (E_S^T - G0(S,:))  M of size k x k       (k = number of pending sites S)
!>
!> where G0 is the Green function at the last flush and E_S the unit vectors of the pending sites. The
!> few rows and columns of G that a move needs are read from this form at a cost proportional to p
!> (or k) instead of Ndim. After N_delay accepted moves (or earlier, see "Capacity" below) Lowrank_flush
!> applies all pending corrections in one matrix product (BLAS level 3) and G0 <- G. The determinant
!> ratios, the accept/reject decisions and the random numbers are those of the standard update; only
!> the order of the floating point operations differs.
!>
!> Between two moves the Green function is wrapped through the vertices (G <- L G R, Op_Wrapup in
!> Wrapgr_mod, with L, R = exp(+-phi g O) of the vertex). Because G is not explicit, the same
!> transformation is applied to the pending state: Lowrank_wrap_hook does X(P,:) <- L X(P,:),
!> Y(P,:) <- R^T Y(P,:) (delayed) or M <- L_S M R_S (submatrix).
!>
!> The schemes are variants of the slot local_update (slot_local_update_mod, acceleration key Sequential_scheme); the
!> algorithm (WRAPGRUP / WRAPGRDO of Wrapgr_mod, the decision Upgrade2 of upgrade_mod) calls the slot. For one vertex n
!> at time slice nt the variant operations do:
!>   1. Local_wrap (Lowrank_wrap_slot)     vertex not eligible (Lowrank_eligible) or explicit_g: Lowrank_flush, the
!>                                         wrap, and the standard update below. Else the wrap and Lowrank_wrap_hook
!>                                         (keeps the pending state valid).
!>   2. Local_ratio (Lowrank_ratio_slot)   Lowrank_propose (ratio from G(P,P) read from the low-rank form).
!>      Upgrade2 then draws the one random number and decides, as for every variant.
!>   3. Local_accept (Lowrank_accept_slot) Lowrank_accept (append the correction, flush if the capacity is reached).
!>   4. Local_wrap                         second half of the wrap, Lowrank_wrap_hook.
!>   at the end of the vertex loop of the time slice: Local_flush (Lowrank_flush_slot) = Lowrank_flush, so that the
!>   rest of ALF (Global_tau moves, measurements, stabilisation) sees the explicit Green function.
!>
!> Routines: Lowrank_init / Lowrank_finalize (allocate / free the state and choose N_delay),
!> Lowrank_eligible, Lowrank_propose, Lowrank_accept, Lowrank_wrap_hook, Lowrank_flush, the slot operations
!> Lowrank_*_slot (offered by Lowrank_declare_settings), Lowrank_current_G (read-only G for tests), Lowrank_static_N_delay
!> (automatic N_delay, N_delay = 0) and Lowrank_set_N_delay with the timing of the candidates (N_delay = -1). Delayed and submatrix share the interface.
!> Every slot operation takes a walker group of nw >= 1 and loops over its walkers: walker w has its own pending state
!> (lanes(w)%updates%pending) and its own G(:,:,:,w), so its arithmetic does not depend on the group. The N_delay in use
!> and its timing belong to the group (tuning_t, "Timed automatic N_delay" below). The layout exists once per run.
!>
!> DETAILS
!>
!> Selected by Sequential_scheme = "standard" | "delayed" | "submatrix" | "auto" (case-insensitive) and
!> N_delay in the acceleration file (declared by Lowrank_declare_settings, read through accel_config_mod; Lowrank_init is
!> called by Setup_update_schemes). "standard" is the baseline update and allocates nothing.
!>
!> Eligibility (both schemes): vertex n is eligible iff max_nf Op_V(n,nf)%N <= N_P_LIM = 8,
!> whatever its structure (diagonal or not, any N_non_zero, field types 1-4, g_t). Ineligible
!> vertices first flush the pending updates and then use the standard Upgrade2.
!>
!> State per computed flavour nf_eff = 1..N_FL_eff (flavour Calc_Fl_map(nf_eff)):
!>  *  delayed  : G = G0 - X Y^T, X(Ndim, N_cols_max, nf_eff), Y(Ndim, N_cols_max, nf_eff). An accept
!>                adds r = Op_V(n,nf)%N_non_zero columns in flavour nf (none if all Delta_m = 0).
!>                After every wrap G <- L G R of an eligible vertex, Lowrank_wrap_hook applies
!>                X(P,:) <- L X(P,:), Y(P,:) <- R^T Y(P,:).
!>  *  submatrix: G = G0 - G0(:,S) M (E_S^T - G0(S,:)), with the pending sites S(1:k, nf_eff)
!>                (distinct), slot(Ndim, nf_eff) (site -> position in S, 0 if absent) and the dense
!>                M = Msub(1:k, 1:k, nf_eff); k = n_cols(nf_eff). An accept pads S with its active sites
!>                not yet in S (zero rows / columns of M) and applies M <- M + a Delta Mat^{-1} b^T, one
!>                formula for disjoint, overlapping and repeated sites; none of this if all Delta_m = 0 in
!>                that flavour. After every wrap the hook applies M <- L_S M R_S (diagonal flavours: row and
!>                column scaling); a non-diagonal wrap that only partially overlaps S first pads the
!>                sites P \ S.
!>
!> Capacity: the pending rank p of a flavour is n_cols(nf_eff) (delayed: columns of X; submatrix:
!> k = |S|, padded sites included). An accept adding r' (delayed: r columns; submatrix: active sites
!> not yet in S) flushes first if p > 0 and p + r' > N_delay; every accept, and for the submatrix
!> scheme every hook after its padding and transform, flushes afterwards if p >= N_delay. So the
!> arrays cannot overflow (N_delay = 1 flushes after every accept, as for a rank-1 update).
!>
!> Submatrix accuracy guard: in a block that contains an accepted non-diagonal update or a
!> non-diagonal hook transform of M, the threshold N_delay is replaced by min(N_delay, K_ND), K_ND = 1,
!> i.e. such a block is flushed right away; the M-form is used for diagonal content only. Reason: with
!> non-diagonal content the forward error of the M-form per block reached ~1e-11 (the product
!> G0(:,S) M (...) cancels), which in a Kondo run accumulated to a Precision Green of 2.6e-9, against
!> 4.0e-11 for the standard update on the same trajectory; K_ND = 1 or 2 restores 4.9e-11. The delayed
!> scheme has no such loss and is the better choice for models with non-diagonal (bond) vertices.
!>
!> G is flushed at the end of every time slice, so G is the full Green function wherever the rest of
!> ALF reads it.
!>
!> Allocation: delayed N_cols_max = min(max(N_delay, N_P_LIM), size(Op_V,1)*N_P_LIM); submatrix
!> N_cols_max = min(max(N_delay, N_P_LIM), Ndim) + N_P_LIM (headroom for the hook padding).
!>
!> Automatic N_delay (N_delay = 0, the default): n0 = Lowrank_static_N_delay(scheme, Ndim, max_pend),
!> where max_pend is the sum over the eligible vertices of the sequential range of
!> max_f Op_V(n,f)%N_non_zero, the largest pending rank one slice can produce. N_delay changes only the
!> summation order of the exact update, so the Markov chain is that of the standard update up to
!> roundoff.
!>
!> Timed automatic N_delay (N_delay = -1): starts from n0 and times the candidates {n0/2, n0, 2 n0}, each
!> clamped as steps 3-4 of the static rule (repeats dropped), because the optimum depends on the machine
!> (BLAS, cache). WRAPGRUP / WRAPGRDO bracket the sequential part of every slice (the vertex
!> loop and the slice-end flush; no hopping wrap, no Global_tau move) with Lowrank_tune_slice_begin / _end.
!> A sweep is one up sweep (WRAPGRUP, NTAU = 0 .. Ltrot-1) followed by one down sweep (WRAPGRDO,
!> NTAU = Ltrot .. 1), so the call of WRAPGRDO with NTAU = 1 ends a sweep (flag sweep_end of
!> Lowrank_tune_slice_end); main.F90 needs no hook for this. Sweep 1 is not timed (warm-up). In sweeps 2
!> and 3 the i-th slice call runs with candidate mod(i-1, ncand)+1 and adds its wall time and its number of
!> Lowrank_ratio_slot proposals (one per walker of the group) to that candidate. At the end of sweep 3 the
!> candidate with the least wall seconds per proposal is chosen if it beats n0 by more than 5 % (TUNE_GAIN), else
!> n0 (n0 also if a candidate had no proposal), and stays fixed for the rest of the run. MPI: the sums are reduced
!> over Group_Comm, its rank 0 decides and broadcasts (the only collective; every rank reaches it at the same slice
!> call of the same walker group). Every walker group tunes for itself: a slice call of a group counts once,
!> whatever its width, so a walker sees the candidates in the order it sees them when it runs alone. The record of
!> a group (tuning_t) is found by the logical_id of its first walker. Where the sweep loops over the walkers of a
!> group, each walker is a group of one here. A run with several groups logs one decision line for each. The
!> decision is logged as "Auto N_delay: candidates a b c: t_a t_b t_c s/proposal, chosen n" in info. A run shorter
!> than three sweeps keeps cycling the candidates and logs nothing. The arrays are sized for the largest candidate,
!> so switching never reallocates; a switch happens only between slices, where G is flushed. The chain is that of a
!> fixed N_delay up to roundoff (near-ties of accept decisions aside), whichever candidate runs.
!>
!> Numerics compared with the baseline: the determinant ratios and Green functions are the same
!> quantities, computed in a different summation order (roundoff-level differences only). The random
!> number stream is consumed in the same order as by Upgrade2.
!--------------------------------------------------------------------

module Lowrank_update_mod
   use field_state_mod, only: lowrank_state_t, update_counts_t
   use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
   use linalg_mod, only: la_zgemm, la_zgemv, la_zscal, la_zcopy
   use comm_mod, only: is_root, comm_reduce_sum, comm_bcast
   use iso_fortran_env, only: output_unit, error_unit
   use accel_config_mod, only: Accel_declare_int, ACCEL_STABLE
   use accelerate_mod, only: Local_update_add, Local_update_declare, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_SWEEP_END, &
        &                       LOCAL_SLICE_ENTER, LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT, Local_gstore_host
   use upgrade_mod, only: Upgrade_wrap_host, Upgrade_ratio_host, Upgrade_accept_host, Upgrade_flush_host
   implicit none
   private

   Integer, parameter, public :: SCHEME_STANDARD = 0, SCHEME_DELAYED = 1, SCHEME_SUBMATRIX = 2

   public :: Lowrank_init, Lowrank_finalize, Lowrank_initialised, Lowrank_active, Lowrank_eligible, &
        &    Lowrank_pending, Lowrank_assert_flushed, Lowrank_max_pending_cols
   public :: Lowrank_device_auto_std, Lowrank_declare_settings, Lowrank_scheme_name
   public :: Lowrank_wrap_slot, Lowrank_ratio_slot, Lowrank_accept_slot, Lowrank_flush_slot
   public :: Lowrank_static_N_delay, Lowrank_current_N_delay, Lowrank_set_N_delay, &
        &    Lowrank_tune_slice_begin, Lowrank_tune_slice_end
   public :: Lowrank_propose, Lowrank_accept, Lowrank_wrap_hook, &
        &    Lowrank_flush, Lowrank_current_G

   !> Maximal support (Op_V(n,nf)%N) of a vertex eligible for a low-rank scheme
   Integer, parameter, public :: N_P_LIM = 8

   ! ---- common state ----------------------------------------------------
   Logical              :: lr_initialised = .false.  ! true after Lowrank_init (any scheme)
   Logical              :: lr_dev_auto_std = .false. ! P2.6.2: Sequential_scheme = auto resolved to standard by the GPU rule
   Integer              :: lr_scheme  = SCHEME_STANDARD
   Integer              :: N_cols_max = 0       ! allocated columns per flavour (capacity, see the header)
   Integer              :: n_pend     = 0       ! aggregate for the run-wide resize, shutdown and group-slot guards
   Integer              :: lr_M = 0, lr_Ndim = 0, lr_N_FL_eff = 0  ! sizes at init, checked in Lowrank_propose
   Logical, allocatable :: eligible(:)          ! eligible(n), n = 1..size(Op_V,1)
   Integer :: generation = 0  ! shared layout version, changed only by Lowrank_init

   ! ---- automatic N_delay (module header) ---------------------------------
   Integer, parameter   :: ND_U_DELAYED = 128, ND_U_SUBMATRIX = 256, ND_L = 16  ! submatrix: clamp [ND_L, U] of the static rule (delayed: ND_L_DELAYED, below)
   Integer, parameter   :: ND_L_DELAYED = 1     ! delayed: lower clamp 1 (measured optimum N = 1-2 for Ndim <= 100, SuperMUC scan 2026-11-20)
   Integer              :: lr_n0 = 0            ! static value (automatic N_delay)
   Integer              :: lr_N_delay_cap = 0   ! largest N_delay the arrays are sized for (Lowrank_set_N_delay bound)
   Logical              :: lr_print_info = .false.   ! this rank writes the info lines (group rank 0)
   Character (len=64)   :: lr_info_file = "info"     ! info, or Temp_<igroup>/info in tempering builds

   ! ---- timed automatic N_delay, N_delay = -1 (module header) -------------
   Real (Kind=Kind(0.d0)), parameter :: TUNE_GAIN = 0.95d0  ! a candidate wins only if < 0.95 x n0's time per proposal
   Integer                  :: tune_ncand = 0
   Integer                  :: tune_cand(3) = 0          ! distinct candidates, ascending
   ! The N_delay in use and its timing, one record per walker group
   type :: tuning_t
      Integer                  :: N_delay = 0
      Logical                  :: active = .false.     ! sweeps 2-3: the slice calls are timed
      Logical                  :: done = .true.        ! nothing (more) to time: decided, or not requested
      Integer                  :: sweeps = 0           ! completed sweeps (counted up to 3)
      Integer                  :: cur = 0              ! candidate of the open slice call (0: none open)
      Real (Kind=Kind(0.d0))   :: time(3) = 0.d0       ! wall seconds per candidate
      Integer (Kind=Kind(0_8)) :: nprop(3) = 0         ! Lowrank_ratio_slot proposals per candidate
      Integer (Kind=Kind(0_8)) :: ncalls = 0           ! timed slice calls so far
      Integer (Kind=Kind(0_8)) :: t0 = 0               ! start of the open timing call
   end type tuning_t
   type(tuning_t)              :: tuning_start         ! record of a group that has made no call yet (Lowrank_init)
   type(tuning_t), allocatable :: tuning(:)            ! (0:), index = logical_id of the first walker (Tuning_index)

   Complex (Kind=Kind(0.d0)), parameter :: cone  = cmplx( 1.d0, 0.d0, kind(0.d0))
   Complex (Kind=Kind(0.d0)), parameter :: cmone = cmplx(-1.d0, 0.d0, kind(0.d0))
   Complex (Kind=Kind(0.d0)), parameter :: czero = cmplx( 0.d0, 0.d0, kind(0.d0))

   Integer, parameter :: K_ND = 1  ! non-diagonal submatrix accuracy guard

contains

!--------------------------------------------------------------------
!> @brief
!> Offers the host variants of the slot local_update (acceleration key Sequential_scheme): standard (upgrade_mod)
!> first, the default, then delayed, submatrix and auto (this module), declares the slot and the setting N_delay.
!> host_suffix: in a GPU build the device variants (gpu_update_mod, offered first) carry the plain names, so the host
!> variants are offered as standard_host, delayed_host, ... (host_suffix = '_host'); without it the plain names
!> (acceleration file, ADR 0004). Called once at start-up, before Accel_check (Setup_accel; tests without Setup_accel
!> call it and Local_update_pick(name)).
!> @details
!> N_delay: >= 1 fixed, 0 automatic (static rule), -1 automatic and timed (see Lowrank_init). The slot is declared
!> here, not only in Accel_declare_slots, because N_delay needs its variants declared.
!--------------------------------------------------------------------
   subroutine Lowrank_declare_settings(host_suffix)
      character(len=*), optional, intent(in) :: host_suffix
      character(len=16) :: sfx, vname
      character(len=16), parameter :: names(3) = [character(len=16) :: 'delayed', 'submatrix', 'auto']
      integer :: i
      sfx = ''
      if (present(host_suffix)) sfx = host_suffix
      ! every host variant takes a walker group
      call Local_update_add('standard'//trim(sfx), Upgrade_wrap_host, Upgrade_ratio_host, Upgrade_accept_host, &
           &                Upgrade_flush_host, ACCEL_STABLE, .false., takes_group=.true.)
      call Local_update_add('delayed'//trim(sfx), Lowrank_wrap_slot, Lowrank_ratio_slot, Lowrank_accept_slot, &
           &                Lowrank_flush_slot, ACCEL_STABLE, .false., takes_group=.true.)
      call Local_update_add('submatrix'//trim(sfx), Lowrank_wrap_slot, Lowrank_ratio_slot, Lowrank_accept_slot, &
           &                Lowrank_flush_slot, ACCEL_STABLE, .false., takes_group=.true.)
      call Local_update_add('auto'//trim(sfx), Lowrank_wrap_slot, Lowrank_ratio_slot, Lowrank_accept_slot, &
           &                Lowrank_flush_slot, ACCEL_STABLE, .false., takes_group=.true.)
      call Local_update_declare()
      Do i = 1, 3
         vname = trim(names(i))//trim(sfx)
         call Accel_declare_int('Sequential_scheme', vname, 'N_delay', 0, -1, huge(0))
         if (len_trim(sfx) > 0) then   ! the device variants of a GPU build (Gpu_local_declare_settings) take N_delay as well
            vname = names(i)
            call Accel_declare_int('Sequential_scheme', vname, 'N_delay', 0, -1, huge(0))
         endif
      Enddo
   end subroutine Lowrank_declare_settings

!> @brief The scheme named by a Sequential_scheme value: the name without the suffix _host of the host variants of a GPU build.
   function Lowrank_scheme_name(variant) result(name)
      character(len=*), intent(in) :: variant
      character(len=:), allocatable :: name
      integer :: l
      name = trim(adjustl(variant))
      l = len(name)
      if (l > 5) then
         if (name(l-4:l) == '_host') name = name(1:l-5)
      endif
   end function Lowrank_scheme_name

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Selects the sequential scheme, computes the vertex eligibility from Op_V and allocates
!> the per-flavour state.
!> @details
!> For "standard" nothing is printed and nothing is allocated. For a low-rank scheme the line
!> "Sequential scheme: <NAME>, N_delay = <n>" (fixed N_delay) or "..., N_delay = auto (static
!> n0 = <n0>, Ndim = <Ndim>)" (N_delay = 0; "auto+tune" for N_delay = -1) is written to output_unit and appended to the file info
!> (Temp_<g>/info in tempering builds), by group rank 0. For submatrix with automatic N_delay and a
!> non-diagonal eligible vertex in the sequential range, " (K_ND = 1: non-diagonal blocks flush
!> immediately)" is appended. If vertices are ineligible, one further line gives their number and the
!> first index. Calling Lowrank_init again re-initialises.
!> @param [in] scheme_name
!> Character
!> \verbatim
!>  "standard", "delayed", "submatrix" or "auto" (submatrix if every eligible vertex is diagonal,
!>  else delayed); case-insensitive. Any other name terminates.
!> \endverbatim
!> @param [in] N_delay
!> Integer
!> \verbatim
!>  Bound on the pending rank per flavour (delayed: columns of X; submatrix: pending sites k = |S|,
!>  padded sites included), see the module header. >= 1: fixed; 0: automatic (static rule);
!>  -1: automatic, timed in sweeps 2-3; < -1 terminates.
!>  Ignored for "standard".
!> \endverbatim
!> @param [in] Nt_start, Nt_end
!> Integer, optional (default 1, size(Op_V,1))
!> \verbatim
!>  Sequential vertex range (Nt_sequential_start/end); only used for max_pend of the automatic N_delay.
!> \endverbatim
!--------------------------------------------------------------------
   Logical function Lowrank_device_auto_std()
      Lowrank_device_auto_std = lr_dev_auto_std
   end function Lowrank_device_auto_std

   function lr_info_file_arg(file_info) result(f)
      Character (len=*), optional, Intent(In) :: file_info
      Character (len=64) :: f
      f = "info"
      if (present(file_info)) f = file_info
   end function lr_info_file_arg

   subroutine Lowrank_init(scheme_name, N_delay, Nt_start, Nt_end, file_info, on_device)

      Use Hamiltonian_main, only: Op_V, Ndim, N_FL, N_FL_eff
      Use Hamiltonian_main, only: Group_Comm
      Use Files_mod, only: str_to_upper
      Implicit none

      Character (len=*), Intent(In) :: scheme_name
      Integer,           Intent(In) :: N_delay
      Integer, optional, Intent(In) :: Nt_start, Nt_end
      Character (len=*), optional, Intent(In) :: file_info   ! default "info"
      Logical,           optional, Intent(In) :: on_device   ! P2.6.2: "auto" follows the GPU rule (see below)

      Character (len=:), allocatable :: name
      Character (len=256)            :: line, line2, line_inel
      Integer :: n, nf, M, n_inel, n_first, unit_info, nts, nte, rmax, max_pend, N_delay_cap, k, c
      Logical :: print_info, nd_any, auto_scheme

      ! A re-init must not silently drop pending state
      if (lr_initialised) call Lowrank_assert_flushed("Lowrank_init")
      call Lowrank_finalize()
      generation = generation + 1
      lr_initialised = .true.
      lr_dev_auto_std = .false.

      name = str_to_upper(trim(adjustl(Lowrank_scheme_name(scheme_name))))
      auto_scheme = .false.
      select case (name)
      case ("STANDARD")
         return
      case ("DELAYED")
         lr_scheme = SCHEME_DELAYED
      case ("SUBMATRIX")
         lr_scheme = SCHEME_SUBMATRIX
      case ("AUTO")
         auto_scheme = .true.
         lr_scheme   = SCHEME_SUBMATRIX   ! decided below, once the vertices are known
      case default
         Write(error_unit,*) 'Lowrank_init: unknown Sequential_scheme "', trim(scheme_name), &
              &              '" (allowed: standard, delayed, submatrix, auto)'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      end select
      if (N_delay < -1) then
         Write(error_unit,'(A,I0,A)') ' Lowrank_init: N_delay = ', N_delay, &
              & ' must be >= 1 (fixed), 0 (automatic) or -1 (automatic, timed)'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      M = size(Op_V, 1)
      lr_M        = M
      lr_Ndim     = Ndim
      lr_N_FL_eff = N_FL_eff
      ! Eligibility, both schemes: support <= N_P_LIM in every flavour
      allocate (eligible(M))
      n_inel  = 0
      n_first = 0
      do n = 1, M
         eligible(n) = .true.
         do nf = 1, N_FL
            if (Op_V(n,nf)%N > N_P_LIM) eligible(n) = .false.
         enddo
         if (.not. eligible(n)) then
            n_inel = n_inel + 1
            if (n_first == 0) n_first = n
         endif
      enddo

      ! max_pend: the largest pending rank one slice of the sequential range can produce;
      ! nd_any: a non-diagonal eligible vertex in that range (K_ND note in the report)
      nts = 1
      nte = M
      if (present(Nt_start)) nts = max(Nt_start, 1)
      if (present(Nt_end))   nte = min(Nt_end, M)
      max_pend = 0
      nd_any   = .false.
      do n = nts, nte
         if (.not. eligible(n)) cycle
         rmax = 0
         do nf = 1, N_FL
            rmax = max(rmax, Op_V(n,nf)%N_non_zero)
            if (.not. Op_V(n,nf)%diag) nd_any = .true.
         enddo
         max_pend = max_pend + rmax
      enddo
      ! auto: submatrix is the faster scheme for diagonal vertices; with non-diagonal (bond) vertices
      ! it flushes every such block at once (K_ND = 1) and delayed is faster (measured 2026-11-25:
      ! Hubbard 16x16 submatrix 9.8 s, delayed 10.1 s; tV 16x16 12.3 s / 10.3 s; Kondo 12x12 3.8 s / 2.7 s)
      ! on the device (P2.6.2, docs/ai/DESIGN.md "The device path"): submatrix if every vertex of the range is diagonal (Hubbard:
      ! 5x on H100, 100x on MI210 against standard), else standard (tV, Kondo, Spin_Peierls: standard ~ submatrix on H100, faster
      ! on MI210; delayed is the slowest on both)
      if (auto_scheme .and. present(on_device)) then
         if (on_device) then
            if (nd_any) then
               call Lowrank_finalize()
               lr_initialised = .true.
               lr_dev_auto_std = .true.
               if (is_root(Group_Comm)) then
                  line = 'Sequential scheme: AUTO -> STANDARD (GPU rule: non-diagonal vertices in the sequential range)'
                  write(output_unit,'(A)') trim(line)
                  Open(newunit=unit_info, file=lr_info_file_arg(file_info), status="unknown", position="append")
                  write(unit_info,'(A)') trim(line)
                  close(unit_info)
               endif
               return
            endif
            name = "AUTO -> SUBMATRIX (GPU rule)"
            auto_scheme = .false.
         endif
      endif
      if (auto_scheme) then
         if (nd_any) then
            lr_scheme = SCHEME_DELAYED
            name = "AUTO -> DELAYED"
         else
            name = "AUTO -> SUBMATRIX"
         endif
      endif
      tune_ncand = 0
      tune_cand  = 0
      if (N_delay >= 1) then
         lr_n0      = 0
         tuning_start%N_delay = N_delay
      else
         lr_n0      = Lowrank_static_N_delay(lr_scheme, Ndim, max_pend)
         tuning_start%N_delay = lr_n0
      endif
      N_delay_cap = tuning_start%N_delay
      if (N_delay == -1) then
         ! candidates {n0/2, n0, 2 n0}, each through steps 3-4 of the static rule; non-decreasing, so drop repeats;
         ! the arrays are sized for the largest one, so that Lowrank_set_N_delay never reallocates
         do k = 1, 3
            c = Static_clamp(lr_scheme, Ndim, max_pend, int(min(int(lr_n0,8) * 2_8**(k-1) / 2_8, int(huge(1),8))))
            if (tune_ncand > 0) then
               if (tune_cand(tune_ncand) == c) cycle
            endif
            tune_ncand = tune_ncand + 1
            tune_cand(tune_ncand) = c
         enddo
         N_delay_cap = maxval(tune_cand(1:tune_ncand))
      endif
      lr_N_delay_cap = N_delay_cap

      ! Capacity (module header). Delayed: at most M*N_P_LIM columns can be pending (G is flushed at
      ! every slice end). Submatrix: at most Ndim distinct sites; after an accept k <= max(N_delay, N_P_LIM),
      ! and a hook starts from k <= N_delay - 1 and pads at most N_P_LIM - 1 sites, hence the headroom N_P_LIM.
      ! Computed in 64 bit so that a huge N_delay cannot overflow.
      select case (lr_scheme)
      case (SCHEME_DELAYED)
         N_cols_max = int(min(max(int(N_delay_cap,8), int(N_P_LIM,8)), int(M,8)*N_P_LIM))
      case (SCHEME_SUBMATRIX)
         N_cols_max = int(min(max(int(N_delay_cap,8), int(N_P_LIM,8)), int(Ndim,8))) + N_P_LIM
      end select

      ! Report (group rank 0 only)
      if (N_delay >= 1) then
         write(line,'(A,A,A,I0)') 'Sequential scheme: ', name, ', N_delay = ', N_delay
      else
         if (N_delay == 0) then
            write(line,'(A,A,A)') 'Sequential scheme: ', name, ', N_delay = auto'
         else
            write(line,'(A,A,A)') 'Sequential scheme: ', name, ', N_delay = auto+tune'
         endif
         write(line2,'(A,I0,A,I0,A)') ' (static n0 = ', lr_n0, ', Ndim = ', Ndim, ')'
         line = trim(line) // trim(line2)
         if (N_delay == -1) then
            if (tune_ncand < 2) line = trim(line) // ', single candidate: no timing'
         endif
         if (lr_scheme == SCHEME_SUBMATRIX .and. nd_any) &
              & line = trim(line) // ' (K_ND = 1: non-diagonal blocks flush immediately)'
      endif
      if (n_inel > 0) then
         write(line_inel,'(A,A,A,I0,A,I0,A,I0,A,I0,A)') 'Sequential scheme ', name, ': ', n_inel, ' of ', M, &
              & ' vertices have a support larger than ', N_P_LIM, &
              & '; they use the standard update (first: n=', n_first, ')'
      endif
      print_info = is_root(Group_Comm)
      lr_print_info = print_info
      lr_info_file  = "info"
      if (present(file_info)) lr_info_file = file_info
      ! Timing (N_delay = -1) needs two distinct candidates; otherwise N_delay = n0 for the whole run
      tuning_start%done = .not. (N_delay == -1 .and. tune_ncand >= 2)
      allocate (tuning(0:0))
      tuning = tuning_start
      if (print_info) then
         write(output_unit,'(A)') trim(line)
         if (n_inel > 0) write(output_unit,'(A)') trim(line_inel)
         Open(newunit=unit_info, file=lr_info_file, status="unknown", position="append")
         write(unit_info,'(A)') trim(line)
         if (n_inel > 0) write(unit_info,'(A)') trim(line_inel)
         close(unit_info)
      endif

   end subroutine Lowrank_init

!--------------------------------------------------------------------
!> @brief
!> Static automatic N_delay , in this order:
!> 1. raw = 2**nint(log2(Ndim/32)) (delayed) or 2**floor(log2(Ndim/12)) (submatrix); raw = 1 for
!>    Ndim < 23 (delayed) / Ndim < 12 (submatrix);
!> 2. n = max(L, min(U, raw)), L = 1 (delayed) or 16 (submatrix), U = 128 (delayed) or 256 (submatrix);
!> 3. n = min(n, max_pend); submatrix also n = min(n, Ndim);
!> 4. n rounded down to a power of two, n = max(n, 1) (max_pend = 0 gives 1).
!> Steps 1 and 4 in integer arithmetic (no log2 rounding at exact powers of two): delayed raw doubles
!> while Ndim**2 >= 2 (32 raw)**2 (i.e. log2(Ndim/32) >= log2(raw) + 1/2; no ties, sqrt(2) is irrational),
!> submatrix while Ndim >= 12 (2 raw).
!> @param [in] scheme  SCHEME_DELAYED or SCHEME_SUBMATRIX (any other value: result 0)
!> @param [in] Ndim    dimension of G
!> @param [in] max_pend  largest pending rank one slice can produce (module header)
!--------------------------------------------------------------------
   pure integer function Lowrank_static_N_delay(scheme, Ndim, max_pend) result(n)
      Implicit none
      Integer, Intent(In) :: scheme, Ndim, max_pend
      Integer                  :: raw, U
      Integer (Kind=Kind(0_8)) :: nd8
      nd8 = int(Ndim, 8)
      raw = 1
      select case (scheme)
      case (SCHEME_DELAYED)
         U = ND_U_DELAYED
         do while (raw < U .and. nd8 * nd8 >= 2_8 * (32_8 * raw)**2)
            raw = 2 * raw
         enddo
      case (SCHEME_SUBMATRIX)
         U = ND_U_SUBMATRIX
         do while (raw < U .and. nd8 >= 12_8 * (2_8 * raw))
            raw = 2 * raw
         enddo
      case default
         n = 0
         return
      end select
      if (scheme == SCHEME_DELAYED) then
         n = max(ND_L_DELAYED, min(U, raw))
      else
         n = max(ND_L, min(U, raw))
      endif
      n = Static_clamp(scheme, Ndim, max_pend, n)
   end function Lowrank_static_N_delay

!--------------------------------------------------------------------
!> @brief
!> Steps 3-4 of the static rule (Lowrank_static_N_delay):
!> min(n, max_pend) (submatrix: also min(., Ndim)), rounded down to a power of two, at least 1.
!--------------------------------------------------------------------
   pure integer function Static_clamp(scheme, Ndim, max_pend, n_in) result(n)
      Implicit none
      Integer, Intent(In) :: scheme, Ndim, max_pend, n_in
      Integer (Kind=Kind(0_8)) :: p, m
      m = min(int(n_in, 8), int(max_pend, 8))
      if (scheme == SCHEME_SUBMATRIX) m = min(m, int(Ndim, 8))
      p = 1
      do while (2_8 * p <= m)
         p = 2_8 * p
      enddo
      n = int(p)
   end function Static_clamp

!--------------------------------------------------------------------
!> @brief
!> The N_delay in use (fixed, the static n0, a timing candidate or the tuned value; 0 if no low-rank
!> scheme is active).
!> @param [in] group  Integer, optional (default 0): logical_id of the first walker of the walker group
!--------------------------------------------------------------------
   integer function Lowrank_current_N_delay(group)
      Implicit none
      Integer, optional, Intent(In) :: group
      Integer :: g
      g = 0
      if (present(group)) g = max(group, 0)
      Lowrank_current_N_delay = tuning_start%N_delay       ! also for a group without a record yet
      if (.not. allocated(tuning)) return
      if (g <= ubound(tuning,1)) Lowrank_current_N_delay = tuning(g)%N_delay
   end function Lowrank_current_N_delay

!--------------------------------------------------------------------
!> @brief
!> Index in tuning of a walker group, given by the logical_id of its first walker (default and a view without
!> identity: 0). The first call of a group adds its record.
!--------------------------------------------------------------------
   integer function Tuning_index(group) result(g)
      Implicit none
      Integer, optional, Intent(In) :: group
      type(tuning_t), allocatable :: grown(:)
      g = 0
      if (present(group)) g = max(group, 0)
      if (allocated(tuning)) then
         if (g <= ubound(tuning,1)) return
      endif
      allocate (grown(0:g))
      grown = tuning_start
      if (allocated(tuning)) grown(0:ubound(tuning,1)) = tuning
      call move_alloc(grown, tuning)
   end function Tuning_index

!--------------------------------------------------------------------
!> @brief
!> Sets the N_delay in use. Requires a flushed state (no accepted vertex pending) and
!> 1 <= n <= the N_delay the arrays were sized for at Lowrank_init (fixed N_delay: itself; N_delay = 0:
!> n0; N_delay = -1: the largest timing candidate); terminates otherwise. No reallocation.
!> group: as in Lowrank_current_N_delay.
!--------------------------------------------------------------------
   subroutine Lowrank_set_N_delay(n, group)
      Implicit none
      Integer, Intent(In) :: n
      Integer, optional, Intent(In) :: group
      Integer :: g
      if (lr_scheme == SCHEME_STANDARD) then
         Write(error_unit,'(A)') ' Lowrank_set_N_delay: no low-rank scheme active'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      if (n_pend > 0) then
         Write(error_unit,'(A,I0,A)') ' Lowrank_set_N_delay: ', n_pend, &
              &                        ' accepted vertices pending (G must be flushed first)'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      if (n < 1 .or. n > lr_N_delay_cap) then
         Write(error_unit,'(A,I0,A,I0,A)') ' Lowrank_set_N_delay: N_delay = ', n, &
              &                             ' outside 1 .. ', lr_N_delay_cap, ' (allocated capacity)'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      g = Tuning_index(group)
      tuning(g)%N_delay = n
   end subroutine Lowrank_set_N_delay

!--------------------------------------------------------------------
!> @brief
!> Timed automatic N_delay (N_delay = -1, module header): start of the sequential part of a
!> WRAPGRUP / WRAPGRDO call, i.e. after the hopping wrap (up) or the Global_tau moves (down), with G
!> flushed. In sweeps 2-3 it selects the candidate mod(i-1, ncand)+1 for the i-th call and starts the
!> clock. No-op otherwise (the whole timing machinery costs one logical test per slice call).
!--------------------------------------------------------------------
   subroutine Lowrank_tune_slice_begin(group)
      Implicit none
      Integer, optional, Intent(In) :: group
      Integer :: g
      g = Tuning_index(group)
      if (.not. tuning(g)%active) return
      tuning(g)%ncalls = tuning(g)%ncalls + 1
      tuning(g)%cur    = int(mod(tuning(g)%ncalls - 1_8, int(tune_ncand, 8))) + 1
      call Lowrank_set_N_delay(tune_cand(tuning(g)%cur), g)
      call system_clock(count=tuning(g)%t0)
   end subroutine Lowrank_tune_slice_begin

!--------------------------------------------------------------------
!> @brief
!> Timed automatic N_delay: end of the sequential part of a WRAPGRUP / WRAPGRDO call, after the
!> slice-end flush. Adds the wall time and the number of proposals of the call to its candidate, and
!> counts and acts on the sweeps (module header): sweep 1 completed starts the timing, sweep 3
!> completed decides (Tune_decide). No-op unless N_delay = -1.
!> @param [in] sweep_end
!> Logical
!> \verbatim
!>  True for the last slice call of a sweep (WRAPGRDO with NTAU = 1).
!> \endverbatim
!--------------------------------------------------------------------
   subroutine Lowrank_tune_slice_end(sweep_end, group)
      Implicit none
      Logical, Intent(In) :: sweep_end
      Integer, optional, Intent(In) :: group
      Integer (Kind=Kind(0_8)) :: t1, rate
      Integer :: g
      g = Tuning_index(group)
      associate (tune => tuning(g))
         if (tune%done) return
         if (tune%active .and. tune%cur > 0) then
            call system_clock(count=t1, count_rate=rate)
            tune%time(tune%cur) = tune%time(tune%cur) + real(t1 - tune%t0, kind(0.d0)) / real(rate, kind(0.d0))
            tune%cur = 0
         endif
         if (.not. sweep_end) return
         tune%sweeps = tune%sweeps + 1
         if (tune%sweeps == 1) tune%active = .true.   ! sweeps 2 and 3 are timed
         if (tune%sweeps < 3) return
      end associate
      call Tune_decide(g)
   end subroutine Lowrank_tune_slice_end

!--------------------------------------------------------------------
!> @brief
!> Decision of the timed automatic N_delay at the end of sweep 3: the candidate with the least wall
!> seconds per proposal if it beats the static n0 by more than 5 %, else n0 (also n0 if a candidate
!> had no proposal). MPI: sums over Group_Comm, group rank 0 decides, broadcast. Sets N_delay and
!> logs the line "Auto N_delay: candidates a b c: t_a t_b t_c s/proposal, chosen n" (ES10.3), or
!> "Auto N_delay: tuning skipped (no proposals), N_delay = n0".
!--------------------------------------------------------------------
   subroutine Tune_decide(g)
      Use Hamiltonian_main, only: Group_Comm
      Implicit none
      Integer, Intent(In) :: g   ! index in tuning
      Real (Kind=Kind(0.d0))   :: t(3), spp(3)
      Integer (Kind=Kind(0_8)) :: np(3)
      Integer :: k, i0, ich, unit_info
      Logical :: no_prop
      Character (len=256) :: line
      Character (len=16)  :: buf
      Real (Kind=Kind(0.d0))   :: x
      t  = tuning(g)%time
      np = tuning(g)%nprop
      do k = 1, 3
         call comm_reduce_sum(t(k),  Group_Comm)
         call comm_reduce_sum(np(k), Group_Comm)
      enddo
      i0 = 0
      do k = 1, tune_ncand
         if (tune_cand(k) == lr_n0) i0 = k
      enddo
      if (i0 == 0) then   ! n0 is always a candidate (Static_clamp(n0) = n0)
         Write(error_unit,'(A,I0)') ' Tune_decide: static N_delay not among the candidates, n0 = ', lr_n0
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      no_prop = any(np(1:tune_ncand) == 0_8)
      ich = i0
      spp = 0.d0
      if (.not. no_prop) then
         do k = 1, tune_ncand
            spp(k) = t(k) / real(np(k), kind(0.d0))
         enddo
         k = minloc(spp(1:tune_ncand), dim=1)
         if (spp(k) < TUNE_GAIN * spp(i0)) ich = k
      endif
      ! group rank 0 decides: the ranks of a group must agree on N_delay
      x = real(ich, kind(0.d0))
      call comm_bcast(x, Group_Comm)
      ich = nint(x)
      tuning(g)%active = .false.
      tuning(g)%done   = .true.
      tuning(g)%cur    = 0
      call Lowrank_set_N_delay(tune_cand(ich), g)

      if (no_prop) then
         write(line,'(A,I0)') 'Auto N_delay: tuning skipped (no proposals), N_delay = ', lr_n0
      else
         line = 'Auto N_delay: candidates'
         do k = 1, tune_ncand
            write(buf,'(I0)') tune_cand(k)
            line = trim(line) // ' ' // trim(buf)
         enddo
         line = trim(line) // ':'
         do k = 1, tune_ncand
            write(buf,'(ES10.3)') spp(k)
            line = trim(line) // ' ' // trim(adjustl(buf))
         enddo
         write(buf,'(I0)') tune_cand(ich)
         line = trim(line) // ' s/proposal, chosen ' // trim(buf)
      endif
      if (lr_print_info) then
         write(output_unit,'(A)') trim(line)
         Open(newunit=unit_info, file=lr_info_file, status="unknown", position="append")
         write(unit_info,'(A)') trim(line)
         close(unit_info)
      endif
   end subroutine Tune_decide






!--------------------------------------------------------------------
!> @brief
!> Releases the state and returns to the standard scheme. Safe to call when inactive;
!> Lowrank_init may be called again afterwards.
!--------------------------------------------------------------------
   subroutine Lowrank_finalize(counts)
      Implicit none
      Type(update_counts_t), intent(in), optional :: counts(:)
      Type(update_counts_t) :: total
      Character (len=200) :: line
      Integer :: unit_info
      if (lr_initialised) call Lowrank_assert_flushed("Lowrank_finalize")
      ! counts of the run (compare_schemes.py checks that the low-rank path was used, #93)
      if (lr_initialised .and. lr_print_info .and. lr_scheme /= SCHEME_STANDARD) then
         if (present(counts)) then
            total%proposals = sum(counts%proposals)
            total%accepted  = sum(counts%accepted)
            total%flushes   = sum(counts%flushes)
         endif
         write(line,'(A,I0,A,I0,A,I0)') 'Low-rank update counts (host path): proposals ', total%proposals, &
              & ', accepted ', total%accepted, ', flushes ', total%flushes
         Open(newunit=unit_info, file=lr_info_file, status="unknown", position="append")
         write(unit_info,'(A)') trim(line)
         close(unit_info)
      endif
      if (allocated(eligible)) deallocate (eligible)
      lr_initialised = .false.
      lr_scheme  = SCHEME_STANDARD
      if (allocated(tuning)) deallocate (tuning)
      tuning_start = tuning_t()
      N_cols_max = 0
      n_pend     = 0
      lr_n0          = 0
      lr_N_delay_cap = 0
      lr_print_info  = .false.
      lr_info_file   = "info"
      tune_ncand     = 0
      tune_cand      = 0
      lr_M = 0; lr_Ndim = 0; lr_N_FL_eff = 0
   end subroutine Lowrank_finalize

!--------------------------------------------------------------------
!> @brief
!> True after Lowrank_init (for every scheme, "standard" included) until Lowrank_finalize.
!> Used by WRAPGRUP/WRAPGRDO to initialise lazily on their first call.
!--------------------------------------------------------------------
   logical function Lowrank_initialised()
      Implicit none
      Lowrank_initialised = lr_initialised
   end function Lowrank_initialised

!--------------------------------------------------------------------
!> @brief
!> True iff a non-standard (delayed or submatrix) scheme is active.
!--------------------------------------------------------------------
   logical function Lowrank_active()
      Implicit none
      Lowrank_active = (lr_scheme /= SCHEME_STANDARD)
   end function Lowrank_active

!--------------------------------------------------------------------
!> @brief
!> True iff a low-rank scheme is active and vertex n_op is eligible for it (support <= N_P_LIM
!> in every flavour, both schemes).
!> @param [in] n_op
!> Integer
!> \verbatim
!>  Operator (vertex) number, 1..size(Op_V,1)
!> \endverbatim
!--------------------------------------------------------------------
   logical function Lowrank_eligible(n_op)
      Implicit none
      Integer, Intent(In) :: n_op
      if (lr_scheme == SCHEME_STANDARD) then
         Lowrank_eligible = .false.
      else
         Lowrank_eligible = eligible(n_op)
      endif
   end function Lowrank_eligible

!--------------------------------------------------------------------
!> @brief
!> Number of accepted vertices pending since the last flush (0 for the standard scheme).
!--------------------------------------------------------------------
   integer function Lowrank_pending(state)
      Type(lowrank_state_t), optional, intent(in) :: state
      Lowrank_pending = n_pend
      if (present(state)) Lowrank_pending = state%n_pend
   end function Lowrank_pending

!--------------------------------------------------------------------
!> @brief
!> For the unit tests: the largest pending rank of any computed flavour right after the append of the
!> last Lowrank_accept, before its capacity flush (never above max(N_delay, r)); 0 before the first accept.
!--------------------------------------------------------------------
   integer function Lowrank_max_pending_cols(state)
      Type(lowrank_state_t), intent(in) :: state
      Lowrank_max_pending_cols = state%last_accept_cols
   end function Lowrank_max_pending_cols

!--------------------------------------------------------------------
!> @brief
!> Terminates if accepted vertices are still pending, i.e. if G is not the full Green function.
!> @param [in] where
!> Character
!> \verbatim
!>  Name of the calling site, written to error_unit.
!> \endverbatim
!--------------------------------------------------------------------
   subroutine Lowrank_assert_flushed(where, state)
      Implicit none
      Type(lowrank_state_t), optional, intent(in) :: state
      Character (len=*), Intent(In) :: where
      if (Lowrank_pending(state) > 0) then
         Write(error_unit,'(A,A,A,I0,A)') ' Lowrank_assert_flushed: ', trim(where), ': ', Lowrank_pending(state), &
              &                            ' accepted vertices pending (G not flushed)'
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
   end subroutine Lowrank_assert_flushed

   ! Each walker allocates its own arrays once per layout, even if a test
   ! reinitialises the scheme with the same model dimensions.
   subroutine Prepare_pending(state)
      Type(lowrank_state_t), intent(inout) :: state
      call Lowrank_assert_flushed("Prepare_pending", state)
      call Allocate_pending(state)
   end subroutine Prepare_pending

   ! INTENT(OUT) releases the previous layout and restores all component
   ! defaults, including the per-walker work counts, after the flush check.
   subroutine Allocate_pending(state)
      Use Hamiltonian_main, only: Ndim, N_FL_eff
      Type(lowrank_state_t), intent(out) :: state
      state%generation = generation
      ! Per computed flavour state
      allocate (state%n_cols(N_FL_eff))
      state%n_cols = 0
      state%n_pend = 0
      allocate (state%prop_r(N_FL_eff), state%prop_Delta(N_P_LIM, N_FL_eff), state%prop_Mat(N_P_LIM, N_P_LIM, N_FL_eff))
      allocate (state%prop_d(N_FL_eff), state%prop_Gpp(N_P_LIM, N_P_LIM, N_FL_eff))
      state%prop_Gpp   = czero
      state%prop_r     = 0
      state%prop_Delta = czero
      state%prop_Mat   = czero
      state%prop_d     = cone
      state%prop_valid = .false.
      select case (lr_scheme)
      case (SCHEME_DELAYED)
         allocate (state%X(Ndim, N_cols_max, N_FL_eff), state%Y(Ndim, N_cols_max, N_FL_eff))
         allocate (state%Xg(N_P_LIM, N_cols_max), state%Yg(N_P_LIM, N_cols_max), state%Tg(N_P_LIM, N_cols_max))
         allocate (state%Cd(Ndim, N_P_LIM))
         state%X = czero
         state%Y = czero
      case (SCHEME_SUBMATRIX)
         allocate (state%S(N_cols_max, N_FL_eff), state%slot(Ndim, N_FL_eff))
         allocate (state%Msub(N_cols_max, N_cols_max, N_FL_eff))
         allocate (state%prop_W(N_cols_max, N_P_LIM, N_FL_eff), state%prop_GPS(N_P_LIM, N_cols_max, N_FL_eff))
         allocate (state%Xg(N_P_LIM, N_cols_max), state%Tg(N_P_LIM, N_cols_max))
         allocate (state%Mc(N_cols_max, N_P_LIM), state%Tc(N_cols_max, N_P_LIM))
         allocate (state%Aw(N_cols_max, N_P_LIM), state%Ak(N_cols_max, N_P_LIM), state%Bt(N_P_LIM, N_cols_max))
         allocate (state%Tb(N_P_LIM, N_cols_max))
         allocate (state%Cw(Ndim, N_cols_max), state%Rw(N_cols_max, Ndim), state%Mw(N_cols_max, Ndim))
         state%S    = 0
         state%slot = 0
         state%Msub = czero
      end select
   end subroutine Allocate_pending

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Fermionic ratio of the proposal nsigma%f(n_op,nt) -> Hs_new for an eligible vertex,
!> without random numbers and without changing G.
!> @details
!> The scalar expressions and their order are those of Upgrade2: per computed flavour,
!> r = Op_V(n_op,nf)%N_non_zero, Delta_m = e^{Z1 E_m} - 1 and Upgrade2's loop
!> Mat(n,m) = - Delta_m G(P_n,P_m) + delta_nm e^{Z1 E_m}, i.e. Mat = I + (I - G_PP) Delta, with the
!> determinant branches of Upgrade2 (r = 0: 1; r = 1: Mat(1,1); r = 2: the s1/s2 form; r > 2: Det on
!> a copy, since Det factorises in place). The only difference is that G_PP is the block of the
!> current G:
!>  *  delayed  : G_PP = G0(P_a,P_a) - X(P_a,1:j) Y(P_a,1:j)^T  (O(r^2 j))
!>  *  submatrix: (any P_a, sites in S or not) W = M (J - G0(S,P_a)) (ZGEMM k x r x k;
!>                J = E_S^T E_{P_a}, columns zero for sites not in S), G_PP = G0(P_a,P_a) - G0(P_a,S) W
!>                (ZGEMM r x r x k), O(k^2 r). W and G0(P_a,S) are cached for Lowrank_accept. No flush:
!>                a site already pending needs nothing special.
!> r, Delta, Mat and d = det(Mat) are cached per computed flavour for Lowrank_accept.
!> @param [in] GR(Ndim,Ndim,N_FL)
!> Complex
!> \verbatim
!>  G0, the flushed part of the Green function.
!> \endverbatim
!> @param [in] n_op, nt
!> Integer
!> \verbatim
!>  Vertex and time slice. nsigma%f(n_op,nt) holds the old field.
!> \endverbatim
!> @param [in] Hs_new
!> Complex
!> \verbatim
!>  Proposed field.
!> \endverbatim
!> @param [out] Ratiotot
!> Complex
!> \verbatim
!>  (Prod_nf R_nf)^N_SUN * Gama(Hs_new)/Gama(old), as Upgrade2 before the mode branch.
!> \endverbatim
!--------------------------------------------------------------------
   subroutine Lowrank_propose(state, nsigma, GR, n_op, nt, Hs_new, Ratiotot)
     Use Fields_mod, only: Fields

      Use Hamiltonian_main, only: Op_V, ham, Ndim, N_FL, N_FL_eff, Calc_Fl_map, N_SUN, &
           &                      reconstruction_needed
      Use Fields_mod, only: Fields
      Use MyMats, only: Det
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

     Type(Fields), intent(in) :: nsigma
      Complex (Kind=Kind(0.d0)), Intent(In)    :: GR(Ndim,Ndim,N_FL)
      Integer,                   Intent(In)    :: n_op, nt
      Complex (Kind=Kind(0.d0)), Intent(In)    :: Hs_new
      Complex (Kind=Kind(0.d0)), Intent(Out)   :: Ratiotot

      Type (Fields)             :: nsigma_new
      Complex (Kind=Kind(0.d0)) :: Ratio(N_FL), Z1, Z, D_mat, myexp, g_loc, s1, s2
      Complex (Kind=Kind(0.d0)) :: Gb(N_P_LIM,N_P_LIM)
      Complex (Kind=Kind(0.d0)), allocatable :: Matd(:,:)
      Integer                   :: nf, nf_eff, j, m, n, r, op_dim
      Logical                   :: correct_Gpp

      ! The layout is fixed at Lowrank_init; a change of Op_V, Ndim or N_FL_eff needs a re-init
      if (size(Op_V,1) /= lr_M .or. Ndim /= lr_Ndim .or. N_FL_eff /= lr_N_FL_eff) then
         Write(error_unit,'(A,3(1X,I0),A,3(1X,I0))') &
              & ' Lowrank_propose: (size(Op_V,1), Ndim, N_FL_eff) changed since Lowrank_init:', &
              & size(Op_V,1), Ndim, N_FL_eff, '; at init:', lr_M, lr_Ndim, lr_N_FL_eff
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif

      if (.not. Lowrank_eligible(n_op)) then
         Write(error_unit,'(A,I0)') ' Lowrank_propose: vertex not eligible, n_op = ', n_op
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif

      if (state%generation /= generation) call Prepare_pending(state)
      Call nsigma_new%make(1,1)

      ! Workspace of Det (r > 2), sized as Upgrade2's Mat: the largest N_non_zero of the computed flavours
      op_dim = Op_V(n_op,Calc_Fl_map(1))%N_non_zero
      Do nf_eff = 2,N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         if (op_dim < Op_V(n_op,nf)%N_non_zero) op_dim = Op_V(n_op,nf)%N_non_zero
      Enddo
      if (op_dim > 2) allocate (Matd(op_dim,op_dim))

      ! Same expressions and order as Upgrade2
      nf = 1
      nsigma_new%f(1,1)  = Hs_new
      nsigma_new%local_type(1)    = Op_V(n_op,nf)%Type
      Do nf_eff = 1,N_FL_eff
         nf = Calc_Fl_map(nf_eff)
         g_loc = Op_V(n_op,nf)%g
         if (Op_V(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
         Z1 = g_loc * ( nsigma_new%Phi(1,1) -  nsigma%Phi(n_op,nt) )
         r = Op_V(n_op,nf)%N_non_zero
         state%prop_r(nf_eff) = r
         j = state%n_cols(nf_eff)

         ! G_PP: the r x r block of the current G on the active sites P(1:r)
         select case (lr_scheme)
         case (SCHEME_DELAYED)
            ! G_PP = G0(P_a,P_a) - X(P_a,1:j) Y(P_a,1:j)^T  (no complex BLAS functions)
            correct_Gpp = (j > 0)
            do m = 1, r
               do n = 1, r
                  Gb(n,m) = GR(Op_V(n_op,nf)%P(n), Op_V(n_op,nf)%P(m), nf)
                  if (correct_Gpp) Gb(n,m) = Gb(n,m) - &
                       & sum( state%X(Op_V(n_op,nf)%P(n),1:j,nf_eff) * state%Y(Op_V(n_op,nf)%P(m),1:j,nf_eff) )
               enddo
            enddo
         case (SCHEME_SUBMATRIX)
            call Submatrix_Gpp(state, GR, n_op, nf, nf_eff, r, Gb)
         end select
         state%prop_Gpp(1:r,1:r,nf_eff) = Gb(1:r,1:r)       ! for the rank r >= 2 accept (Accept_xtri)

         ! Mat = I + (I - G_PP) Delta, Upgrade2's loop
         Do m = 1,r
            myexp = exp( Z1* Op_V(n_op,nf)%E(m) )
            Z = myexp - 1.d0
            state%prop_Delta(m,nf_eff) = Z
            do n = 1,r
               state%prop_Mat(n,m,nf_eff) = - Z * Gb(n,m)
            Enddo
            state%prop_Mat(m,m,nf_eff) = myexp + state%prop_Mat(m,m,nf_eff)
         Enddo
         ! det(Mat), Upgrade2's branches
         If (r == 0 ) then
            D_mat = 1.0d0
         elseIf (r == 1 ) then
            D_mat = state%prop_Mat(1,1,nf_eff)
         elseif (r == 2 ) then
            s1 = state%prop_Mat(1,1,nf_eff)*state%prop_Mat(2,2,nf_eff)
            s2 = state%prop_Mat(2,1,nf_eff)*state%prop_Mat(1,2,nf_eff)
            If (Abs(s1) > Abs(s2)) then
               D_mat = s1*(1.D0 - s2/s1)
            else
               D_mat = s2*(s1/s2 - 1.D0)
            Endif
         else
            ! Det factorises its argument in place: pass a copy
            Matd(1:r,1:r) = state%prop_Mat(1:r,1:r,nf_eff)
            D_mat = Det(Matd,r)
         endif
         state%prop_d(nf_eff) = D_mat
         Ratio(nf) =  D_Mat * exp( Z1*Op_V(n_op,nf)%alpha )
      Enddo
      if (allocated(Matd)) deallocate (Matd)

      ! Fill the non-calculated flavours, as Upgrade2
      if (reconstruction_needed) call ham%weight_reconstruction(nsigma, Ratio)

      Ratiotot = Product(Ratio)
      nf = 1
      Ratiotot = (Ratiotot**dble(N_SUN)) * nsigma_new%Gama(1,1)/nsigma%Gama(n_op,nt)

      Call nsigma_new%clear()

      state%prop_valid = .true.
      state%prop_n_op  = n_op
      state%prop_nt    = nt
      state%prop_Hs    = Hs_new

   end subroutine Lowrank_propose

!--------------------------------------------------------------------
!> @brief
!> Submatrix only: the r x r block Gb = G(P_a,P_a) of the
!> current G of flavour nf (computed index nf_eff, P_a = Op_V(n_op,nf)%P(1:r)),
!>   G_PP = G0(P_a,P_a) - G0(P_a,S) W,   W = M (J - G0(S,P_a))     (O(k^2 r), k = n_cols(nf_eff)),
!> with J = E_S^T E_{P_a} (columns zero for sites not in S). W and G0(P_a,S) are cached in prop_W,
!> prop_GPS for Lowrank_accept. GR is only read.
!--------------------------------------------------------------------
   subroutine Submatrix_Gpp(state, GR, n_op, nf, nf_eff, r, Gb)

      Use Hamiltonian_main, only: Op_V, Ndim, N_FL
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

      Complex (Kind=Kind(0.d0)), Intent(In)  :: GR(Ndim,Ndim,N_FL)
      Integer,                   Intent(In)  :: n_op, nf, nf_eff, r
      Complex (Kind=Kind(0.d0)), Intent(Out) :: Gb(N_P_LIM,N_P_LIM)

      Integer :: m, n, i, p, j

      j = state%n_cols(nf_eff)
      do m = 1, r
         do n = 1, r
            Gb(n,m) = GR(Op_V(n_op,nf)%P(n), Op_V(n_op,nf)%P(m), nf)
         enddo
      enddo
      if (j == 0 .or. r == 0) return
      ! Rw(1:k,1:r) = G0(S,P_a) (workspace of the flush), prop_GPS(1:r,1:k) = G0(P_a,S)
      do m = 1, r
         p = Op_V(n_op,nf)%P(m)
         do i = 1, j
            state%Rw(i,m) = GR(state%S(i,nf_eff),p,nf)
         enddo
         do i = 1, j
            state%prop_GPS(m,i,nf_eff) = GR(p,state%S(i,nf_eff),nf)
         enddo
      enddo
      ! W = - M G0(S,P_a) + M J   (M J: column slot(P_m) of M, if P_m is pending)
      call la_zgemm('N', 'N', j, r, j, cmone, state%Msub(1,1,nf_eff), N_cols_max, state%Rw, N_cols_max, &
           &     czero, state%prop_W(1,1,nf_eff), N_cols_max)
      do m = 1, r
         i = state%slot(Op_V(n_op,nf)%P(m), nf_eff)
         if (i /= 0) state%prop_W(1:j,m,nf_eff) = state%prop_W(1:j,m,nf_eff) + state%Msub(1:j,i,nf_eff)
      enddo
      ! G_PP = G0(P_a,P_a) - G0(P_a,S) W
      call la_zgemm('N', 'N', r, r, j, cmone, state%prop_GPS(1,1,nf_eff), N_P_LIM, state%prop_W(1,1,nf_eff), N_cols_max, &
           &     cone, Gb, N_P_LIM)

   end subroutine Submatrix_Gpp

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Accepts the proposal evaluated by the preceding Lowrank_propose(GR, n_op, nt, Hs_new, .).
!> @details
!>  *  delayed: per computed flavour with r = N_non_zero
!>     and at least one Delta_m /= 0 (otherwise the flavour gets no columns), P_a = P(1:r),
!>     j = n_cols:
!>       C  = G0(:,P_a) - X(:,1:j) Y(P_a,1:j)^T          (ZGEMM, Ndim x r)
!>       Rw = G0(P_a,:) - X(P_a,1:j) Y(:,1:j)^T          (ZGEMM, r x Ndim)
!>       X(:,j+1:j+r) = C X_r,  Y(:,j+1:j+r) = V Tri,  V = (E_P^T - Rw)^T
!>     with X_r, Tri (r x r) from Accept_xtri, i.e. Upgrade2's grouping G' = G - (G(:,P_a) X_r) (V Tri)^T
!>     on the current G (X_r Tri^T = Delta Mat^{-1}; the Woodbury product loses precision, G11). r = 1 uses project 1's
!>     in-place sequence (ZCOPY, 2 x ZGEMV, ZSCAL with Delta/d), the same algebra. Capacity: if a
!>     flavour has p = j > 0 pending columns and p + r > N_delay, G is flushed first.
!>  *  submatrix, per computed flavour with at least one
!>     Delta_m /= 0 (otherwise nothing): pad S with the active sites P_a not yet in S (zero rows
!>     and columns of M; k -> k'), then on S', with J = E_S'^T E_{P_a} and W, G0(P_a,S) from
!>     Lowrank_propose:
!>       a   = J - M~ (J - G0(S',P_a)) = J - [W; 0]                 (k' x r)
!>       b^T = J^T + G0(P_a,S') M~      = J^T + [G0(P_a,S) M, 0]     (r x k', ZGEMM)
!>       M   <- M~ + (a X_r) (Tri^T b^T)                            (3 x ZGEMM, O(k'^2 r))
!>     with X_r, Tri from Accept_xtri (r = 1: M~ + (a Delta/d) b^T). One formula for disjoint,
!>     overlapping and repeated sites. Capacity: if a flavour has p = k > 0 pending sites and
!>     p + r' > N_delay (r' = active sites not yet in S), G is flushed first (then k = 0: a = J, b = J);
!>     N_delay is replaced by min(N_delay, K_ND) if this vertex or the current block has a non-diagonal
!>     update (accuracy guard, module header).
!> Then nsigma%f(n_op,nt) = Hs_new; G is flushed when a flavour's pending rank reaches N_delay
!> (or, delayed, the capacity N_cols_max), so a column overflow cannot occur.
!> @param [inout] GR(Ndim,Ndim,N_FL)
!> Complex
!> \verbatim
!>  G0. Modified only by the flushes (capacity).
!> \endverbatim
!> @param [in] n_op, nt, Hs_new
!> \verbatim
!>  Must be those of the preceding Lowrank_propose.
!> \endverbatim
!> @param [in] group  Integer, optional (default 0): the walker group whose N_delay applies (Lowrank_current_N_delay)
!--------------------------------------------------------------------
   subroutine Lowrank_accept(state, nsigma, GR, n_op, nt, Hs_new, group)
     Use Fields_mod, only: Fields

      Use Hamiltonian_main, only: Op_V, Ndim, N_FL, N_FL_eff, Calc_Fl_map
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

     Type(Fields), intent(inout) :: nsigma
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: GR(Ndim,Ndim,N_FL)
      Integer,                   Intent(In)    :: n_op, nt
      Complex (Kind=Kind(0.d0)), Intent(In)    :: Hs_new
      Integer, optional,         Intent(In)    :: group

      Complex (Kind=Kind(0.d0)) :: z
      Complex (Kind=Kind(0.d0)) :: K(N_P_LIM,N_P_LIM), Xm(N_P_LIM,N_P_LIM), Tm(N_P_LIM,N_P_LIM)
      Integer                   :: nf, nf_eff, p, j, r, m, ncap, kp
      Logical                   :: nd_here
      Integer                   :: r_add(lr_N_FL_eff)
      Logical                   :: direct(lr_N_FL_eff)

      if (.not. Lowrank_eligible(n_op)) then
         Write(error_unit,'(A,I0)') ' Lowrank_accept: vertex not eligible, n_op = ', n_op
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      state%counts%accepted = state%counts%accepted + 1
      if (state%generation /= generation .or. .not. state%prop_valid .or. state%prop_n_op /= n_op .or. state%prop_nt /= nt .or. state%prop_Hs /= Hs_new) then
         Write(error_unit,'(A,I0,A,I0)') ' Lowrank_accept: no matching Lowrank_propose for n_op = ', &
              &                          n_op, ', nt = ', nt
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif

      ! Pending rank added per computed flavour: delayed r columns, submatrix the active sites not yet
      ! in S; none if every Delta_m of the flavour vanishes
      Do nf_eff = 1,N_FL_eff
         r_add(nf_eff) = state%prop_r(nf_eff)
         if (r_add(nf_eff) > 0) then
            if (all(state%prop_Delta(1:r_add(nf_eff),nf_eff) == czero)) r_add(nf_eff) = 0
         endif
         if (lr_scheme == SCHEME_SUBMATRIX .and. r_add(nf_eff) > 0) then
            nf = Calc_Fl_map(nf_eff)
            r_add(nf_eff) = count(state%slot(Op_V(n_op,nf)%P(1:state%prop_r(nf_eff)), nf_eff) == 0)
         endif
      Enddo
      ! Capacity: flush first if a flavour with pending rank p > 0 would exceed N_delay (delayed:
      ! or the allocated capacity). The proposal cache stays valid: G itself does not change (submatrix:
      ! after a flush k = 0, and the cached W, G0(P_a,S) are not used).
      ! nd_here: this accept updates a non-diagonal flavour (computed in every mode, see below)
      nd_here = .false.
      Do nf_eff = 1,N_FL_eff
         r = state%prop_r(nf_eff)
         if (r == 0) cycle
         if (all(state%prop_Delta(1:r,nf_eff) == czero)) cycle      ! no update in this flavour
         if (.not. Op_V(n_op,Calc_Fl_map(nf_eff))%diag) nd_here = .true.
      Enddo
      call Accept_capacity(state, nd_here, Lowrank_current_N_delay(group), ncap)
      if (any(state%n_cols > 0 .and. state%n_cols + r_add > ncap)) call Lowrank_flush(state, GR)
      if (nd_here .and. lr_scheme == SCHEME_SUBMATRIX) state%blk_nondiag = .true.


      select case (lr_scheme)
      case (SCHEME_DELAYED)
         Do nf_eff = 1,N_FL_eff
            r = r_add(nf_eff)
            if (r == 0) cycle
            nf = Calc_Fl_map(nf_eff)
            j  = state%n_cols(nf_eff)
            if (j + r > N_cols_max) then
               Write(error_unit,'(A,I0)') ' Lowrank_accept: column overflow, N_cols_max = ', N_cols_max
               CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
            endif
            if (r == 1) then
               ! Rank 1: project 1's validated Sherman-Morrison sequence, in place (p = P(1), z = Delta/d)
               p = Op_V(n_op,nf)%P(1)
               z = state%prop_Delta(1,nf_eff)/state%prop_d(nf_eff)
               ! X(:,j+1) <- c = G0(:,p) - X(:,1:j) Y(p,1:j)^T
               call la_zcopy(Ndim, GR(1,p,nf), 1, state%X(1,j+1,nf_eff), 1)
               ! Y(:,j+1) <- r = G0(p,:)^T - Y(:,1:j) X(p,1:j)^T   (rows: increment Ndim)
               call la_zcopy(Ndim, GR(p,1,nf), Ndim, state%Y(1,j+1,nf_eff), 1)
               if (j > 0) then
                  ! (X / Y appear as the matrix and as the output vector: disjoint columns 1:j and j+1)
                  call la_zgemv('N', Ndim, j, cmone, state%X(1,1,nf_eff), Ndim, state%Y(p,1,nf_eff), Ndim, cone, state%X(1,j+1,nf_eff), 1)
                  call la_zgemv('N', Ndim, j, cmone, state%Y(1,1,nf_eff), Ndim, state%X(p,1,nf_eff), Ndim, cone, state%Y(1,j+1,nf_eff), 1)
               endif
               ! X(:,j+1) = (Delta/d) c,  Y(:,j+1) = e_p - r
               call la_zscal(Ndim, z, state%X(1,j+1,nf_eff), 1)
               state%Y(:,j+1,nf_eff) = - state%Y(:,j+1,nf_eff)
               state%Y(p,j+1,nf_eff) = state%Y(p,j+1,nf_eff) + 1.d0
               state%n_cols(nf_eff) = j + 1
               cycle
            endif
            ! Rank r >= 2. Cd = C = G0(:,P_a),  Y(:,j+m) = - G0(P_m,:)^T
            do m = 1, r
               p = Op_V(n_op,nf)%P(m)
               call la_zcopy(Ndim, GR(1,p,nf), 1, state%Cd(1,m), 1)
               state%Y(:,j+m,nf_eff) = - GR(p,:,nf)
            enddo
            if (j > 0) then
               ! rows P_a of the old columns
               do m = 1, r
                  p = Op_V(n_op,nf)%P(m)
                  state%Xg(m,1:j) = state%X(p,1:j,nf_eff)
                  state%Yg(m,1:j) = state%Y(p,1:j,nf_eff)
               enddo
               ! C = G0(:,P_a) - X(:,1:j) Y(P_a,1:j)^T,  Y(:,j+1:j+r) = - Rw^T = - G0(P_a,:)^T + Y(:,1:j) X(P_a,1:j)^T
               ! (the second call passes Y as A, columns 1:j, and as C, columns j+1:j+r: disjoint storage, fine
               ! for the external BLAS, which has no explicit interface)
               call la_zgemm('N', 'T', Ndim, r, j, cmone, state%X(1,1,nf_eff), Ndim, state%Yg, N_P_LIM, cone, state%Cd, Ndim)
               call la_zgemm('N', 'T', Ndim, r, j, cone,  state%Y(1,1,nf_eff), Ndim, state%Xg, N_P_LIM, cone, state%Y(1,j+1,nf_eff), Ndim)
            endif
            ! Y(:,j+m) = e_{P_m} - Rw(m,:)^T
            do m = 1, r
               p = Op_V(n_op,nf)%P(m)
               state%Y(p,j+m,nf_eff) = state%Y(p,j+m,nf_eff) + 1.d0
            enddo
            ! Upgrade2's grouping (G11, as G10 on the GPU line): G' = G - (C X) (V Tri)^T with X, Tri from
            ! Accept_xtri, not the Woodbury form (C Delta Mat^{-1}) V^T, which loses ~30x precision for the
            ! non-diagonal rank-r vertices of Spin_Peierls. Y(:,j+1:j+r) holds V.
            call Accept_xtri(r, state%prop_Gpp(1:r,1:r,nf_eff), state%prop_Delta(1:r,nf_eff), Xm(1:r,1:r), Tm(1:r,1:r))
            ! X(:,j+1:j+r) = C X
            call la_zgemm('N', 'N', Ndim, r, r, cone, state%Cd, Ndim, Xm, N_P_LIM, czero, state%X(1,j+1,nf_eff), Ndim)
            ! Y(:,j+1:j+r) = V Tri  (Cd, no longer needed, holds V)
            state%Cd(:,1:r) = state%Y(:,j+1:j+r,nf_eff)
            call la_zgemm('N', 'N', Ndim, r, r, cone, state%Cd, Ndim, Tm, N_P_LIM, czero, state%Y(1,j+1,nf_eff), Ndim)
            state%n_cols(nf_eff) = j + r
         Enddo
      case (SCHEME_SUBMATRIX)
         ! A non-diagonal rank r >= 2 update loses up to ~25x in Precision Green in the M representation
         ! (G11): flush, then apply it to G directly in Upgrade2's grouping, as the standard update does
         direct = .false.
         Do nf_eff = 1,N_FL_eff
            r = state%prop_r(nf_eff)
            if (r < 2) cycle
            if (all(state%prop_Delta(1:r,nf_eff) == czero)) cycle
            if (.not. Op_V(n_op,Calc_Fl_map(nf_eff))%diag) direct(nf_eff) = .true.
         Enddo
         if (any(direct) .and. any(state%n_cols > 0)) call Lowrank_flush(state, GR)
         Do nf_eff = 1,N_FL_eff
            r = state%prop_r(nf_eff)
            if (r == 0) cycle
            if (all(state%prop_Delta(1:r,nf_eff) == czero)) cycle      ! no padding, no change
            nf = Calc_Fl_map(nf_eff)
            if (direct(nf_eff)) then
               call Accept_direct(GR(:,:,nf), n_op, nf, r, state%prop_Delta(1:r,nf_eff))
               cycle
            endif
            j  = state%n_cols(nf_eff)                                   ! k (0 after a capacity flush)
            ! Pad S with the active sites not yet pending: zero rows / columns of M (exact)
            kp = j
            do m = 1, r
               p = Op_V(n_op,nf)%P(m)
               if (state%slot(p,nf_eff) == 0) then
                  call Submatrix_pad(state, nf_eff, p, kp)
               endif
            enddo
            ! a = J - [W; 0] (k' x r),  b^T = J^T + [G0(P_a,S) M, 0] (r x k')
            state%Aw(1:kp,1:r) = czero
            state%Bt(1:r,1:kp) = czero
            if (j > 0) then
               state%Aw(1:j,1:r) = - state%prop_W(1:j,1:r,nf_eff)
               call la_zgemm('N', 'N', r, j, j, cone, state%prop_GPS(1,1,nf_eff), N_P_LIM, state%Msub(1,1,nf_eff), N_cols_max, &
                    &     czero, state%Bt, N_P_LIM)
            endif
            do m = 1, r
               p = state%slot(Op_V(n_op,nf)%P(m), nf_eff)
               state%Aw(p,m) = state%Aw(p,m) + cone
               state%Bt(m,p) = state%Bt(m,p) + cone
            enddo
            if (r == 1) then
               ! M <- M~ + (a K) b^T with K = Delta/d
               K(1,1) = state%prop_Delta(1,nf_eff)/state%prop_d(nf_eff)
               call la_zgemm('N', 'N', kp, r, r, cone, state%Aw, N_cols_max, K, N_P_LIM, czero, state%Ak, N_cols_max)
               call la_zgemm('N', 'N', kp, kp, r, cone, state%Ak, N_cols_max, state%Bt, N_P_LIM, cone, state%Msub(1,1,nf_eff), N_cols_max)
            else
               ! Upgrade2's grouping (G11): M <- M~ + (a X) (Tri^T b^T) instead of (a Delta Mat^{-1}) b^T
               call Accept_xtri(r, state%prop_Gpp(1:r,1:r,nf_eff), state%prop_Delta(1:r,nf_eff), Xm(1:r,1:r), Tm(1:r,1:r))
               call la_zgemm('N', 'N', kp, r, r, cone, state%Aw, N_cols_max, Xm, N_P_LIM, czero, state%Ak, N_cols_max)
               call la_zgemm('T', 'N', r, kp, r, cone, Tm, N_P_LIM, state%Bt, N_P_LIM, czero, state%Tb, N_P_LIM)
               call la_zgemm('N', 'N', kp, kp, r, cone, state%Ak, N_cols_max, state%Tb, N_P_LIM, cone, state%Msub(1,1,nf_eff), N_cols_max)
            endif
            state%n_cols(nf_eff) = kp
         Enddo
      end select
      state%prop_valid = .false.

      ! Flip the field
      nsigma%f(n_op,nt) = Hs_new

      n_pend = n_pend + 1
      state%n_pend = state%n_pend + 1
      state%last_accept_cols = maxval(state%n_cols)
      ! Flush when a flavour's pending rank reaches N_delay (delayed: or the capacity)
      if (maxval(state%n_cols) >= ncap) call Lowrank_flush(state, GR)

   end subroutine Lowrank_accept

!--------------------------------------------------------------------
!> @brief
!> Capacity of an accept in the current representation lr_scheme: delayed min(N_delay, N_cols_max);
!> submatrix N_delay, or min(N_delay, K_ND) if this accept (nd_here) or the current block (blk_nondiag)
!> has non-diagonal content (accuracy guard).
!--------------------------------------------------------------------
   subroutine Accept_capacity(state, nd_here, N_delay, ncap)
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state
      Logical, Intent(In)  :: nd_here
      Integer, Intent(In)  :: N_delay
      Integer, Intent(Out) :: ncap
      if (lr_scheme == SCHEME_SUBMATRIX) then
         ncap = N_delay
         if (nd_here .or. state%blk_nondiag) ncap = min(N_delay, K_ND)
      else
         ncap = min(N_delay, N_cols_max)
      endif
   end subroutine Accept_capacity

!--------------------------------------------------------------------
!> @brief
!> A group of nw >= 1 walkers: one view per walker, each with its update state. distinct = .true. (the slice bracket,
!> not every vertex): no two walkers share an update state, i.e. pending corrections cannot mix.
!--------------------------------------------------------------------
   subroutine Require_group(lanes, nw, distinct)
      Use field_state_mod, only: field_view_t
      Type(field_view_t), intent(in) :: lanes(:)
      Integer, intent(in) :: nw
      Logical, intent(in) :: distinct
      Integer :: w, prior
      if (nw < 1 .or. size(lanes) /= nw) call Refuse('one view per walker')
      do w = 1, nw
         if (.not. associated(lanes(w)%updates)) call Refuse('update state for every walker')
         if (.not. distinct) cycle
         do prior = 1, w - 1
            if (associated(lanes(w)%updates, lanes(prior)%updates)) call Refuse('a separate update state for every walker')
         enddo
      enddo
   contains
      subroutine Refuse(what)
         Character (len=*), intent(in) :: what
         write(error_unit,'(2A)') ' Low-rank update of a walker group requires ', what
         call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      end subroutine Refuse
   end subroutine Require_group

!--------------------------------------------------------------------
!> @brief
!> Variants delayed, submatrix and auto of the slot local_update, operation wrap: the wrap of vertex n_op (host
!> Op_Wrapup / Op_Wrapdo, Upgrade_wrap_host) and Lowrank_wrap_hook for the pending state. A vertex that is not
!> eligible or must see the explicit G (explicit_g) is flushed first and gets no hook. Per walker of the group.
!--------------------------------------------------------------------
   subroutine Lowrank_wrap_slot(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
      Use field_state_mod, only: field_view_t
      Implicit none
      Type(field_view_t), intent(in) :: lanes(:)
      Integer, Intent(In) :: n, nfl, nw, n_op, nt, wkind, dir
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: G(n, n, nfl, nw)
      Complex (Kind=Kind(0.d0)), Intent(In) :: field(nw)
      Logical, Intent(In) :: explicit_g
      Logical :: lr
      Integer :: w
      call Require_group(lanes, nw, .false.)
      lr = (.not. explicit_g) .and. Lowrank_eligible(n_op)
      if (.not. lr) call Flush_group(lanes, G, n, nfl, nw)
      call Upgrade_wrap_host(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
      if (.not. lr) return
      do w = 1, nw
         call Lowrank_wrap_hook(lanes(w)%updates%pending, n_op, nt, field(w), wkind, dir, G(:,:,:,w), lanes(1)%logical_id)
      enddo
   end subroutine Lowrank_wrap_slot

!--------------------------------------------------------------------
!> @brief
!> Variants delayed, submatrix, auto, operation ratio: Lowrank_propose for an eligible vertex (counted for the timed
!> automatic N_delay), else the standard ratio (Upgrade_ratio_host; the vertex's wrap has flushed G).
!--------------------------------------------------------------------
   subroutine Lowrank_ratio_slot(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
     Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
     Use field_state_mod, only: field_view_t, Fields_views_valid
      Implicit none
     Type(field_view_t), intent(in) :: lanes(:)
      Integer, Intent(In) :: n, nfl, nw, n_op, nt
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: G(n, n, nfl, nw)
      Complex (Kind=Kind(0.d0)), Intent(In) :: hs_new(nw), prev(nw)
      Complex (Kind=Kind(0.d0)), Intent(Out) :: ratio(nw)
      Logical, Intent(In) :: explicit_g
      Integer :: w, it
     If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      call Require_group(lanes, nw, .false.)
      if (explicit_g .or. .not. Lowrank_eligible(n_op)) then
         call Upgrade_ratio_host(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
         return
      endif
      do w = 1, nw
         associate (pending => lanes(w)%updates%pending)
            call Lowrank_propose(pending, lanes(w)%sigma, G(:,:,:,w), n_op, nt, hs_new(w), ratio(w))
            pending%counts%proposals = pending%counts%proposals + 1
         end associate
         ratio(w) = ratio(w) * prev(w)               ! prev = 1 here (single flips of WRAPGR): exact
      enddo
      ! N_delay is a rank setting of the group. Only an open timed slice contributes.
      it = Tuning_index(lanes(1)%logical_id)
      if (tuning(it)%cur > 0) tuning(it)%nprop(tuning(it)%cur) = tuning(it)%nprop(tuning(it)%cur) + nw
   end subroutine Lowrank_ratio_slot

!--------------------------------------------------------------------
!> @brief
!> Variants delayed, submatrix, auto, operation accept: Lowrank_accept (pending correction, field, capacity flush)
!> for an eligible vertex, else the standard rank-r update (Upgrade_accept_host).
!--------------------------------------------------------------------
   subroutine Lowrank_accept_slot(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
     Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
     Use field_state_mod, only: field_view_t, Fields_views_valid
      Implicit none
     Type(field_view_t), intent(in) :: lanes(:)
      Integer, Intent(In) :: n, nfl, nw, n_op, nt
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: G(n, n, nfl, nw)
      Complex (Kind=Kind(0.d0)), Intent(In) :: hs_new(nw)
      Logical, Intent(In) :: acc(nw), explicit_g
      Integer :: w
     If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      call Require_group(lanes, nw, .false.)
      if (explicit_g .or. .not. Lowrank_eligible(n_op)) then
         call Upgrade_accept_host(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
         return
      endif
      do w = 1, nw
         if (acc(w)) call Lowrank_accept(lanes(w)%updates%pending, lanes(w)%sigma, G(:,:,:,w), n_op, nt, hs_new(w), &
              &                          lanes(1)%logical_id)
         lanes(w)%updates%pending%prop_valid = .false.
      enddo
   end subroutine Lowrank_accept_slot

!--------------------------------------------------------------------
!> @brief
!> Variants delayed, submatrix, auto, operation flush: LOCAL_FLUSH_NOW = Lowrank_flush; the slice bracket drives the
!> timed automatic N_delay (LOCAL_SLICE_BEGIN: Lowrank_tune_slice_begin; LOCAL_SLICE_END / LOCAL_SWEEP_END:
!> Lowrank_flush, then Lowrank_tune_slice_end).
!--------------------------------------------------------------------
   subroutine Lowrank_flush_slot(lanes, G, n, nfl, nw, point)
     Use field_state_mod, only: field_view_t
      Implicit none
     Type(field_view_t), intent(in) :: lanes(:)
      Integer, Intent(In) :: n, nfl, nw, point
      Integer :: w
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: G(n, n, nfl, nw)
      call Require_group(lanes, nw, .true.)
      select case (point)
      case (LOCAL_SLICE_BEGIN)
         call Lowrank_tune_slice_begin(lanes(1)%logical_id)
      case (LOCAL_SLICE_END, LOCAL_SWEEP_END)
         call Flush_group(lanes, G, n, nfl, nw)
         do w = 1, nw
            call Lowrank_assert_flushed("slice end", lanes(w)%updates%pending)
         enddo
         call Lowrank_tune_slice_end(point == LOCAL_SWEEP_END, lanes(1)%logical_id)
      case (LOCAL_SLICE_ENTER)
         do w = 1, nw
            call Lowrank_assert_flushed("slice entry", lanes(w)%updates%pending)
         enddo
      case (LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT)
         call Flush_group(lanes, G, n, nfl, nw)
         call Local_gstore_host(lanes, G, n, nfl, nw, point)
      case default
         call Flush_group(lanes, G, n, nfl, nw)
      end select
   end subroutine Lowrank_flush_slot

   !> Lowrank_flush of every walker of a group.
   subroutine Flush_group(lanes, G, n, nfl, nw)
      Use field_state_mod, only: field_view_t
      Implicit none
      Type(field_view_t), intent(in) :: lanes(:)
      Integer, Intent(In) :: n, nfl, nw
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: G(n, n, nfl, nw)
      Integer :: w
      do w = 1, nw
         call Lowrank_flush(lanes(w)%updates%pending, G(:,:,:,w))
      enddo
   end subroutine Flush_group

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Carries the pending state (delayed: X, Y; submatrix: S, M) through a wrap G <- L G R of an
!> eligible vertex.
!> @details
!> Call once per wrap of an eligible vertex, unconditionally, after the flavour loop of the wrap
!> (the routine loops over the computed flavours itself and decides per flavour):
!>   up  : after Op_Wrapup(GR, Op_V(n_op,nf), HS_field, ., 1, nt) with (wkind, dir) = (1, +1) and after
!>         Op_Wrapup(GR, ., HS_field, ., 2, nt) with (2, +1);
!>   down: after Op_Wrapdo(GR, ., HS_field, ., 2, nt) with (2, -1) and after
!>         Op_Wrapdo(GR, ., HS_field, ., 1, nt) (new field) with (1, -1).
!> Invalidates the cache of Lowrank_propose (the frame changes). ALF applies the wrap to G0 (rows P
!> by L, columns P by R; N_P x N_P blocks); with e = exp(g_loc phi(HS_field) E), g_loc = g or g_t(nt)
!>:
!>   up type 1: L = diag(e) U^dag, R = U diag(1/e);   up type 2: L = U, R = U^dag;
!>   down type 2: L = U^dag, R = U;                   down type 1: L = U diag(1/e), R = diag(e) U^dag.
!> For a diagonal flavour (U = 1) type 2 is a no-op and type 1 the scaling t_i = exp(dir g_loc phi E(i)).
!> Applied to the pending state:
!>  *  delayed  : X(P,:) <- L X(P,:), Y(P,:) <- R^T Y(P,:) (plain transpose; O(N_P^2 j)); diagonal
!>                flavours: X(P(i),:) *= t_i, Y(P(i),:) /= t_i
!>  *  submatrix: M <- L_S M R_S with L_S, R_S = L, R restricted to the pending part of P
!>               : nothing if P and S are disjoint; diagonal
!>                flavours (kind 2: no-op): for m = slot(P(i)) > 0, M(m,1:k) *= t_i, M(1:k,m) /= t_i;
!>                non-diagonal flavours: if P only partially overlaps S, the sites P \ S are padded
!>                first (zero rows / columns of M; no G0 read, so this is exact after ALF's wrap), then
!>                M(P,:) <- L M(P,:), M(:,P) <- M(:,P) R (ZGEMM, O(k N_P^2)). Afterwards G is flushed if a
!>                flavour's pending rank k reaches N_delay (capacity rule; min(N_delay, K_ND) in a
!>                block with a non-diagonal update, module header).
!> Consumes no random numbers. No-op if nothing is pending.
!> @param [in] n_op, nt
!> Integer
!> @param [in] HS_field
!> Complex
!> \verbatim
!>  The field used in the wrap.
!> \endverbatim
!> @param [in] wkind
!> Integer
!> \verbatim
!>  Kind of the wrap = N_type of the wrap just done: 1 or 2.
!> \endverbatim
!> @param [in] dir
!> Integer
!> \verbatim
!>  +1 after Op_Wrapup, -1 after Op_Wrapdo.
!> \endverbatim
!> @param [inout] GR(Ndim,Ndim,N_FL)
!> Complex
!> \verbatim
!>  G0 after ALF's wrap. Modified only by the capacity flush of the submatrix scheme.
!> \endverbatim
!--------------------------------------------------------------------
   subroutine Lowrank_wrap_hook(state, n_op, nt, HS_field, wkind, dir, GR, group)

      Use Hamiltonian_main, only: Op_V, Ndim, N_FL, N_FL_eff, Calc_Fl_map
      Use Fields_mod, only: Fields
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

      Integer,                   Intent(In)    :: n_op, nt, wkind, dir
      Complex (Kind=Kind(0.d0)), Intent(In)    :: HS_field
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: GR(Ndim,Ndim,N_FL)
      Integer, optional,         Intent(In)    :: group   ! as in Lowrank_accept

      Type (Fields)             :: nsigma_single
      Complex (Kind=Kind(0.d0)) :: phi, g_loc, t
      Complex (Kind=Kind(0.d0)) :: L(N_P_LIM,N_P_LIM), Rt(N_P_LIM,N_P_LIM)
      Integer                   :: nf, nf_eff, i, j, q, m, N, nov
      Integer                   :: sl(N_P_LIM)
      Logical                   :: need_scale

      state%prop_valid = .false.
      if (state%n_pend == 0) return
      if (wkind /= 1 .and. wkind /= 2) then
         Write(error_unit,'(A,I0)') ' Lowrank_wrap_hook: wkind must be 1 or 2, wkind = ', wkind
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      if (.not. eligible(n_op)) then
         Write(error_unit,'(A,I0)') ' Lowrank_wrap_hook: vertex not eligible, n_op = ', n_op
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      ! Is there anything to transform? A flavour with pending state whose wrap is not the identity
      ! (type 1, or a non-diagonal operator); submatrix: and the vertex touches a pending site.
      need_scale = .false.
      Do nf_eff = 1,N_FL_eff
         if (state%n_cols(nf_eff) == 0) cycle
         nf = Calc_Fl_map(nf_eff)
         select case (lr_scheme)
         case (SCHEME_DELAYED)
            if (wkind == 1 .or. .not. Op_V(n_op,nf)%diag) need_scale = .true.
         case (SCHEME_SUBMATRIX)
            if (wkind == 2 .and. Op_V(n_op,nf)%diag) cycle
            do i = 1,Op_V(n_op,nf)%N
               if (state%slot(Op_V(n_op,nf)%P(i),nf_eff) /= 0) need_scale = .true.
            enddo
         end select
      Enddo
      if (.not. need_scale) return

      ! One single-field object per hook call: phi = Phi(HS_field) for the field type of each flavour's
      ! operator (Wrap_phi_g sets the type only: no allocation per flavour)
      Call nsigma_single%make(1,1)
      nsigma_single%f(1,1) = HS_field

      select case (lr_scheme)
      case (SCHEME_DELAYED)
         Do nf_eff = 1,N_FL_eff
            j = state%n_cols(nf_eff)
            if (j == 0) cycle
            nf = Calc_Fl_map(nf_eff)
            N  = Op_V(n_op,nf)%N
            if (Op_V(n_op,nf)%diag) then
               if (wkind == 2) cycle
               call Wrap_phi_g(nsigma_single, n_op, nf, nt, phi, g_loc)
               do i = 1,N
                  q = Op_V(n_op,nf)%P(i)
                  t = exp( real(dir, kind(0.d0)) * g_loc * phi * Op_V(n_op,nf)%E(i) )
                  state%X(q,1:j,nf_eff) = state%X(q,1:j,nf_eff) * t
                  state%Y(q,1:j,nf_eff) = state%Y(q,1:j,nf_eff) / t
               enddo
            else
               call Wrap_phi_g(nsigma_single, n_op, nf, nt, phi, g_loc)
               call Wrap_LR(n_op, nf, phi, g_loc, wkind, dir, L, Rt)
               ! X(P,1:j) <- L X(P,1:j),  Y(P,1:j) <- R^T Y(P,1:j)
               do i = 1,N
                  state%Xg(i,1:j) = state%X(Op_V(n_op,nf)%P(i),1:j,nf_eff)
                  state%Yg(i,1:j) = state%Y(Op_V(n_op,nf)%P(i),1:j,nf_eff)
               enddo
               call la_zgemm('N', 'N', N, j, N, cone, L, N_P_LIM, state%Xg, N_P_LIM, czero, state%Tg, N_P_LIM)
               do i = 1,N
                  state%X(Op_V(n_op,nf)%P(i),1:j,nf_eff) = state%Tg(i,1:j)
               enddo
               call la_zgemm('N', 'N', N, j, N, cone, Rt, N_P_LIM, state%Yg, N_P_LIM, czero, state%Tg, N_P_LIM)
               do i = 1,N
                  state%Y(Op_V(n_op,nf)%P(i),1:j,nf_eff) = state%Tg(i,1:j)
               enddo
            endif
         Enddo

      case (SCHEME_SUBMATRIX)
         ! M <- L_S M R_S; only if the vertex touches a pending site in some flavour (need_scale)
         Do nf_eff = 1,N_FL_eff
            if (.not. need_scale) exit
            j = state%n_cols(nf_eff)
            if (j == 0) cycle
            nf = Calc_Fl_map(nf_eff)
            N  = Op_V(n_op,nf)%N
            nov = count(state%slot(Op_V(n_op,nf)%P(1:N), nf_eff) /= 0)
            if (nov == 0) cycle                                   ! P and S disjoint: nothing to do
            if (Op_V(n_op,nf)%diag) then
               if (wkind == 2) cycle
               call Wrap_phi_g(nsigma_single, n_op, nf, nt, phi, g_loc)
               do i = 1,N
                  q = Op_V(n_op,nf)%P(i)
                  m = state%slot(q,nf_eff)
                  if (m == 0) cycle
                  t = exp( real(dir, kind(0.d0)) * g_loc * phi * Op_V(n_op,nf)%E(i) )
                  state%Msub(m,1:j,nf_eff) = state%Msub(m,1:j,nf_eff) * t
                  state%Msub(1:j,m,nf_eff) = state%Msub(1:j,m,nf_eff) / t
               enddo
            else
               ! A non-diagonal transform mixes pending rows/columns: the block counts as non-diagonal for the
               ! accuracy guard K_ND, as after a non-diagonal accept (Task 5 review, minor 1)
               state%blk_nondiag = .true.
               ! Partial overlap with a non-diagonal wrap: pad P \ S first (zeros only, no G0 read)
               if (nov < N) then
                  do i = 1,N
                     q = Op_V(n_op,nf)%P(i)
                     if (state%slot(q,nf_eff) == 0) then
                        call Submatrix_pad(state, nf_eff, q, j)
                     endif
                  enddo
                  state%n_cols(nf_eff) = j
               endif
               do i = 1,N
                  sl(i) = state%slot(Op_V(n_op,nf)%P(i),nf_eff)
               enddo
               call Wrap_phi_g(nsigma_single, n_op, nf, nt, phi, g_loc)
               call Wrap_LR(n_op, nf, phi, g_loc, wkind, dir, L, Rt)
               ! M(P,1:k) <- L M(P,1:k)
               do i = 1,N
                  state%Xg(i,1:j) = state%Msub(sl(i),1:j,nf_eff)
               enddo
               call la_zgemm('N', 'N', N, j, N, cone, L, N_P_LIM, state%Xg, N_P_LIM, czero, state%Tg, N_P_LIM)
               do i = 1,N
                  state%Msub(sl(i),1:j,nf_eff) = state%Tg(i,1:j)
               enddo
               ! M(1:k,P) <- M(1:k,P) R = M(1:k,P) (R^T)^T
               do i = 1,N
                  state%Mc(1:j,i) = state%Msub(1:j,sl(i),nf_eff)
               enddo
               call la_zgemm('N', 'T', j, N, N, cone, state%Mc, N_cols_max, Rt, N_P_LIM, czero, state%Tc, N_cols_max)
               do i = 1,N
                  state%Msub(1:j,sl(i),nf_eff) = state%Tc(1:j,i)
               enddo
            endif
         Enddo
      end select

      Call nsigma_single%clear()

      ! Submatrix capacity: flush after the padding and transform if a pending rank reached N_delay
      if (lr_scheme == SCHEME_SUBMATRIX) then
         if (state%blk_nondiag) then
            if (maxval(state%n_cols) >= min(Lowrank_current_N_delay(group), K_ND)) call Lowrank_flush(state, GR)
         else
            if (maxval(state%n_cols) >= Lowrank_current_N_delay(group)) call Lowrank_flush(state, GR)
         endif
      endif

   end subroutine Lowrank_wrap_hook

!--------------------------------------------------------------------
!> @brief
!> phi = Phi(HS_field) for the field type of Op_V(n_op,nf) and g_loc = g, or g_t(nt) if allocated:
!> the factors of the wraps Op_Wrapup / Op_Wrapdo. nsigma_single (made by the caller, f(1,1) =
!> HS_field) only gets its type set: no allocation.
!--------------------------------------------------------------------
   subroutine Wrap_phi_g(nsigma_single, n_op, nf, nt, phi, g_loc)

      Use Hamiltonian_main, only: Op_V
      Use Fields_mod, only: Fields
      Implicit none

      Type (Fields),             Intent(InOut) :: nsigma_single
      Integer,                   Intent(In)    :: n_op, nf, nt
      Complex (Kind=Kind(0.d0)), Intent(Out)   :: phi, g_loc

      nsigma_single%local_type(1) = Op_V(n_op,nf)%type
      phi   = nsigma_single%Phi(1,1)
      g_loc = Op_V(n_op,nf)%g
      if (Op_V(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)

   end subroutine Wrap_phi_g

!--------------------------------------------------------------------
!> @brief
!> Wrap matrices of a non-diagonal flavour: the wrap
!> (wkind, dir) of Op_V(n_op,nf) with phi, g_loc from Wrap_phi_g is G <- L G R on rows / columns P;
!> returns L and Rt = R^T
!> (N x N blocks of the N_P_LIM x N_P_LIM arguments). As in Op_Wrapup / Op_Wrapdo, for field
!> types 1, 2 without g_t the factors of the zero eigenvalues (index > N_non_zero) are exactly 1
!> (E_Exp in Op_set).
!--------------------------------------------------------------------
   subroutine Wrap_LR(n_op, nf, phi, g_loc, wkind, dir, L, Rt)

      Use Hamiltonian_main, only: Op_V
      Implicit none

      Integer,                   Intent(In)  :: n_op, nf, wkind, dir
      Complex (Kind=Kind(0.d0)), Intent(In)  :: phi, g_loc
      Complex (Kind=Kind(0.d0)), Intent(Out) :: L(N_P_LIM,N_P_LIM), Rt(N_P_LIM,N_P_LIM)

      Complex (Kind=Kind(0.d0)) :: ep(N_P_LIM), em(N_P_LIM)
      Integer                   :: i, k, N

      N = Op_V(n_op,nf)%N
      if (wkind == 1) then
         do i = 1,N
            if (Op_V(n_op,nf)%type < 3 .and. .not. Op_V(n_op,nf)%get_g_t_alloc() .and. &
                 & i > Op_V(n_op,nf)%N_non_zero) then
               ep(i) = cone
               em(i) = cone
            else
               ep(i) = exp( phi*g_loc*Op_V(n_op,nf)%E(i))
               em(i) = exp(-phi*g_loc*Op_V(n_op,nf)%E(i))
            endif
         enddo
      endif
      do i = 1,N
         do k = 1,N
            if (wkind == 1 .and. dir == 1) then
               ! L = diag(e) U^dag,  R^T = (U diag(1/e))^T
               L(i,k)  = ep(i) * conjg(Op_V(n_op,nf)%U(k,i))
               Rt(i,k) = Op_V(n_op,nf)%U(k,i) * em(i)
            elseif (wkind == 2 .and. dir == 1) then
               ! L = U,  R^T = (U^dag)^T = conjg(U)
               L(i,k)  = Op_V(n_op,nf)%U(i,k)
               Rt(i,k) = conjg(Op_V(n_op,nf)%U(i,k))
            elseif (wkind == 2) then
               ! L = U^dag,  R^T = U^T
               L(i,k)  = conjg(Op_V(n_op,nf)%U(k,i))
               Rt(i,k) = Op_V(n_op,nf)%U(k,i)
            else
               ! L = U diag(1/e),  R^T = (diag(e) U^dag)^T = conjg(U) diag(e)
               L(i,k)  = Op_V(n_op,nf)%U(i,k) * em(k)
               Rt(i,k) = conjg(Op_V(n_op,nf)%U(i,k)) * ep(k)
            endif
         enddo
      enddo

   end subroutine Wrap_LR

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Applies the pending updates to G per computed flavour and resets the pending counters.
!> No-op when nothing is pending.
!> @details
!>  *  delayed  : GR(:,:,nf) <- GR(:,:,nf) - X Y^T (ZGEMM)
!>  *  submatrix: C = G0(:,S) (copy), Mw = M (E_S^T - G0(S,:)) (ZGEMM k x Ndim x k),
!>                GR(:,:,nf) <- GR(:,:,nf) - C Mw (ZGEMM Ndim x Ndim x k); slot is cleared
!>               
!> @param [inout] GR(Ndim,Ndim,N_FL)
!> Complex
!--------------------------------------------------------------------
   subroutine Lowrank_flush(state, GR)

      Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

      Complex (Kind=Kind(0.d0)), Intent(InOut) :: GR(Ndim,Ndim,N_FL)

      Integer :: nf, nf_eff, j

      state%prop_valid = .false.
      if (state%n_pend == 0) return
      state%counts%flushes = state%counts%flushes + 1
      Do nf_eff = 1,N_FL_eff
         j = state%n_cols(nf_eff)
         if (j == 0) cycle
         nf = Calc_Fl_map(nf_eff)
         select case (lr_scheme)
         case (SCHEME_DELAYED)
            call la_zgemm('N', 'T', Ndim, Ndim, j, cmone, state%X(1,1,nf_eff), Ndim, state%Y(1,1,nf_eff), Ndim, &
                 &     cone, GR(1,1,nf), Ndim)
         case (SCHEME_SUBMATRIX)
            ! Cw, Mw from G0 = GR before GR is overwritten
            call Submatrix_factors(state, GR, nf, nf_eff)
            call la_zgemm('N', 'N', Ndim, Ndim, j, cmone, state%Cw, Ndim, state%Mw, N_cols_max, cone, GR(1,1,nf), Ndim)
            state%slot(state%S(1:j,nf_eff),nf_eff) = 0
         end select
      Enddo
      state%n_cols = 0
      state%blk_nondiag = .false.
      n_pend = n_pend - state%n_pend
      state%n_pend     = 0
      state%prop_valid = .false.

   end subroutine Lowrank_flush

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Materialises the current Green function of flavour nf without changing GR or the pending
!> state (tests and debugging): delayed Gcur = GR(:,:,nf) - X Y^T, submatrix
!> Gcur = GR(:,:,nf) - G0(:,S) M (E_S^T - G0(S,:)) (the algebra of Lowrank_flush).
!> @param [in] GR(Ndim,Ndim,N_FL)
!> Complex
!> @param [in] nf
!> Integer
!> \verbatim
!>  Actual flavour index (third index of GR). A flavour that is not computed is copied.
!> \endverbatim
!> @param [out] Gcur(Ndim,Ndim)
!> Complex
!--------------------------------------------------------------------
   subroutine Lowrank_current_G(state, GR, nf, Gcur)

      Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

      Complex (Kind=Kind(0.d0)), Intent(In)  :: GR(Ndim,Ndim,N_FL)
      Integer,                   Intent(In)  :: nf
      Complex (Kind=Kind(0.d0)), Intent(Out) :: Gcur(Ndim,Ndim)

      Integer :: nf_eff, nf_e, j

      Gcur = GR(:,:,nf)
      if (state%n_pend == 0) return
      nf_e = 0
      Do nf_eff = 1,N_FL_eff
         if (Calc_Fl_map(nf_eff) == nf) nf_e = nf_eff
      Enddo
      if (nf_e == 0) return
      j = state%n_cols(nf_e)
      if (j == 0) return
      select case (lr_scheme)
      case (SCHEME_DELAYED)
         call la_zgemm('N', 'T', Ndim, Ndim, j, cmone, state%X(1,1,nf_e), Ndim, state%Y(1,1,nf_e), Ndim, &
              &     cone, Gcur, Ndim)
      case (SCHEME_SUBMATRIX)
         call Submatrix_factors(state, GR, nf, nf_e)
         call la_zgemm('N', 'N', Ndim, Ndim, j, cmone, state%Cw, Ndim, state%Mw, N_cols_max, cone, Gcur, Ndim)
      end select

   end subroutine Lowrank_current_G









!--------------------------------------------------------------------
!> @brief
!> Submatrix only: fills the workspaces Cw(:,1:k) = G0(:,S) and
!> Mw(1:k,:) = M (E_S^T - G0(S,:)) (via Rw(1:k,:) = E_S^T - G0(S,:), ZGEMM) for
!> flavour nf (computed index nf_eff, k = n_cols(nf_eff) >= 1), so that G = G0 - Cw Mw.
!> GR is only read.
!--------------------------------------------------------------------
   subroutine Submatrix_factors(state, GR, nf, nf_eff)

      Use Hamiltonian_main, only: Ndim, N_FL
      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

      Complex (Kind=Kind(0.d0)), Intent(In) :: GR(Ndim,Ndim,N_FL)
      Integer,                   Intent(In) :: nf, nf_eff

      Integer :: k, m, i

      k = state%n_cols(nf_eff)
      do m = 1, k
         call la_zcopy(Ndim, GR(1,state%S(m,nf_eff),nf), 1, state%Cw(1,m), 1)
      enddo
      do i = 1, Ndim
         state%Rw(1:k,i) = - GR(state%S(1:k,nf_eff),i,nf)
      enddo
      do m = 1, k
         state%Rw(m,state%S(m,nf_eff)) = state%Rw(m,state%S(m,nf_eff)) + cone
      enddo
      call la_zgemm('N', 'N', k, Ndim, k, cone, state%Msub(1,1,nf_eff), N_cols_max, state%Rw, N_cols_max, &
           &     czero, state%Mw, N_cols_max)

   end subroutine Submatrix_factors

!--------------------------------------------------------------------
!> @brief
!> Submatrix only: appends site q (not pending) to S of computed flavour nf_eff with a zero row and
!> column of M (exact: G is unchanged). k is the
!> current number of pending sites on entry and k + 1 on return; n_cols is left to the caller.
!> Terminates on overflow (impossible with the capacity rule, see the module header).
!--------------------------------------------------------------------
   subroutine Submatrix_pad(state, nf_eff, q, k)

      Implicit none
      Type(lowrank_state_t), intent(inout) :: state

      Integer, Intent(In)    :: nf_eff, q
      Integer, Intent(InOut) :: k

      if (k >= N_cols_max) then
         Write(error_unit,'(A,I0)') ' Submatrix_pad: overflow of the pending sites, N_cols_max = ', N_cols_max
         CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
      endif
      k = k + 1
      state%S(k,nf_eff)      = q
      state%slot(q,nf_eff)   = k
      state%Msub(k,1:k,nf_eff) = czero
      state%Msub(1:k,k,nf_eff) = czero

   end subroutine Submatrix_pad

!--------------------------------------------------------------------
!> @brief
!> Rank-r accept applied to the explicit Green function G of one flavour (nothing pending), as Upgrade2:
!> G <- G - (G(:,P) X) (V Tri)^T, X and Tri from Accept_xtri on G(P,P).
!--------------------------------------------------------------------
   subroutine Accept_direct(G, n_op, nf, r, Delta)
      Use Hamiltonian_main, only: Op_V, Ndim
      Implicit none
      Complex (Kind=Kind(0.d0)), Intent(InOut) :: G(Ndim,Ndim)
      Integer,                   Intent(In)    :: n_op, nf, r
      Complex (Kind=Kind(0.d0)), Intent(In)    :: Delta(r)
      Complex (Kind=Kind(0.d0)) :: gb(r,r), Xm(r,r), Tm(r,r)
      Complex (Kind=Kind(0.d0)), allocatable :: C(:,:), V(:,:), CX(:,:), VT(:,:)
      Integer :: m, n, p
      allocate (C(Ndim,r), V(Ndim,r), CX(Ndim,r), VT(Ndim,r))
      do m = 1, r
         p = Op_V(n_op,nf)%P(m)
         do n = 1, r
            gb(n,m) = G(Op_V(n_op,nf)%P(n), p)
         enddo
         C(:,m)  = G(:,p)
         V(:,m)  = - G(p,:)
         V(p,m)  = V(p,m) + cone
      enddo
      call Accept_xtri(r, gb, Delta, Xm, Tm)
      call la_zgemm('N', 'N', Ndim, r, r, cone, C, Ndim, Xm, r, czero, CX, Ndim)
      call la_zgemm('N', 'N', Ndim, r, r, cone, V, Ndim, Tm, r, czero, VT, Ndim)
      call la_zgemm('N', 'T', Ndim, Ndim, r, cmone, CX, Ndim, VT, Ndim, cone, G, Ndim)
      deallocate (C, V, CX, VT)
   end subroutine Accept_direct

!--------------------------------------------------------------------
!> @brief
!> The r x r factors of the rank-r accept in Upgrade2's grouping, G' = G - (G(:,P) X) (V Tri)^T, with
!> V(:,k) = e_{P(k)} - G(P(k),:)^T and u_k = Delta_k e_{P(k)}.
!> @details
!> Upgrade2's Sherman-Morrison recursion for x_v, y_v (y_v = V Tri) restricted to the rows P, where x_v
!> lives: X = x_v(P,:). X Tri^T = Delta Mat^{-1} in exact arithmetic, but the Woodbury product
!> (G(:,P) Delta Mat^{-1}) V^T loses up to ~30x in Precision Green for non-diagonal rank-r vertices
!> (KNOWN_ISSUES.md G11; the device form is rk_xtri, G10). Inputs: gb(a,b) = G(P(a),P(b)), Delta(1:r).
!--------------------------------------------------------------------
   subroutine Accept_xtri(r, gb, Delta, X, Tri)
      Implicit none
      Integer,                   Intent(In)  :: r
      Complex (Kind=Kind(0.d0)), Intent(In)  :: gb(r,r), Delta(r)
      Complex (Kind=Kind(0.d0)), Intent(Out) :: X(r,r), Tri(r,r)
      Complex (Kind=Kind(0.d0)) :: Vp(r,r), syu(r), sxv(r), Z
      Integer :: n, m, k
      ! Vp(a,k) = v(P(a),k) = delta(a,k) - G(P(k),P(a))
      do k = 1, r
         do n = 1, r
            Vp(n,k) = - gb(k,n)
         enddo
         Vp(k,k) = 1.d0 - gb(k,k)
      enddo
      X = czero; Tri = czero
      X(1,1) = Delta(1)/(1.d0 + Vp(1,1)*Delta(1))
      Tri(1,1) = cone
      do n = 2, r
         X(n,n) = Delta(n)
         Tri(n,n) = cone
         Z = 1.d0 + Delta(n)*Vp(n,n)
         do m = 1, n-1
            ! syu(m) = - y_v(P(n),m) u(P(n),n),  sxv(m) = - sum_k x_v(P(k),m) v(P(k),n)
            syu(m) = - sum(Vp(n,1:n-1)*Tri(1:n-1,m)) * Delta(n)
            sxv(m) = - sum(X(1:n-1,m)*Vp(1:n-1,n))
         enddo
         do m = 1, n-1
            X(:,n) = X(:,n) + X(:,m)*syu(m)
            Tri(:,n) = Tri(:,n) + Tri(:,m)*sxv(m)
         enddo
         do m = 1, n-1
            Z = Z - syu(m)*sxv(m)
         enddo
         Z = 1.d0/Z                         ! as Upgrade2: reciprocal, then scale
         X(:,n) = X(:,n) * Z
      enddo
   end subroutine Accept_xtri


end module Lowrank_update_mod

