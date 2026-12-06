!  Copyright (C) 2016 - 2025 The ALF project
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


!--------------------------------------------------------------------
!> @brief
!> GPU port (P2.4 step 1d): stabilisation on the device-resident UDV states.  Compiled only with -DALF_GPU.
!>
!> @details
!> What runs on the device (finite temperature and projector, default, STAB3 and STABLOG stabilisation; STAB1/2 are refused by
!> gpu_supported; STAB3 = the default with the D+/D- split of cgr1_mod in CGR, k_tpup_stab3 / k_*scale_d; the projector part is
!> at the end of the module: Ndim x N_part states, dev_decompose_p, dev_cgrp):
!>   * gpu_stab_wrapur / gpu_stab_wrapul: the slice products of WRAPUR / WRAPUL on the U matrices of the device states
!>     (gpu_wrap_mod), then the UDV decomposition (decompose_UDV_state) and the scale test (testscale);
!>   * the decomposition: default = column-norm pre-pivot + unpivoted QR (la_zqrpp; the CPU analogue is a build with
!>     -DQR_PREPIVOT), D separated by a kernel, phase and permutation sign, V = R * P^-1 V by one GEMM on the triangular
!>     factor, Q = reflectors applied to the unit matrix by ZUNMQR (not ZUNGQR: accuracy of the Precision Green).
!>     STABLOG = the CPU algorithm itself: log-norm selection sort (norms D->H, swap permutation H->D, columns gathered on the
!>     device), unpivoted QR (ZGEQRF), the exp(L_j - L_i) row scaling and the log update;
!>   * gpu_stab_cgr: CGR for NVAR = 1 and 2 (cgr1_mod, branches default, STAB3, STABLOG).  Default: la_zqrpp.  STAB3, STABLOG: ZGEQP3 on
!>     the host (la_zgeqp3, upstream numerics).  D separation, phase (permutation sign, R diagonal, reflector determinants),
!>     ZUNMQR, ZTRSM, ZLAPMR/T and the final GEMM on the device;
!>   * the determinant phase of U_R^dagger U_L, from one of two sources (cgr_phase, "det tracking" below).  LU: ZGETRF at
!>     every CGR, the kernel k_det_phase returns the normalised phase and the raw determinant (32 B D->H), the host picks between
!>     them with the rule of LU_PHASE_SAFE (gpu_lu_phase_select, tested bitwise against it); the raw product alone underflows for
!>     N > ~2950 (fix of fix/det-phase-underflow, KNOWN_ISSUES "Determinant phase underflow").  Tracked: det(U)/|det U| of every
!>     device slot U is kept with the slot (no LU, no transfer).  The slot cgr_phase of the acceleration file names the source (default
!>     tracked): 'tracked' (step 1f, speedup S1; one commit, "git revert" of it makes 'lu' the default again).
!>     Why no LU: the LU (ZGETRF of the N x N matrix, a serial determinant kernel and a 32 B D->H at every CGR) computes a number
!>     the decompositions already know, since the reflectors of the two QRs fix det U_L and det U_R exactly; measured on an H100
!>     (Hubbard, ham_h0 = 0): L = 32 8.57 -> 7.49 s per sweep (-12.6 %).  The tracked phase never forms a raw product and needs
!>     only tau of the QR, which every vendor backend has;
!>   * the precision check of Control_PrecisionG as a device reduction (max |A-B|, sum |A-B|, non-finite counts): one D->H of
!>     four numbers, handed to Control_PrecisionG_vals (control_mod).
!>
!> Device states (gpu_state_mod): udw_*(.,.,1,nfe) = udvl, udw_*(.,.,2,nfe) = udvr, udv_*(.,.,NST,nfe) = udvst.  The host
!> UDV_State objects of the walker are not updated by this path, except udvst(NST) in the backward sweep when Ltau = 1,
!> because the host TAU_M reads it.  G is device-authoritative (G_d): the precision check reads it device to device and the
!> host copy is made on demand by the sweep (gpu_g_host).
!>
!> The la_* calls (linalg_mod) are the places a vendor backend replaces (P2.4 step 2); with GPU=host they run on the host.
!> Transfers (N = Ndim): decompose default 24 B D->H (scale test) + 8 N + 4 N B inside la_zqrpp; STABLOG 8 N B D->H (log norms)
!> and 4 N B H->D (permutation); CGR 32 B D->H (LU phase; none with the tracked phase) + 16 B D->H (phase) + 32 B D->H (precision
!> numbers); STAB3 and STABLOG CGR
!> additionally 16 N^2 B each way for the host ZGEQP3; backward sweep with Ltau = 1: udvst(NST) D->H, 32 N^2 + 16 N B.
!>
!> Det tracking (speedup S1).  ZGEQRF writes U = H_1 ... H_n R, H_i = I - tau_i v_i v_i^H with v_i(i) = 1 and |v_i|^2 = 2 Re(tau_i) /
!> |tau_i|^2, so det H_i = -tau_i / conj(tau_i) (1 for tau_i = 0): modulus 1.  The new U of a decomposition is Q diag(Phase,1,..,1) with
!> Q = H_1 ... H_n and Phase = cs(1) of k_phase (permutation sign and phases of the R_ii included), so det U_new = prod det(H_i) * Phase:
!> known exactly at the cost of n complex products (k_phase, cs(6)).  det(U_R^dagger U_L) = conj(det U_R) det U_L, and the CGR phase is
!> conj(det)/|det| of it, the number the LU gives (k_det_phase_u, cs(7)).  Only phases are formed, never a raw product (N > ~2950).
!> Invariant: every writer of a device U sets its det.  decompose_slot rebuilds U and det from the same reflectors (every wrap U <- B U
!> is followed by decompose_slot in the same routine: keep it so); resets set the identity and det 1; copies and the exchange copy the
!> det with U; gpu_stab_put_udv is the only upload and takes the det from a QR of each uploaded U (k_det_qr).  The flags w_det_ok /
!> st_det_ok record it; a CGR in a mode that uses the tracked phase stops with "untracked U in CGR" instead of a silent LU fallback.
!> The device tau pass (gpu_tau_mod) only reads U.  A wrong det is silent in a model with a sign problem (the phase sign flips): hence
!> the check mode and the fault control below.
!> Check mode (debug build): cgr_phase = tracked or lu (experimental); cgr_phase_check in the debug namelist = both (the tracked phase is used and compared
!> with the LU phase at every CGR; the number of comparisons and the largest difference are written to the info file at the end, a
!> difference above 1e-8 stops the run).  The self-test runs in mode 2 whatever the default is.
!>
!> Environment (debug runs): ALF_GPU_FAULT_STAB=perm|phase|nan|det injects a fault (negative controls of the self-test; det: sign of
!> the tracked phase flipped, seen by mode 2); lusing|lucond (test hooks of gpu_stab_cgr_lu, refused without it): every LU of the
!> CGR is treated as singular / as below LU_COND_MIN, i.e. every CGR takes the counted fallback to the replaced path.
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_stab_mod
  Use accel_kernels_mod, only: kn_cgr_phase, kn_colinv, kn_copyz, kn_ct, kn_det_phase, kn_diagabs, kn_divrows, &
       &                       kn_ident, kn_perm, kn_perm_vec, kn_phase, kn_prec, kn_rowdiv, kn_scale_col1, &
       &                       kn_scale_cols, kn_scale_row1, kn_setd, kn_setl, kn_testscale, kn_tpup, kn_triu, &
       &                       kn_lu_rhs

  Use iso_fortran_env, only: output_unit, error_unit, int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Nsigma, Op_V, Projector, WF_L, WF_R
  Use QDRP_mod, only: Pivot_phase
  Use Control, only: Control_PrecisionG_vals, Control_Check_Phase, Control_Is_Finite
  Use MyMats, only: COMPARE
  Use omp_lib, only: omp_get_wtime
  Use wrapur_mod, only: WRAPUR
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR, CGRP
  Use linalg_mod, only: la_zgemm, la_ztrsm, la_zunmqr, la_zgeqrf, la_zgetrf, la_zqrpp, la_device_sync, la_zpotrf, &
       &                la_not_finite, la_qrpp_order
#if defined(STABLOG) || defined(STAB3)
  Use linalg_mod, only: la_zgeqp3
#endif
  Use QMC_runtime_var, only: get_Ltau
  Use accel_config_mod, only: Accel_get_str, Accel_get_log, Accel_get_int
  Use debug_config_mod, only: Debug_is
  Use qmc_walker_mod, only: qmc_walker_t, Walker_stack_on_device
  Use stabilisation_mod, only: g_check_t
  Use UDV_State_mod, only: UDV_State
  Use device_memory_mod, only: Dev_map_proj, Dev_map_stab, Dev_map_walkers, Dev_unmap_proj, Dev_unmap_stab, &
       &                       Dev_unmap_walkers, nsigma_d, G_d, udv_U, udv_V, udv_D, udv_L, udw_U, udw_V, udw_D, udw_L, sA, &
       &                       sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c, st_r, st_nrm, st_Lt, st_pw, st_ipvt, st_perm, &
       &                       st_ipiv, udw_det, udv_det, p_wf, p_S, p_R, wk_c, wk_r, Sync_to_device, Sync_to_host, &
       &                       Sync_to_device_r, Sync_to_host_r, Sync_to_device_i, bg_G, bg_T, bg_T2, bg_W, bg_s, &
       &                       Dev_map_bgs, Dev_unmap_bgs
  Use gpu_state_mod, only: gpu_put_udv, gpu_get_udv, gpu_active, g_dev_ok, g_host_ok, info_line, gpu_env_get, gpu_env_is, &
       &                        selftest_fail, rnd, rel_diff, finite_c, is_finite
  Use gpu_update_mod, only: gpu_upd_enabled, gpu_g_host, gpu_g_host_wrote
  Use gpu_lowrank_mod, only: gpu_lr_pending
  Use gpu_wrap_mod, only: gpu_wrapur_slices, gpu_wrapul_slices

  Implicit none

  Private
  Public :: gpu_stab_on, gpu_stab_setup, gpu_stab_finalize
  Public :: gpu_stab_wrapur, gpu_stab_wrapul, gpu_stab_exchange, gpu_stab_store_l, gpu_stab_cgr
  Public :: gpu_stab_reset_l, gpu_stab_reset_r, gpu_stab_reset_st, gpu_stab_put_udv, gpu_stab_untrack, gpu_stab_export_r
  Public :: gpu_temper_pre, gpu_temper_post
  Public :: gpu_walker_store, gpu_walker_load, gpu_walker_finalize   ! T12 B1: device state per walker
  Public :: gpu_stab_load_l, gpu_stab_get_st   ! p26-langevin: read-only access to the storage
  Public :: gpu_lu_phase_select, k_det_phase, gpu_stab_hook, gpu_stab_selftest
  Public :: k_det_qr, k_det_phase_u, k_set_one   ! det tracking (tests)
  Public :: gpu_stab_bgs_check                    ! experimental decompose gpu_stab_bgs (test 52-gpu-stab bgs)
  Public :: gpu_bgs_tau_setup, gpu_bgs_tau_qr      ! experimental CGR2_2 QR gpu_tau_bgs (gpu_tau_mod)
  Public :: k_phase, k_cgr_phase, k_scale_cols, k_rowdiv, k_colinv, k_perm_rows, k_iperm_cols, k_triu, k_testscale   ! 56-kernel-table
#if !defined(STABLOG)
  Public :: k_tpup
#endif
  Public :: gpu_stab_tau_dev, dev_prec, k_ident, k_copy_c, k_ct, k_diagabs, k_divrows, say   ! used by gpu_tau_mod
#if defined(STAB3)
  Public :: k_rowscale_d   ! STAB3 CGR2_2 (gpu_tau_mod)
#endif

  Logical, Save :: gpu_stab_on = .false.      ! the device stabilisation replaces WRAPUR/WRAPUL/CGR in the sweeps
  Logical, Save :: gpu_stab_tau_dev = .false.  ! the device tau pass reads udvst on the device: no D->H export of udvst (Ltau = 1)

  Integer, Save :: s_N = 0, s_nfe = 0, s_nstm = 0, s_lw = 0
  Integer, Allocatable, Save :: s_nt(:)                     ! Stab_nt(0:NSTM)
  ! projector code: U of every slot is Ndim x N_part (first s_nc(nfe) columns of the Ndim x Ndim slot), no V, no tracked det
  Logical, Save :: s_proj = .false.
  Integer, Allocatable, Save :: s_nc(:)                     ! columns of U per flavour: Ndim, or N_part (projector)
  Integer, Save :: s_npm = 0                                ! max N_part (projector)
  Complex (Kind=Kind(0.d0)), Parameter :: z1 = (1.d0, 0.d0), z0 = (0.d0, 0.d0)

  ! ---- own device buffers (allocated once in gpu_stab_setup) ----
                                                                                ! 6 det(U) of the new U (k_phase), 7 tracked CGR determinant phase
  ! det tracking: det(U)/|det U| of every device slot U (udw: 1 udvl, 2 udvr; udv: udvst(nst)); the flag says that the value is valid
  Logical, Allocatable, Save :: w_det_ok(:,:), st_det_ok(:,:)                    ! host flags
  ! T12 B1: chain state of the walkers that are not active (gpu_walker_store / gpu_walker_load; N_walkers > 1 only).
  ! Device copies, not move_alloc: a mapped allocatable keeps its device address, the cached device pointers stay valid.
  Logical, Allocatable, Save :: wk_gd(:,:), wk_gh(:,:), wk_wd(:,:,:), wk_sd(:,:,:)   ! g_dev_ok, g_host_ok, w_det_ok, st_det_ok per walker
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: st_work(:)                   ! LAPACK work space (queried once)
#if defined(STABLOG) || defined(STAB3)
  Real    (Kind=Kind(0.d0)), Allocatable, Save :: st_rw(:)                     ! RWORK of ZGEQP3
#endif
  Logical, Save :: warn_once = .true.
  Integer, Save :: fault = 0                                                  ! 1 perm, 2 phase, 3 nan, 4 det (negative controls)
  ! source of the CGR determinant phase: 0 tracked det(U) (no LU), 1 LU of the RHS, 2 both (check: tracked used, compared with the LU).
  ! the mode is the slot cgr_phase of the acceleration file (default tracked); cgr_phase_check of the debug namelist selects 2
  Integer, Save :: cgr_mode = 1
  Integer, Save :: ph_ncmp = 0                                                 ! mode 2: CGR calls compared
  Real (Kind=Kind(0.d0)), Save :: ph_maxdiff = 0.d0                            ! mode 2: max |phase(tracked) - phase(LU)|
  Real (Kind=Kind(0.d0)), Parameter :: PH_ABORT = 1.d-8                        ! mode 2: abort above this difference
  Logical, Save :: in_selftest = .false.                                      ! inside gpu_stab_selftest
  ! experimental decompose (acceleration file gpu_stab_bgs, panel width gpu_stab_bgs_nb; default path untouched when off):
  ! column-norm pre-pivot, then A(:,ipvt) = Q R by BCGS2 (block Gram-Schmidt, project twice) with scaled CholeskyQR2 panels,
  ! the b x b Cholesky on the host; det(Q) by LU (option A of rd-night qr_bench.md).  Guard: a failed Cholesky, a non-finite
  ! column norm or ||Q^H Q - I||_max > BGS_ORTH_TOL restores the input and runs the Householder path (counted, info file).
  ! gpu_stab_bgs_cgr (independent flag): the same QR for the matrix T of the CGR, Q applied by ZGEMM instead of ZUNMQR.
  ! gpu_tau_bgs (gpu_tau_mod): the same QR (no det(Q)) for the 2N x 2N matrix of CGR2_2, own 2N-sized buffers (gpu_bgs_tau_qr).
  ! Counters and maxima: index 1 decompose, 2 CGR, 3 CGR2_2 of the tau pass.
  Logical, Save :: bgs_on = .false., bgs_cgr_on = .false., bgs_tau_on = .false.
  Integer (int64), Save :: bgs_calls(3) = 0, bgs_fb_chol(3) = 0, bgs_fb_orth(3) = 0, bgs_fb_nan(3) = 0
  Real (Kind=Kind(0.d0)), Save :: bgs_orth_ok(3) = 0.d0, bgs_orth_bad(3) = 0.d0  ! largest accepted / rejected ||Q^H Q - I||_max
  ! part timers of dev_bgs_qr (debug namelist gpu_uprof = "1" only; each mark synchronises the device): 1 pre-pivot (norms, sort,
  ! pivots, copies), 2 panel kernels and GEMMs/TRSM on the device, 3 host Cholesky with its transfers, 4 guard (Q^H Q, k_orth,
  ! D->H), 5 LU of Q and its phase.  Second index: 1 decompose, 2 CGR, 3 CGR2_2 (tau pass).
  Logical, Save :: bt_on = .false.
  Real (Kind=Kind(0.d0)), Save :: bt_sum(5,3) = 0.d0, bt_t0 = 0.d0
  Integer (int64), Save :: bt_n(3) = 0
  Integer, Save :: bph_ncmp = 0                                   ! check mode, CGR: det(Q) by LU against the LU of T, compared
  Real (Kind=Kind(0.d0)), Save :: bph_maxdiff = 0.d0              ! check mode, CGR: max |det(Q) - sgn det(T)| (phases)
  Real (Kind=Kind(0.d0)), Parameter :: BGS_ORTH_TOL = 1.d-12
  Logical, Save :: bgs_force_reject = .false.             ! test hook (gpu_stab_bgs_check): the guard rejects every Q
  Logical, Save :: bgs_tau_reject = .false.               ! test hook (ALF_GPU_FAULT_TAU = bgsreject): every CGR2_2 Q rejected
  ! experimental gpu_stab_cgr_lu (default stabilisation only; default off): the CGR matrix with split scales,
  ! T' = Dmax_R^-1 (U_R^dagger U_L) Dmax_L^-1 + Dmin_R (V_R V_L) Dmin_L  (Dmax = max(D,1), Dmin = min(D,1)), solved by an LU with
  ! partial pivoting (ZGETRF + row swaps + two ZTRSM); the Dmax^-1 enter as row / column scalings of the right-hand side and the
  ! result.  Phase: the tracked (or LU) det(U_R^dagger U_L) phase times the LU diagonal phases and the pivot sign (nvar 2: of the
  ! LU of T'^dagger, conjugated).  st_c(8): running minimum on the device of min|U_ii| / max|U_ii| of the LU (indicator).
  Logical, Save :: lu_on = .false.
  Integer (int64), Save :: lu_calls = 0
  Integer, Save :: lph_ncmp = 0                                   ! check mode: LU phase against the Householder QR phase of T'
  Real (Kind=Kind(0.d0)), Save :: lph_maxdiff = 0.d0
  ! gpu_stab_cgr_lu fallback (per CGR call): a zero or non-finite pivot of the LU (or ZGETRF info > 0), or min|U_ii| / max|U_ii|
  ! below LU_COND_MIN: this CGR call is redone by the path the flag replaces (gpu_stab_bgs_cgr if also set, else the Householder
  ! CGR), counted.  LU_COND_MIN is fixed (lead's decision before any data; normal runs show >= 1.3e-3), not a tunable.
  Real (Kind=Kind(0.d0)), Parameter :: LU_COND_MIN = 1.d-8
  Integer (int64), Save :: lu_fb_sing = 0, lu_fb_cond = 0

Contains

!====================================================================
!  Setup
!====================================================================
!--------------------------------------------------------------------
!> @brief
!> Allocates the work buffers, queries the LAPACK work space, sets all device states to the identity.
!> @details Called once from Setup_gpu after gpu_state_setup.  The stabilisation is on iff the GPU path and the device
!> update path are active.  Needs Walker_layout (Stab_nt).
!> @param[in] walker walker whose layout (NSTM, Stab_nt) is used
!--------------------------------------------------------------------
  Subroutine gpu_stab_setup(walker)
    Implicit none
    Type (qmc_walker_t), intent(in) :: walker
    Integer :: n, nfe, info, lw
    Complex (Kind=Kind(0.d0)) :: wq(1)
    Character (len=256) :: line

    gpu_stab_on = .false.
    if (.not. gpu_active) return
    if (.not. gpu_upd_enabled()) return
    cgr_mode = merge(0, 1, trim(Accel_get_str('cgr_phase')) == 'tracked')    ! slot cgr_phase of the acceleration file
    if (Debug_is('cgr_phase_check', '.true.')) cgr_mode = 2                  ! debug namelist: both, compared
    ph_ncmp = 0; ph_maxdiff = 0.d0
    s_N = Ndim; s_nfe = N_FL_eff; s_nstm = walker%NSTM
    bgs_on = .false.; bgs_cgr_on = .false.; bgs_tau_on = .false.; bgs_tau_reject = .false.
#if !(defined(STAB1) || defined(STAB2))
    bgs_on = Accel_get_log('gpu_stab_bgs')               ! declared by householder_qr_device_mod
    bgs_cgr_on = Accel_get_log('gpu_stab_bgs_cgr')
#endif
    lu_on = .false.; lu_calls = 0; lph_ncmp = 0; lph_maxdiff = 0.d0; lu_fb_sing = 0; lu_fb_cond = 0
#if !(defined(STAB1) || defined(STAB2) || defined(STABLOG) || defined(STAB3))
    lu_on = Accel_get_log('gpu_stab_cgr_lu')
#elif !(defined(STAB1) || defined(STAB2))
    if (Accel_get_log('gpu_stab_cgr_lu')) &
         & call info_line('GPU CGR: gpu_stab_cgr_lu ignored (STABLOG and STAB3 builds keep the host ZGEQP3 in CGR)')
#endif
    if (lu_on .and. Projector) then
       call info_line('GPU CGR: gpu_stab_cgr_lu ignored (projector: dev_cgrp keeps its own solve)')
       lu_on = .false.
    endif
    if (lu_on .and. bgs_cgr_on) then
       call info_line('GPU CGR: gpu_stab_cgr_lu and gpu_stab_bgs_cgr both set: gpu_stab_cgr_lu is used, gpu_stab_bgs_cgr only ' // &
            & 'in its fallback')
    endif
    bgs_calls = 0; bgs_fb_chol = 0; bgs_fb_orth = 0; bgs_fb_nan = 0; bgs_orth_ok = 0.d0; bgs_orth_bad = 0.d0
    bph_ncmp = 0; bph_maxdiff = 0.d0
    bt_on = Debug_is('gpu_uprof', '1'); bt_sum = 0.d0; bt_n = 0
    allocate(s_nt(0:s_nstm)); s_nt = walker%Stab_nt
    n = s_N
    allocate(s_nc(s_nfe)); s_nc = n
    s_proj = Projector
    if (s_proj) call proj_setup()
    allocate(sA(n,n), sB(n,n), sC(n,n), st_Gn(n,n), st_Gt(n,n), st_tau(n), st_Dl(n), st_c(8), st_r(16), st_nrm(n), st_Lt(n), st_pw(n))
    allocate(st_ipvt(n), st_perm(n), st_ipiv(n))
    allocate(udw_det(2,s_nfe), udv_det(s_nstm,s_nfe), w_det_ok(2,s_nfe), st_det_ok(s_nstm,s_nfe))
    w_det_ok = .false.; st_det_ok = .false.
    st_ipvt = 1; st_perm = 1; st_ipiv = 1
    ! device allocation once, no transfer; the first use of each buffer is a device write
    call Dev_map_stab()
    ! LAPACK work space: the largest of the queries of the calls below
    call la_zqrpp(n, n, sA, n, st_ipvt, st_tau, wq, -1, info)
    lw = int(real(wq(1)))
    call la_zunmqr('L', 'C', n, n, n, sA, n, st_tau, sB, n, wq, -1, info)
    lw = max(lw, int(real(wq(1))))
    call la_zunmqr('L', 'N', n, n, n, sA, n, st_tau, sB, n, wq, -1, info)
    lw = max(lw, int(real(wq(1))))
    call la_zunmqr('R', 'N', n, n, n, sA, n, st_tau, sB, n, wq, -1, info)
    lw = max(lw, int(real(wq(1))))
#if defined(STABLOG) || defined(STAB3)
    allocate(st_rw(2*n))
    call la_zgeqp3(n, n, sA, n, st_ipvt, st_tau, wq, -1, st_rw, info)
    lw = max(lw, int(real(wq(1))))
#endif
    s_lw = max(lw, 1)
    allocate(st_work(s_lw))
#if defined(STABLOG) || defined(STAB3)
    if (bgs_on) call info_line('GPU decompose: gpu_stab_bgs ignored (STABLOG and STAB3 builds keep the Householder decompose)')
    if (bgs_cgr_on) call info_line('GPU CGR: gpu_stab_bgs_cgr ignored (STABLOG and STAB3 builds keep the host ZGEQP3 in CGR)')
    bgs_on = .false.; bgs_cgr_on = .false.
#endif
    if (bgs_on .and. s_proj) then
       call info_line('GPU decompose: gpu_stab_bgs ignored (projector: dev_decompose_p keeps the Householder decompose)')
       bgs_on = .false.
    endif
    if (bgs_cgr_on .and. s_proj) then
       call info_line('GPU CGR: gpu_stab_bgs_cgr ignored (projector: dev_cgrp keeps its own solve)')
       bgs_cgr_on = .false.
    endif
    if (bgs_on .or. bgs_cgr_on) then
       lw = min(Accel_get_int('gpu_stab_bgs_nb'), n)
       allocate(bg_G(lw,lw), bg_T(lw,lw), bg_T2(lw,lw), bg_W(n,lw), bg_s(lw))
       call Dev_map_bgs()
    endif
    if (bgs_on) then
       write(line,'(A,I0,A,ES8.1,A)') 'GPU decompose: gpu_stab_bgs (EXPERIMENTAL) ON: pre-pivot + BCGS2 with scaled CholeskyQR2 ' // &
            & 'panels, nb = ', lw, ', Cholesky on the host, det(Q) by LU; Householder fallback (Cholesky failure or ' // &
            & '||Q^H Q - I||_max > ', BGS_ORTH_TOL, ')'
       call info_line(line)
    endif
    if (bgs_cgr_on) then
       write(line,'(A,I0,A,ES8.1,A)') 'GPU CGR: gpu_stab_bgs_cgr (EXPERIMENTAL) ON: QR of T by pre-pivot + BCGS2 (scaled ' // &
            & 'CholeskyQR2 panels, nb = ', lw, ', Cholesky on the host), Q applied by ZGEMM, det(Q) by LU; Householder ' // &
            & 'fallback (Cholesky failure or ||Q^H Q - I||_max > ', BGS_ORTH_TOL, ')'
       call info_line(line)
    endif
    if (lu_on) then
       call info_line('GPU CGR: gpu_stab_cgr_lu (EXPERIMENTAL) ON: T'' = Dmax_R^-1 U_R^dagger U_L Dmax_L^-1 + Dmin_R V_R V_L ' // &
            & 'Dmin_L (Dmax = max(D,1), Dmin = min(D,1)) solved by ZGETRF + two ZTRSM; phase from the LU diagonal and pivots')
       st_c(8) = cmplx(1.d0, 0.d0, kind(0.d0))
       ! H->D: the start value of the running conditioning indicator (16 B, once)
       call Sync_to_device('CGR LU indicator', 1, st_c(8))
    endif
    do nfe = 1, s_nfe
       call gpu_stab_reset_l(nfe)
       call gpu_stab_reset_r(nfe)
       call gpu_stab_reset_st(s_nstm, nfe)
    enddo
    gpu_stab_on = .true.
    Walker_stack_on_device = .true.
    write(line,'(A,I0,A,I0)') 'GPU stabilization (step 1d): ACTIVE (decompose, CGR and precision check on the device), N = ', n, &
         & ', Nstm = ', s_nstm
#if defined(STABLOG)
    line = trim(line)//', STABLOG: log-norm pivoting in decompose, host ZGEQP3 in CGR'
#elif defined(STAB3)
    line = trim(line)//', STAB3: D+/D- split and host ZGEQP3 in CGR'
#else
    line = trim(line)//', default: column-norm pre-pivoted QR in decompose and CGR'
#endif
    select case (cgr_mode)
    case (0); line = trim(line)//'; CGR phase: tracked reflector determinants (no LU)'
    case (1); line = trim(line)//'; CGR phase: LU (ZGETRF)'
    case (2); line = trim(line)//'; CGR phase: tracked and LU, compared at every CGR (cgr_phase_check)'
    end select
    call info_line(line)
  end subroutine gpu_stab_setup

!--------------------------------------------------------------------
!> @brief Releases the buffers of gpu_stab_setup.
!--------------------------------------------------------------------
  Subroutine gpu_stab_finalize()
    Implicit none
    Character (len=256) :: line
    if (.not. gpu_stab_on) return
    if (cgr_mode == 2) then
       write(line,'(A,I0,A,ES10.3)') 'GPU CGR phase check (cgr_phase_check): CGR calls compared ', ph_ncmp, &
            & ', max |phase(tracked) - phase(LU)| ', ph_maxdiff
       call info_line(line)
    endif
    if (bgs_on) then
       write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2)') 'GPU decompose gpu_stab_bgs: calls ', bgs_calls(1), &
            & ', Householder fallbacks ', bgs_fb_chol(1) + bgs_fb_orth(1) + bgs_fb_nan(1), ' (Cholesky ', bgs_fb_chol(1), &
            & ', orthogonality ', bgs_fb_orth(1), ', non-finite ', bgs_fb_nan(1), '), max ||Q^H Q - I|| accepted ', &
            & bgs_orth_ok(1), ', rejected ', bgs_orth_bad(1)
       call info_line(line)
    endif
    if (bgs_cgr_on) then
       write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2)') 'GPU CGR gpu_stab_bgs_cgr: calls ', bgs_calls(2), &
            & ', Householder fallbacks ', bgs_fb_chol(2) + bgs_fb_orth(2) + bgs_fb_nan(2), ' (Cholesky ', bgs_fb_chol(2), &
            & ', orthogonality ', bgs_fb_orth(2), ', non-finite ', bgs_fb_nan(2), '), max ||Q^H Q - I|| accepted ', &
            & bgs_orth_ok(2), ', rejected ', bgs_orth_bad(2)
       call info_line(line)
       if (cgr_mode == 2) then
          write(line,'(A,I0,A,ES10.3)') 'GPU CGR gpu_stab_bgs_cgr check (cgr_phase_check): det(Q) by LU against the LU of T, ' // &
               & 'compared ', bph_ncmp, ', max |phase difference| ', bph_maxdiff
          call info_line(line)
       endif
    endif
    if (bgs_tau_on) then
       write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2)') 'GPU tau CGR2_2 gpu_tau_bgs: calls ', bgs_calls(3), &
            & ', Householder fallbacks ', bgs_fb_chol(3) + bgs_fb_orth(3) + bgs_fb_nan(3), ' (Cholesky ', bgs_fb_chol(3), &
            & ', orthogonality ', bgs_fb_orth(3), ', non-finite ', bgs_fb_nan(3), '), max ||Q^H Q - I|| accepted ', &
            & bgs_orth_ok(3), ', rejected ', bgs_orth_bad(3)
       call info_line(line)
    endif
    if (lu_on) then
       ! D->H: the running minimum of min|U_ii| / max|U_ii| (16 B, once)
       call Sync_to_host('CGR LU indicator', 1, st_c(8))
       write(line,'(A,I0,A,ES10.3)') 'GPU CGR gpu_stab_cgr_lu: calls ', lu_calls, &
            & ', min over the run of min|U_ii|/max|U_ii| of the LU of T'' ', real(st_c(8))
       call info_line(line)
       write(line,'(A,I0,A,I0,A,I0,A,ES8.1,A)') 'GPU CGR gpu_stab_cgr_lu: fallbacks ', lu_fb_sing + lu_fb_cond, &
            & ' (singular pivot ', lu_fb_sing, ', conditioning ', lu_fb_cond, ': min|U_ii|/max|U_ii| < ', LU_COND_MIN, &
            & ') to ' // trim(merge('gpu_stab_bgs_cgr', 'Householder     ', bgs_cgr_on))
       call info_line(line)
       if (cgr_mode == 2) then
          write(line,'(A,I0,A,ES10.3)') 'GPU CGR gpu_stab_cgr_lu check (cgr_phase_check): LU phase against the Householder QR ' // &
               & 'phase of T'', compared ', lph_ncmp, ', max |phase difference| ', lph_maxdiff
          call info_line(line)
       endif
    endif
    if (bt_on .and. (bgs_on .or. bgs_cgr_on .or. bgs_tau_on)) call bt_report()
    if (bgs_on .or. bgs_cgr_on .or. bgs_tau_on) then
       call Dev_unmap_bgs()
       deallocate(bg_G, bg_T, bg_T2, bg_W, bg_s)
    endif
    call Dev_unmap_stab()
    deallocate(sA, sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c, st_r, st_nrm, st_Lt, st_pw, st_ipvt, st_perm, st_ipiv, st_work, s_nt)
    deallocate(udw_det, udv_det, w_det_ok, st_det_ok, s_nc)
#if defined(STABLOG) || defined(STAB3)
    deallocate(st_rw)
#endif
    if (s_proj) then
       call Dev_unmap_proj()
       deallocate(p_wf, p_S, p_R)
    endif
    gpu_stab_on = .false.
    Walker_stack_on_device = .false.
  end subroutine gpu_stab_finalize

!====================================================================
!  Slot management (device to device)
!====================================================================
  Subroutine k_ident(n, U, ld)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(ld,n)
    Integer :: i, j
    if (associated(kn_ident)) then
       call kn_ident(n, ld, U)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          if (i == j) then
             U(i,j) = z1
          else
             U(i,j) = z0
          endif
       enddo
    enddo
  end subroutine k_ident

  Subroutine k_setD(n, D)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: D(n)
    Integer :: i
    if (associated(kn_setd)) then
       call kn_setd(n, D)
       return
    endif
    !$omp target teams distribute parallel do
    do i = 1, n
       D(i) = z1
    enddo
  end subroutine k_setD

  Subroutine k_setL(n, L)
    Implicit none
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(inout) :: L(n)
    Integer :: i
    if (associated(kn_setl)) then
       call kn_setl(n, L)
       return
    endif
    !$omp target teams distribute parallel do
    do i = 1, n
       L(i) = 0.d0
    enddo
  end subroutine k_setL

  Subroutine k_copy_c(nel, a, b)
    Implicit none
    Integer, intent(in) :: nel
    Complex (Kind=Kind(0.d0)), intent(in) :: a(nel)
    Complex (Kind=Kind(0.d0)), intent(inout) :: b(nel)
    Integer :: i
    if (associated(kn_copyz)) then
       call kn_copyz(nel, a, b)
       return
    endif
    !$omp target teams distribute parallel do
    do i = 1, nel
       b(i) = a(i)
    enddo
  end subroutine k_copy_c

  Subroutine k_copy_r(nel, a, b)
    Implicit none
    Integer, intent(in) :: nel
    Real (Kind=Kind(0.d0)), intent(in) :: a(nel)
    Real (Kind=Kind(0.d0)), intent(inout) :: b(nel)
    Integer :: i
    !$omp target teams distribute parallel do
    do i = 1, nel
       b(i) = a(i)
    enddo
  end subroutine k_copy_r

  !> U = V = 1, D = 1 / L = 0 for slot of udw (1 = udvl, 2 = udvr)
  Subroutine reset_w(slot, nfe)
    Implicit none
    Integer, intent(in) :: slot, nfe
    if (s_proj) then                                      ! projector: U = WF_L%P (slot 1) or WF_R%P (slot 2)
       call k_copy_c(s_N*s_nc(nfe), p_wf(1,1,slot,nfe), udw_U(1,1,slot,nfe)); return
    endif
    call k_ident(s_N, udw_U(1,1,slot,nfe), s_N)
    call k_ident(s_N, udw_V(1,1,slot,nfe), s_N)
    call k_set_one(1, udw_det(slot,nfe)); w_det_ok(slot,nfe) = .true.     ! det(1) = 1
#if defined(STABLOG)
    call k_setL(s_N, udw_L(1,slot,nfe))
#else
    call k_setD(s_N, udw_D(1,slot,nfe))
#endif
  end subroutine reset_w

!> @brief udvl of flavour nfe = identity state (device)
  Subroutine gpu_stab_reset_l(nfe)
    Implicit none
    Integer, intent(in) :: nfe
    call reset_w(1, nfe)
  end subroutine gpu_stab_reset_l

!> @brief udvr of flavour nfe = identity state (device)
  Subroutine gpu_stab_reset_r(nfe)
    Implicit none
    Integer, intent(in) :: nfe
    call reset_w(2, nfe)
  end subroutine gpu_stab_reset_r

!> @brief udvst(nst, nfe) = identity state (device)
  Subroutine gpu_stab_reset_st(nst, nfe)
    Implicit none
    Integer, intent(in) :: nst, nfe
    if (s_proj) then                                      ! projector: left state at Ltrot = WF_L%P
       call k_copy_c(s_N*s_nc(nfe), p_wf(1,1,1,nfe), udv_U(1,1,nst,nfe)); return
    endif
    call k_ident(s_N, udv_U(1,1,nst,nfe), s_N)
    call k_ident(s_N, udv_V(1,1,nst,nfe), s_N)
    call k_set_one(1, udv_det(nst,nfe)); st_det_ok(nst,nfe) = .true.      ! det(1) = 1
#if defined(STABLOG)
    call k_setL(s_N, udv_L(1,nst,nfe))
#else
    call k_setD(s_N, udv_D(1,nst,nfe))
#endif
  end subroutine gpu_stab_reset_st

  !> dst = src slot copies: wslot (1/2) -> udvst(nst)
  Subroutine copy_w_to_st(wslot, nfe, nst)
    Implicit none
    Integer, intent(in) :: wslot, nfe, nst
    call k_copy_c(s_N*s_N, udw_U(1,1,wslot,nfe), udv_U(1,1,nst,nfe))
    call k_copy_c(s_N*s_N, udw_V(1,1,wslot,nfe), udv_V(1,1,nst,nfe))
    call k_copy_c(1, udw_det(wslot,nfe), udv_det(nst,nfe)); st_det_ok(nst,nfe) = w_det_ok(wslot,nfe)
#if defined(STABLOG)
    call k_copy_r(s_N, udw_L(1,wslot,nfe), udv_L(1,nst,nfe))
#else
    call k_copy_c(s_N, udw_D(1,wslot,nfe), udv_D(1,nst,nfe))
#endif
  end subroutine copy_w_to_st

  !> udvst(nst) -> wslot (1/2)
  Subroutine copy_st_to_w(nst, nfe, wslot)
    Implicit none
    Integer, intent(in) :: wslot, nfe, nst
    call k_copy_c(s_N*s_N, udv_U(1,1,nst,nfe), udw_U(1,1,wslot,nfe))
    call k_copy_c(s_N*s_N, udv_V(1,1,nst,nfe), udw_V(1,1,wslot,nfe))
    call k_copy_c(1, udv_det(nst,nfe), udw_det(wslot,nfe)); w_det_ok(wslot,nfe) = st_det_ok(nst,nfe)
#if defined(STABLOG)
    call k_copy_r(s_N, udv_L(1,nst,nfe), udw_L(1,wslot,nfe))
#else
    call k_copy_c(s_N, udv_D(1,nst,nfe), udw_D(1,wslot,nfe))
#endif
  end subroutine copy_st_to_w

!> @brief udvl(nfe) = udvst(nst, nfe), the storage unchanged (device to device; Langevin force pass, as udvl = udvst(NST))
  Subroutine gpu_stab_load_l(nst, nfe)
    Implicit none
    Integer, intent(in) :: nst, nfe
    call copy_st_to_w(nst, nfe, 1)
  end subroutine gpu_stab_load_l

!> @brief host object ust = udvst(nst, nfe) (D->H, the device storage unchanged; for host readers of walker%udvst)
  Subroutine gpu_stab_get_st(nst, nfe, ust)
    Implicit none
    Integer, intent(in) :: nst, nfe
    Class (UDV_State), intent(inout) :: ust
    if (s_proj) then
       ! projector (KNOWN_ISSUES PJ1): the host Tau_p reads U of udvst with N_part columns; no V, D unused by CGRP (as gpu_stab_exchange)
       call Sync_to_host('UDV storage slot, read by the host', size(udv_U,1)*(s_nc(nfe)), udv_U(1,1,nst,nfe))
       ust%U = udv_U(:,1:s_nc(nfe),nst,nfe)
       ust%side = 'l'
       return
    endif
    call Sync_to_host('UDV storage slot, read by the host', size(udv_U,1)*size(udv_U,2), udv_U(1,1,nst,nfe))
    call Sync_to_host('UDV storage slot, read by the host', size(udv_V,1)*size(udv_V,2), udv_V(1,1,nst,nfe))
    ust%U = udv_U(:,:,nst,nfe)
    ust%V = udv_V(:,:,nst,nfe)
    ust%side = 'l'
#if defined(STABLOG)
    call Sync_to_host_r('UDV storage slot, read by the host', size(udv_L,1), udv_L(1,nst,nfe))
    ust%L = udv_L(:,nst,nfe)
#else
    call Sync_to_host('UDV storage slot, read by the host', size(udv_D,1), udv_D(1,nst,nfe))
    ust%D = udv_D(:,nst,nfe)
#endif
  end subroutine gpu_stab_get_st

!> @brief udvst(nst, nfe) = udvl(nfe) (initial pass, device to device)
  Subroutine gpu_stab_store_l(nst, nfe)
    Implicit none
    Integer, intent(in) :: nst, nfe
    call copy_w_to_st(1, nfe, nst)
  end subroutine gpu_stab_store_l

!--------------------------------------------------------------------
!> @brief
!> Exchange of the current and the stored propagation at a stabilisation point (device to device).
!> @details
!> fwd = .true.  (forward sweep):  udvl = udvst(nst); udvst(nst) = udvr.
!> fwd = .false. (backward sweep): udvr = udvst(nst); udvst(nst) = udvl; with Ltau = 1 the new udvst(nst) is also copied
!> D->H into the host object ust, because the host TAU_M reads it.
!> @param[in] nst, nfe stabilisation index, flavour index
!> @param[in] fwd direction
!> @param[inout] ust host object walker%udvst(nst,nfe) (written only in the backward direction with Ltau = 1)
!--------------------------------------------------------------------
  Subroutine gpu_stab_exchange(nst, nfe, fwd, ust)
    Implicit none
    Integer, intent(in) :: nst, nfe
    Logical, intent(in) :: fwd
    Class (UDV_State), intent(inout) :: ust
    if (fwd) then
       call copy_st_to_w(nst, nfe, 1)
       call copy_w_to_st(2, nfe, nst)
    else
       call copy_st_to_w(nst, nfe, 2)
       call copy_w_to_st(1, nfe, nst)
       if (get_Ltau() == 1 .and. s_proj) then
          ! projector: Tau_p (host) reads U of udvst (N_part columns; no V, D unused by CGRP)
          call Sync_to_host('UDV storage slot, storage exchange', size(udv_U,1)*(s_nc(nfe)), udv_U(1,1,nst,nfe))
          ust%U = udv_U(:,1:s_nc(nfe),nst,nfe)
          ust%side = 'l'
       else if (get_Ltau() == 1 .and. .not. gpu_stab_tau_dev) then
          ! D->H of the stored left propagation: the host TAU_M reads walker%udvst (unavoidable until the device tau pass, step 1e)
          call Sync_to_host('UDV storage slot, storage exchange', size(udv_U,1)*size(udv_U,2), udv_U(1,1,nst,nfe))
          call Sync_to_host('UDV storage slot, storage exchange', size(udv_V,1)*size(udv_V,2), udv_V(1,1,nst,nfe))
          ust%U = udv_U(:,:,nst,nfe)
          ust%V = udv_V(:,:,nst,nfe)
          ust%side = 'l'
#if defined(STABLOG)
          call Sync_to_host_r('UDV storage slot, storage exchange', size(udv_L,1), udv_L(1,nst,nfe))
          ust%L = udv_L(:,nst,nfe)
#else
          call Sync_to_host('UDV storage slot, storage exchange', size(udv_D,1), udv_D(1,nst,nfe))
          ust%D = udv_D(:,nst,nfe)
#endif
       endif
    endif
  end subroutine gpu_stab_exchange

!====================================================================
!  WRAPUR / WRAPUL
!====================================================================
!> @brief WRAPUR(ntau, ntau1, udvr) for all flavours: slices ntau+1..ntau1 on U of udvr, decompose, scale test.
  Subroutine gpu_stab_wrapur(ntau, ntau1)
    Implicit none
    Integer, intent(in) :: ntau, ntau1
    Integer :: nfe, nf
    do nfe = 1, s_nfe
       nf = Calc_Fl_map(nfe)
       call gpu_wrapur_slices(udw_U(1,1,2,nfe), s_N, s_nc(nfe), nf, ntau, ntau1)
       call decompose_slot('R', 2, nfe)
    enddo
  end subroutine gpu_stab_wrapur

!> @brief WRAPUL(ntau1, ntau, udvl) for all flavours: slices ntau1..ntau+1 (descending) on U of udvl, decompose, scale test.
  Subroutine gpu_stab_wrapul(ntau1, ntau)
    Implicit none
    Integer, intent(in) :: ntau1, ntau
    Integer :: nfe, nf
    do nfe = 1, s_nfe
       nf = Calc_Fl_map(nfe)
       call gpu_wrapul_slices(udw_U(1,1,1,nfe), s_N, s_nc(nfe), nf, ntau, ntau1)
       call decompose_slot('L', 1, nfe)
    enddo
  end subroutine gpu_stab_wrapul

  Subroutine decompose_slot(side, slot, nfe)
    Implicit none
    Character (len=1), intent(in) :: side
    Integer, intent(in) :: slot, nfe
    if (s_proj) then
       call dev_decompose_p(side, s_nc(nfe), udw_U(1,1,slot,nfe)); return
    endif
#if defined(STABLOG)
    call dev_decompose(side, udw_U(1,1,slot,nfe), udw_V(1,1,slot,nfe), udw_L(1,slot,nfe))
#else
    call dev_decompose(side, udw_U(1,1,slot,nfe), udw_V(1,1,slot,nfe), udw_D(1,slot,nfe))
    call dev_testscale(udw_D(1,slot,nfe))
#endif
    ! det(U) of the new U (k_phase), kept with the slot: U is rebuilt from the reflectors here, so its det is known exactly
    call k_copy_c(1, st_c(6), udw_det(slot,nfe)); w_det_ok(slot,nfe) = .true.
  end subroutine decompose_slot

!--------------------------------------------------------------------
!> decompose_UDV_state on the device.  U, V: N x N device arrays; S: D (default, complex) or L (STABLOG, real).
!> On input U holds B * U_old (propagated), D/L and V the previous factors; side R: A = U D V, side L: A = U D V^dagger.
!--------------------------------------------------------------------
#if defined(STABLOG)
  Subroutine dev_decompose(side, U, V, S)
    Implicit none
    Real (Kind=Kind(0.d0)), intent(inout) :: S(s_N)
#else
  Subroutine dev_decompose(side, U, V, S)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: S(s_N)
#endif
    Character (len=1), intent(in) :: side
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(s_N,s_N), V(s_N,s_N)
    Integer :: n, nswap, sgn, info
    Logical :: rside, bgs
    Complex (Kind=Kind(0.d0)) :: ph1
#if defined(STABLOG)
    Integer :: kk
#endif

    n = s_N
    rside = (side == 'R' .or. side == 'r')
    bgs = .false.
#if !defined(STABLOG)
    ! U(:,i) = U(:,i) * D(i)   (V is allocated for finite T)
    call k_scale_cols(n, U, n, S)
    ! experimental gpu_stab_bgs: sC = Q, U = R (positive diagonal), st_ipvt; .false.: U unchanged, the Householder path below
    if (bgs_on) bgs = dev_bgs_qr(1, n, U, sC, sA, sB)
    if (.not. bgs) then
       ! column-norm pre-pivot + unpivoted QR: U holds the reflectors and R, st_ipvt the permutation (ZGEQP3 semantics)
       call la_zqrpp(n, n, U, n, st_ipvt, st_tau, st_work, s_lw, info)
       if (info /= 0) call lapack_fail('decompose: la_zqrpp (-101: NaN or Inf in the matrix to decompose)', info)
    endif
    call fault_perm()
    ! separate D (|R_ii|) from R: U(i,j) = U(i,j)/|R_ii|, j >= i
    call k_diagabs(n, U, n, S)
    call k_divrows(n, U, n, S)
    ph1 = z1
    call Pivot_phase(ph1, st_ipvt, n)                     ! permutation sign, host (st_ipvt is valid on the host)
    sgn = nint(real(ph1))
#else
    ! log-norm pre-sort: tmpnorm(i) = log(|U(:,i)|) + L(i), then the selection sort with column swaps of the CPU code
    call k_lognorm(n, U, n, S, st_nrm)
    ! D->H: n log norms for the host selection sort (STABLOG decompose: the sort is sequential)
    call Sync_to_host_r('decompose, column norms (host sort)', n, st_nrm(1))
    call sort_stablog(n, st_nrm, st_perm, nswap)
    if (fault == 1) then                                  ! negative control: wrong permutation
       kk = st_perm(1); st_perm(1) = st_perm(2); st_perm(2) = kk
    endif
    ! H->D: the n-entry permutation
    call Sync_to_device_i('decompose, pivot order', n, st_perm(1))
    sgn = merge(-1, 1, mod(nswap,2) == 1)
    call k_perm_cols(n, U, n, st_perm, sA, n)             ! sA(:,j) = U(:,perm(j))
    call k_copy_c(n*n, sA, U)
    if (rside) then
       call k_perm_rows(n, V, n, st_perm, sB, n)          ! swaps of the rows of V (side R)
    else
       call k_perm_cols(n, V, n, st_perm, sB, n)          ! swaps of the columns of V (side L)
    endif
    call k_perm_vec(n, S, st_perm, st_Lt)                 ! L(i) = L(perm(i))
    call k_copy_r(n, st_Lt, S)
    call la_zgeqrf(n, n, U, n, st_tau, st_work, s_lw, info)   ! unpivoted QR (CPU: ZGEQP3 with all columns fixed)
    if (info /= 0) call lapack_fail('decompose: zgeqrf', info)
    call k_diagabs(n, U, n, st_Dl)
    call k_divrows(n, U, n, st_Dl)
#endif
    if (bgs) call k_zero_c(n, st_tau)                     ! gpu_stab_bgs: no reflectors (tau = 0: det H_i = 1 in k_phase)
    call k_phase(n, U, n, sgn, .not. rside, st_c, st_tau)        ! Phase = prod U(i,i), permutation sign, conj for side L; beta = 1/Phase
    if (bgs) call k_mul_det(st_c)                         ! gpu_stab_bgs: cs(6) = det(Q)/|det Q| (LU, cs(4)) * Phase = det(U_new)
    call k_scale_row1(n, U, n, st_c)                      ! scale the first row of R with 1/Phase
#if defined(STABLOG)
    call k_stablog_scale(n, U, n, S, st_Dl)               ! U(i,j) *= exp(L(j) - L(i)), j > i;  L(i) = log(D(i)) + L(i)
#else
    if (rside) then
       call k_perm_rows(n, V, n, st_ipvt, sB, n)          ! ZLAPMR forward
    else
       call k_perm_cols(n, V, n, st_ipvt, sB, n)          ! ZLAPMT forward
    endif
#endif
    ! V = R * V (side R) or V * R^dagger (side L); the triangular factor is multiplied as a full GEMM (R in sA, zeros below)
    call k_triu(n, U, n, sA, n)
    if (rside) then
       call la_zgemm('N', 'N', n, n, n, z1, sA, n, sB, n, z0, V, n)
    else
       call la_zgemm('N', 'C', n, n, n, z1, sB, n, sA, n, z0, V, n)
    endif
    ! U = Q = H_1 ... H_n applied to the unit matrix by ZUNMQR (sC is free here).  Not ZUNGQR: the Precision Green of the sweep
    ! is better with ZUNMQR on the unit matrix (measured on the GPU line, ticket 206).
    if (.not. bgs) then                                   ! (gpu_stab_bgs: Q is already in sC)
       call k_ident(n, sC, n)
       call la_zunmqr('L', 'N', n, n, n, U, n, st_tau, sC, n, st_work, s_lw, info)
       if (info /= 0) call lapack_fail('decompose: zunmqr', info)
    endif
    call k_copy_c(n*n, sC, U)
    call k_scale_col1(n, U, n, st_c)                      ! scale the first column of U with Phase
#if defined(STABLOG)
    if (fault == 3) then                                  ! negative control: NaN in the new L(1)
       st_Lt(1) = transfer(9221120237041090560_int64, 0.d0)
       call Sync_to_device_r('decompose, log-norm scale', 1, st_Lt(1))
       call k_copy_r(1, st_Lt, S)
    endif
#endif
  end subroutine dev_decompose

!--------------------------------------------------------------------
!> @brief
!> Experimental decompose gpu_stab_bgs: column-norm pre-pivot and A(:,ipvt) = Q R by BCGS2 with scaled CholeskyQR2 panels.
!> @details Port of bgs(b, "PCPC", host Cholesky) of rd-night/qrbench/driver.hpp.  Panels Y of nb columns, left to right; per
!> panel twice: P (W = Q1^H Y, Y = Y - Q1 W, R12 = R12 + W T; Q1 = the finished columns) and C (power-of-two column scaling S,
!> Gram G = Y^H Y by ZGEMM, G = Rc^H Rc by ZPOTRF on the host, Y = Y Rc^-1, T = Rc S T); A_p = Q1 R12 + Y T holds after every
!> step.  On entry U holds the matrix (columns already scaled by D).  .true.: Q = Q, U = R (upper triangle, real positive
!> diagonal, zeros below), st_ipvt = the pivots (host and device), st_c(4) = det(Q)/|det Q| from the LU of Q (k_det_phase).
!> .false. (Householder fallback, counted): a non-finite column norm (U untouched), a failed or non-finite Cholesky, or
!> ||Q^H Q - I||_max above BGS_ORTH_TOL (U restored from Bk).  Arrays (device, n x n, distinct): Q the explicit Q, Bk the copy
!> of the input, W work (Q^H Q, then the LU of Q).  k: counters, 1 decompose (Q = sC, Bk = sA, W = sB), 2 CGR.
!> Transfers per call: n norms D->H and the n pivots H->D, per panel 2 x (nb^2 x 16 B each way) for the host Cholesky,
!> 16 B D->H for the orthogonality guard.
!> @param[in] k 1 decompose, 2 CGR (counters); n order; U(n,n) device matrix
!--------------------------------------------------------------------
  Logical Function dev_bgs_qr(k, n, U, Q, Bk, W)
    Implicit none
    Integer, intent(in) :: k, n
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(n,n), Q(n,n), Bk(n,n), W(n,n)
    dev_bgs_qr = bgs_qr_core(k, n, U, Q, Bk, W, st_nrm, st_ipvt, bg_W, .true., 'decompose bgs')
  end function dev_bgs_qr

!--------------------------------------------------------------------
!> @brief
!> Experimental CGR2_2 QR gpu_tau_bgs (gpu_tau_mod): the QR of dev_bgs_qr for an n x n matrix with its own buffers (n = 2N), no
!> det(Q) (CGR2_2 uses no determinant: Q enters only as a product, and the |R_ii| split is independent of the phases of R_ii).
!> .true.: Q explicit, U = R (upper triangle, real positive diagonal), ipvt the pivots (host and device).  .false.: U restored
!> (or untouched for a non-finite norm), the caller runs its Householder path.  Counters index 3.  Arrays (device, distinct):
!> U, Q, Bk (copy of the input), W (Q^H Q) n x n; nrm(n), ipvt(n); Wp(n, nb) with nb = the panel width of gpu_bgs_tau_setup.
!--------------------------------------------------------------------
  Logical Function gpu_bgs_tau_qr(n, U, Q, Bk, W, nrm, ipvt, Wp)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(n,n), Q(n,n), Bk(n,n), W(n,n), Wp(n,*)
    Real (Kind=Kind(0.d0)), intent(inout) :: nrm(n)
    Integer, intent(inout) :: ipvt(n)
    gpu_bgs_tau_qr = bgs_qr_core(3, n, U, Q, Bk, W, nrm, ipvt, Wp, .false., 'tau bgs')
  end function gpu_bgs_tau_qr

!--------------------------------------------------------------------
!> @brief
!> gpu_tau_bgs: decides once whether the CGR2_2 QR of the tau pass uses BCGS2 (acceleration flag gpu_tau_bgs; default
!> stabilisation build only, no projector), allocates the b x b panel buffers if gpu_stab_bgs / gpu_stab_bgs_cgr did not, returns
!> the panel width nb (= size of bg_G) and writes nothing (gpu_tau_mod writes the info line).  Call after gpu_stab_setup.
!> @param[out] nb panel width (0 when off)
!> @param[out] why reason when off and the flag was set ('' otherwise)
!> @param[in] reject test hook: the guard rejects every Q (forced Householder fallback)
!--------------------------------------------------------------------
  Logical Function gpu_bgs_tau_setup(nb, why, reject)
    Implicit none
    Integer, intent(out) :: nb
    Character (len=*), intent(out) :: why
    Logical, intent(in) :: reject
    Integer :: lw, n
    gpu_bgs_tau_setup = .false.; nb = 0; why = ''
    bgs_tau_on = .false.
#if !(defined(STAB1) || defined(STAB2))
    if (.not. Accel_get_log('gpu_tau_bgs')) return
#if defined(STABLOG) || defined(STAB3)
    why = 'STABLOG and STAB3 builds keep the host ZGEQP3 in CGR2_2'
    return
#endif
    if (s_proj) then
       why = 'projector'
       return
    endif
    n = s_N
    if (.not. (bgs_on .or. bgs_cgr_on)) then
       lw = min(Accel_get_int('gpu_stab_bgs_nb'), n)
       allocate(bg_G(lw,lw), bg_T(lw,lw), bg_T2(lw,lw), bg_W(n,lw), bg_s(lw))
       call Dev_map_bgs()
    endif
    nb = size(bg_G,1)
    bgs_tau_on = .true.
    bgs_tau_reject = reject
    gpu_bgs_tau_setup = .true.
#else
    why = 'STAB1 / STAB2 build'
#endif
  end function gpu_bgs_tau_setup

!> The QR of dev_bgs_qr (decompose, CGR) and gpu_bgs_tau_qr (CGR2_2): pre-pivot, BCGS2 panels, guard, optionally det(Q) by LU.
!> nrm, ipvt, Wp: the buffers of the order n; want_det: det(Q)/|det Q| by LU into st_c(4); tag: prefix of the transfer names.
  Logical Function bgs_qr_core(k, n, U, Q, Bk, W, nrm, ipvt, Wp, want_det, tag)
    Implicit none
    Integer, intent(in) :: k, n
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(n,n), Q(n,n), Bk(n,n), W(n,n), Wp(n,*)
    Real (Kind=Kind(0.d0)), intent(inout) :: nrm(n)
    Integer, intent(inout) :: ipvt(n)
    Logical, intent(in) :: want_det
    Character (len=*), intent(in) :: tag
    Integer :: j, p, c0, m, nb, pass, info
    Logical :: ok
    bgs_qr_core = .false.
    bgs_calls(k) = bgs_calls(k) + 1
    call bt_start(k)
    nb = size(bg_G,1)
    ! pre-pivot as la_zqrpp: column norms on the device, the stable descending order on the host, columns permuted into Q
    call k_colnorm(n, U, n, nrm)
    ! D->H: n column norms for the host sort (gpu_stab_bgs)
    call Sync_to_host_r(tag//', column norms', n, nrm(1))
    do j = 1, n
       if (la_not_finite(nrm(j))) then                    ! U untouched: the Householder path reports the NaN or Inf
          bgs_fb_nan(k) = bgs_fb_nan(k) + 1
          return
       endif
    enddo
    call la_qrpp_order(n, nrm, ipvt)
    ! H->D: the n pivots (valid on host and device)
    call Sync_to_device_i(tag//', pivot order', n, ipvt(1))
    call k_copy_c(n*n, U, Bk)                             ! input kept for the fallback
    call k_perm_cols(n, U, n, ipvt, Q, n)                ! Q(:,j) = U(:,ipvt(j))
    call k_zero_c(n*n, U)                                 ! R accumulates here
    call bt_mark(k, 1)
    ok = .true.
    do p = 0, (n-1)/nb
       c0 = p*nb
       m = min(nb, n - c0)
       call k_ident(m, bg_T, nb)
       do pass = 1, 2
          if (c0 > 0) then                                ! P: project against the finished columns Q(:,1:c0)
             call la_zgemm('C', 'N', c0, m, n, z1, Q, n, Q(1,c0+1), n, z0, Wp, n)
             call la_zgemm('N', 'N', n, m, c0, -z1, Q, n, Wp, n, z1, Q(1,c0+1), n)
             call la_zgemm('N', 'N', c0, m, m, z1, Wp, n, bg_T, nb, z1, U(1,c0+1), n)
          endif
          ! C: scaled CholeskyQR of the panel
          call k_colscale_pow2(n, m, Q(1,c0+1), n, bg_s)
          call la_zgemm('C', 'N', m, m, n, z1, Q(1,c0+1), n, Q(1,c0+1), n, z0, bg_G, nb)
          call bt_mark(k, 2)
          ok = bgs_chol_host(m, nb, tag)
          call bt_mark(k, 3)
          if (.not. ok) exit
          call la_ztrsm('R', 'U', 'N', 'N', n, m, z1, bg_G, nb, Q(1,c0+1), n)
          call k_rowscale_s(m, bg_T, nb, bg_s)
          call la_zgemm('N', 'N', m, m, m, z1, bg_G, nb, bg_T, nb, z0, bg_T2, nb)
          call k_copy2d(m, m, bg_T2, nb, bg_T, nb)
       enddo
       if (.not. ok) exit
       call k_copy2d(m, m, bg_T, nb, U(c0+1,c0+1), n)     ! diagonal block of R
    enddo
    call bt_mark(k, 2)
    if (.not. ok) then
       bgs_fb_chol(k) = bgs_fb_chol(k) + 1
       call k_copy_c(n*n, Bk, U)
       return
    endif
    ! guard: ||Q^H Q - I||_max of the finished Q (one ZGEMM)
    call la_zgemm('C', 'N', n, n, n, z1, Q, n, Q, n, z0, W, n)
    call k_orth(n, W, n, st_r)
    ! D->H: largest deviation and non-finite count (16 B, gpu_stab_bgs)
    call Sync_to_host_r(tag//', orthogonality', 2, st_r(8))
    if (st_r(9) > 0.5d0 .or. la_not_finite(st_r(8)) .or. .not. (st_r(8) <= BGS_ORTH_TOL) .or. bgs_force_reject .or. &
         & (k == 3 .and. bgs_tau_reject)) then
       bgs_fb_orth(k) = bgs_fb_orth(k) + 1
       if (la_not_finite(st_r(8)) .or. st_r(9) > 0.5d0) then
          bgs_orth_bad(k) = huge(1.d0)
       else
          bgs_orth_bad(k) = max(bgs_orth_bad(k), st_r(8))
       endif
       call k_copy_c(n*n, Bk, U)
       return
    endif
    bgs_orth_ok(k) = max(bgs_orth_ok(k), st_r(8))
    call bt_mark(k, 4)
    if (.not. want_det) then                              ! CGR2_2: no determinant
       bgs_qr_core = .true.
       return
    endif
    ! det(Q)/|det Q| by LU (option A): st_c(4), the normalised phase of k_det_phase (no raw product)
    call k_copy_c(n*n, Q, W)
    call la_zgetrf(n, n, W, n, st_ipiv, info)
    if (info /= 0) then
       bgs_fb_orth(k) = bgs_fb_orth(k) + 1
       call k_copy_c(n*n, Bk, U)
       return
    endif
    call k_det_phase(n, W, n, st_ipiv, st_c)
    call bt_mark(k, 5)
    bgs_qr_core = .true.
  end function bgs_qr_core

  !> part timers of dev_bgs_qr (bt_on): start of a call of kind k (1 decompose, 2 CGR)
  Subroutine bt_start(k)
    Implicit none
    Integer, intent(in) :: k
    if (.not. bt_on) return
    call la_device_sync()
    bt_t0 = omp_get_wtime()
    bt_n(k) = bt_n(k) + 1
  end subroutine bt_start

  !> part timers of dev_bgs_qr (bt_on): the time since the last mark goes to part i of kind k (after the device has finished)
  Subroutine bt_mark(k, i)
    Implicit none
    Integer, intent(in) :: k, i
    Real (Kind=Kind(0.d0)) :: t
    if (.not. bt_on) return
    call la_device_sync()
    t = omp_get_wtime()
    bt_sum(i,k) = bt_sum(i,k) + (t - bt_t0)
    bt_t0 = t
  end subroutine bt_mark

  !> part timers of dev_bgs_qr: totals to the info file
  Subroutine bt_report()
    Implicit none
    Character (len=24), Parameter :: pn(5) = [ Character(len=24) :: 'pre-pivot', 'panels (device)', 'host Cholesky+transfers', &
         & 'guard Q^H Q', 'LU of Q + phase' ]
    Character (len=10), Parameter :: kn(3) = [ Character(len=10) :: 'decompose', 'CGR', 'tau CGR2_2' ]
    Character (len=200) :: line
    Integer :: i, k
    do k = 1, 3
       if (bt_n(k) == 0) cycle
       do i = 1, 5
          write(line,'(A,A10,A,A24,A,F12.4,A,I0,A,F10.3)') 'GPU bgs timer: ', kn(k), ' ', pn(i), ' total s ', bt_sum(i,k), &
               & ' calls ', bt_n(k), ' us/call ', 1.d6*bt_sum(i,k)/real(bt_n(k), kind(0.d0))
          call info_line(line)
       enddo
    enddo
  end subroutine bt_report

  !> gpu_stab_bgs: Cholesky G = Rc^H Rc of the m x m Gram matrix bg_G (leading dimension ld) on the host (LAPACK ZPOTRF of a
  !> host copy).  On return bg_G holds Rc in its upper triangle and zeros below (so that it can enter a full GEMM).  .false.:
  !> ZPOTRF failed or the factor is not finite.  Transfers: m ld x 16 B each way.
  Logical Function bgs_chol_host(m, ld, tag)
    Implicit none
    Integer, intent(in) :: m, ld
    Character (len=*), intent(in) :: tag
    Complex (Kind=Kind(0.d0)) :: h(m,m)
    Integer :: i, j, info
    call la_device_sync()                                 ! the Gram ZGEMM has finished before the copy
    ! D->H: the Gram matrix of the panel (host Cholesky)
    call Sync_to_host(tag//', Gram matrix', ld*m, bg_G(1,1))
    h = bg_G(1:m,1:m)
    call la_zpotrf('U', m, h, m, info)
    bgs_chol_host = (info == 0)
    if (.not. bgs_chol_host) return
    do j = 1, m
       do i = 1, m
          if (i > j) then
             h(i,j) = z0
          else if (la_not_finite(real(h(i,j))) .or. la_not_finite(aimag(h(i,j)))) then
             bgs_chol_host = .false.
          endif
       enddo
    enddo
    if (.not. bgs_chol_host) return
    bg_G(1:m,1:m) = h
    ! H->D: the Cholesky factor of the panel
    call Sync_to_device(tag//', Cholesky factor', ld*m, bg_G(1,1))
  end function bgs_chol_host

  ! gpu_stab_bgs: nrm(j) = ||U(:,j)||_2, two passes (max, then the scaled sum: no over- or underflow); one thread per column
  ! (fixed summation order).  A NaN or Inf column gives a non-finite norm.
  Subroutine k_colnorm(n, U, ld, nrm)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n)
    Real (Kind=Kind(0.d0)), intent(inout) :: nrm(n)
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: mx, s, v
    !$omp target teams distribute parallel do private(i, mx, s, v)
    do j = 1, n
       mx = 0.d0
       do i = 1, n
          mx = max(mx, abs(real(U(i,j))), abs(aimag(U(i,j))))
       enddo
       s = 0.d0
       if (mx > 0.d0) then
          do i = 1, n
             v = real(U(i,j)) / mx
             s = s + v*v
             v = aimag(U(i,j)) / mx
             s = s + v*v
          enddo
       endif
       nrm(j) = mx*sqrt(s)
    enddo
  end subroutine k_colnorm

  ! gpu_stab_bgs: column j of the m x nc panel Y is divided by s(j) = 2^e with ||Y(:,j)|| / 2^e in [0.5, 1) (exact: a power of
  ! two; e clamped to [-1021, 1021]); a zero or non-finite column keeps s(j) = 1.  One thread per column.  The exponent and the
  ! powers of two come from the bit pattern (bits_exponent, bits_pow2): the intrinsics EXPONENT and SCALE call the Fortran
  ! runtime (for_exponent8_v, for_scale8_v with ifx), which does not exist in device code (Max 1550: image load fails).
  Subroutine k_colscale_pow2(m, nc, Y, ld, s)
    Implicit none
    Integer, intent(in) :: m, nc, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: Y(ld,nc)
    Real (Kind=Kind(0.d0)), intent(inout) :: s(nc)
    Integer :: i, j, e0, e
    Real (Kind=Kind(0.d0)) :: mx, acc, a, b, f
    !$omp target teams distribute parallel do private(i, e0, e, mx, acc, a, b, f)
    do j = 1, nc
       mx = 0.d0
       do i = 1, m
          mx = max(mx, abs(real(Y(i,j))), abs(aimag(Y(i,j))))
       enddo
       e = 0
       if (mx > 0.d0 .and. .not. is_nonfinite(mx)) then
          e0 = min(max(bits_exponent(mx), -1021), 1021)
          f = bits_pow2(-e0)
          acc = 0.d0
          do i = 1, m
             a = real(Y(i,j))*f
             b = aimag(Y(i,j))*f
             acc = acc + a*a + b*b
          enddo
          if (acc > 0.d0 .and. .not. is_nonfinite(acc)) e = min(max(e0 + bits_exponent(sqrt(acc)), -1021), 1021)
       endif
       s(j) = bits_pow2(e)
       f = bits_pow2(-e)
       do i = 1, m
          Y(i,j) = Y(i,j)*f
       enddo
    enddo
  end subroutine k_colscale_pow2

  ! gpu_stab_bgs: T(i,j) = s(i) T(i,j), i, j <= m
  Subroutine k_rowscale_s(m, T, ld, s)
    Implicit none
    Integer, intent(in) :: m, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(ld,m)
    Real (Kind=Kind(0.d0)), intent(in) :: s(m)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, m
       do i = 1, m
          T(i,j) = T(i,j)*s(i)
       enddo
    enddo
  end subroutine k_rowscale_s

  ! B(1:m,1:nc) = A(1:m,1:nc)
  Subroutine k_copy2d(m, nc, A, lda, B, ldb)
    Implicit none
    Integer, intent(in) :: m, nc, lda, ldb
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,nc)
    Complex (Kind=Kind(0.d0)), intent(inout) :: B(ldb,nc)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, nc
       do i = 1, m
          B(i,j) = A(i,j)
       enddo
    enddo
  end subroutine k_copy2d

  ! a(1:nel) = 0
  Subroutine k_zero_c(nel, a)
    Implicit none
    Integer, intent(in) :: nel
    Complex (Kind=Kind(0.d0)), intent(inout) :: a(nel)
    Integer :: i
    !$omp target teams distribute parallel do
    do i = 1, nel
       a(i) = z0
    enddo
  end subroutine k_zero_c

  ! gpu_stab_bgs guard: r(8) = max_ij |G(i,j) - delta_ij| over the finite entries, r(9) = number of NaN or Inf entries of G
  Subroutine k_orth(n, G, ld, r)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,n)
    Real (Kind=Kind(0.d0)), intent(inout) :: r(16)
    Integer :: i, j, nn
    Real (Kind=Kind(0.d0)) :: xm, d
    Complex (Kind=Kind(0.d0)) :: z
    xm = 0.d0; nn = 0
    !$omp target teams distribute parallel do collapse(2) reduction(max:xm) reduction(+:nn) private(d, z)
    do j = 1, n
       do i = 1, n
          z = G(i,j)
          if (i == j) z = z - z1
          if (is_nonfinite(real(z)) .or. is_nonfinite(aimag(z))) then
             nn = nn + 1
          else
             d = abs(z)
             xm = max(xm, d)
          endif
       enddo
    enddo
    !$omp target
    r(8) = xm
    r(9) = real(nn, kind(0.d0))
    !$omp end target
  end subroutine k_orth

  ! gpu_stab_bgs_cgr: cs(3) = cs(3) * cs(4) (nvar 1) or cs(3) * conj(cs(4)) (nvar 2): the CGR phase with det(Q) from the LU
  ! (k_cgr_phase ran with tau = 0; for nvar 2 the QR is of T^dagger, conjugated as in k_cgr_phase)
  Subroutine k_mul_cgr_det(cs, nvar)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Integer, intent(in) :: nvar
    !$omp target
    if (nvar == 1) then
       cs(3) = cs(3)*cs(4)
    else
       cs(3) = cs(3)*conjg(cs(4))
    endif
    !$omp end target
  end subroutine k_mul_cgr_det

  ! gpu_stab_bgs: cs(6) = cs(6) * cs(4) (det(U_new) = det(Q) * Phase; k_phase ran with tau = 0, cs(4) = det(Q)/|det Q| by LU)
  Subroutine k_mul_det(cs)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    !$omp target
    cs(6) = cs(6)*cs(4)
    !$omp end target
  end subroutine k_mul_det

  !> Stops the run after a failed LAPACK call of the stabilisation
  Subroutine lapack_fail(what, info)
    Implicit none
    Character (len=*), intent(in) :: what
    Integer, intent(in) :: info
    write(error_unit,*)
    write(error_unit,*) 'Error in the GPU stabilisation: ', what, ', info = ', info
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine lapack_fail

  !> Fault injection (negative control): a wrong pivot permutation (ALF_GPU_FAULT_STAB=perm)
  Subroutine fault_perm()
    Implicit none
    Integer :: t
    if (fault /= 1) return
    t = st_ipvt(1); st_ipvt(1) = st_ipvt(2); st_ipvt(2) = t
    call Sync_to_device_i('fault injection', s_N, st_ipvt(1))
  end subroutine fault_perm

#if defined(STABLOG)
  !> Stable selection sort of the STABLOG CPU decompose: perm = composite of the column swaps, nswap = number of swaps.
  Subroutine sort_stablog(n, tn, perm, nswap)
    Implicit none
    Integer, intent(in) :: n
    Real (Kind=Kind(0.d0)), intent(inout) :: tn(n)
    Integer, intent(out) :: perm(n)
    Integer, intent(out) :: nswap
    Integer :: i, j, pvt, t
    do i = 1, n
       perm(i) = i
    enddo
    nswap = 0
    do i = 1, n
       pvt = i
       do j = i+1, n
          if (tn(j) > tn(pvt)) pvt = j
       enddo
       if (pvt /= i) then
          t = perm(i); perm(i) = perm(pvt); perm(pvt) = t
          tn(pvt) = tn(i)
          nswap = nswap + 1
       endif
    enddo
  end subroutine sort_stablog
#endif

  !> testscale_UDV_state for the default stabilisation: NaN or Inf scale -> error, extreme scales -> warning (once).
  !> One D->H of three numbers.
  Subroutine dev_testscale(D)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: D(s_N)
    call k_testscale(s_N, D, st_r)
    ! D->H: NaN/Inf count and the extreme scales (testscale of UDV_State, 24 B)
    call Sync_to_host_r('scale test', 3, st_r(1))
    if (st_r(1) > 0.5d0) then
       if (in_selftest) call selftest_fail('stab: NaN or Inf scale in decompose')
       write(error_unit,*)
       write(error_unit,*) "Error: At least one scale is NaN or Inf."
       write(error_unit,*) "       Switch to LOG is required."
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    if (st_r(2) > 0.1d0*huge(1.d0) .and. warn_once) then
       write(error_unit,*)
       write(error_unit,*) "Warning: Largest scale is approaching the largest representable value."
       write(error_unit,*) "         Consider switching to LOG."
       warn_once = .false.
    endif
    if (st_r(3) < 10.d0*tiny(1.d0) .and. warn_once) then
       write(error_unit,*)
       write(error_unit,*) "Warning: Smallest scale is approaching the smallest representable value."
       write(error_unit,*) "         Consider switching to LOG."
       warn_once = .false.
    endif
  end subroutine dev_testscale

!====================================================================
!  CGR
!====================================================================
#if !(defined(STAB3) || defined(STABLOG))
  !> @brief H2 on the device path: the CGR phase is not finite; names the largest finite scales of the two UDV states (D->H, failure path only) and the LOG build, stops.
  !> @details Same cause and message as CGR_check_overflow of cgr1_mod (the default stabilisation forms DR(i) VR VL DL(j) in k_tpup, which leaves the double range at
  !> Beta of order 30 at U = 8). No check on the hot path: the phase is already on the host.
  Subroutine h2_overflow_stop(nfe)
    Implicit none
    Integer, intent(in) :: nfe
    Integer :: i
    Real (Kind=Kind(0.d0)) :: xr, xl
    call Sync_to_host('overflow check', size(udw_D,1)*2, udw_D(1,1,nfe))
    xr = 0.d0; xl = 0.d0
    do i = 1, s_N
       if (Control_Is_Finite(abs(udw_D(i,2,nfe)))) xr = max(xr, abs(udw_D(i,2,nfe)))
       if (Control_Is_Finite(abs(udw_D(i,1,nfe)))) xl = max(xl, abs(udw_D(i,1,nfe)))
    enddo
    write(error_unit,'(A)') 'CGR (GPU path): the determinant phase is not finite; most likely the scaled matrix of the default stabilisation overflowed (H2).'
    write(error_unit,'(A,ES11.3E3,A,ES11.3E3)') '     largest finite scales: right ', xr, ', left ', xl
    write(error_unit,'(A)') '     The inverse temperature is too large for the default stabilisation: configure with LOG (log scales, works on such inputs) or reduce Beta, U or Nwrap.'
    call info_line('GPU error: non-finite CGR phase, scaled matrix overflow (H2)')
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine h2_overflow_stop
#endif

!--------------------------------------------------------------------
!> @brief
!> CGR(Phase, NVAR, GRUP, udvr, udvl) of cgr1_mod for the device states of flavour nfe (udvl = slot 1, udvr = slot 2).
!> @details
!> lazy = .true. (the sweep): G is device-authoritative.  The wrapped G for the precision check is G_d(:,:,nf) (device to
!> device; uploaded from G once if the device copy is stale), the new G goes to G_d(:,:,nf) and the host G is NOT written
!> (g_host_ok = .false.; host readers call gpu_g_host).  Otherwise (lazy absent or .false., self-test) G(:,:,nf) on the
!> host receives the new Green function and G_d is not touched.
!> with_prec: the precision check of Control_PrecisionG against the incoming G (the wrapped one), as a device reduction.
!> The returned phase is checked by Control_Check_Phase.
!> @param[in] nfe, nf, nvar flavour index (stored), flavour, CGR variant
!> @param[inout] G Green function (host)
!> @param[out] phase phase of the determinant, as CGR
!> @param[in] with_prec precision check on/off
!> @param[in] lazy device-authoritative G
!> @param[out] chk optional (with_prec): the four numbers of the check, xmax, xsum, number of non-finite entries of the new and
!>   of the wrapped G; if present they are returned and Control_PrecisionG_vals is NOT called (the stabilisation slot judges
!>   them, stabilisation_mod), if absent the check is judged here (Langevin force pass, tests)
!--------------------------------------------------------------------
  Subroutine gpu_stab_cgr(nfe, nf, nvar, G, phase, with_prec, lazy, chk)
    Implicit none
    Integer, intent(in) :: nfe, nf, nvar
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(Ndim,Ndim,N_FL)
    Complex (Kind=Kind(0.d0)), intent(out) :: phase
    Logical, intent(in) :: with_prec
    Logical, intent(in), optional :: lazy
    Type (g_check_t), intent(inout), optional :: chk
    Integer :: n, i, j
    Real (Kind=Kind(0.d0)) :: xmax, xsum
    Integer :: nna, nnb
    Logical :: sess

    n = s_N
    sess = .false.
    if (present(lazy)) sess = lazy
    if (with_prec) then
       if (sess) then
          if (.not. g_dev_ok(nf)) then
             ! the device copy is stale (host write since): H->D of the wrapped G once (16 N^2 B, unavoidable: host GR is the newer copy)
             G_d(:,:,nf) = G(:,:,nf)
             call Sync_to_device('G, before the stabilisation', size(G_d,1)*size(G_d,2), G_d(1,1,nf))
             g_dev_ok(nf) = .true.
          endif
          !$omp target teams distribute parallel do collapse(2)
          do j = 1, n
             do i = 1, n
                st_Gt(i,j) = G_d(i,j,nf)
             enddo
          enddo
       else
          st_Gt = G(:,:,nf)
          ! H->D of the wrapped G (host-authoritative), 16 N^2 B, for the precision reduction (self-test path)
          call Sync_to_device('wrapped G, before the stabilisation', size(st_Gt), st_Gt)
       endif
    endif
    if (s_proj) then
       call dev_cgrp(nfe)
    else
       call dev_cgr(nfe, nvar)
    endif
    call la_device_sync()                          ! (CUDA) cuSOLVER info of this stabilisation, before its results are used
    ! D->H: the phase (16 B)
    call Sync_to_host('CGR phase', 1, st_c(3))
    phase = st_c(3)
#if !(defined(STAB3) || defined(STABLOG))
    ! H2 (KNOWN_ISSUES): a non-finite phase of the default stabilisation at large Beta comes from the overflow of the scaled matrix DR VR VL DL (k_tpup)
    if (.not. s_proj .and. .not. (Control_Is_Finite(real(phase)) .and. Control_Is_Finite(aimag(phase)))) call h2_overflow_stop(nfe)
#endif
    call Control_Check_Phase(phase)
    if (sess) then
       ! the new G becomes the device Green function (device to device)
       !$omp target teams distribute parallel do collapse(2)
       do j = 1, n
          do i = 1, n
             G_d(i,j,nf) = st_Gn(i,j)
          enddo
       enddo
       g_dev_ok(nf) = .true.
       g_host_ok(nf) = .false.
    else
       ! D->H of the new G, 16 N^2 B (self-test path: the host receives G)
       call Sync_to_host('G, after the stabilisation', size(st_Gn), st_Gn)
       G(:,:,nf) = st_Gn
    endif
    if (with_prec) then
       call dev_prec(n, st_Gn, st_Gt, xmax, xsum, nna, nnb)
       if (present(chk)) then
          chk%xmax = xmax; chk%xsum = xsum; chk%n_bad_new = nna; chk%n_bad_old = nnb
       else
          call Control_PrecisionG_vals(xmax, xsum, nna, nnb, n)
       endif
    endif
  end subroutine gpu_stab_cgr

  !> Control_PrecisionG as a reduction: xmax = max |A-B|, xsum = sum |A-B| (xmean = xsum/N^2), NaN or Inf entries of A and B.
  !> Such entries do not enter xmax/xsum.  One D->H of four numbers.
  Subroutine dev_prec(n, A, B, xmax, xsum, nna, nnb)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: A(n,n), B(n,n)
    Real (Kind=Kind(0.d0)), intent(out) :: xmax, xsum
    Integer, intent(out) :: nna, nnb
    call k_prec(n, A, B, st_r)
    ! D->H: the four reduced numbers of the precision check (32 B)
    call Sync_to_host_r('precision numbers', 4, st_r(4))
    xmax = st_r(4); xsum = st_r(5); nna = nint(st_r(6)); nnb = nint(st_r(7))
  end subroutine dev_prec

!--------------------------------------------------------------------
  Subroutine dev_cgr(nfe, nvar)
    Implicit none
    Integer, intent(in) :: nfe, nvar
    Logical :: ok
    ! gpu_stab_cgr_lu: if the LU is rejected (singular pivot or conditioning, counted in cgr_lu_solve), this call is redone from
    ! the start by the path the flag replaces (same operations as with the flag off)
    call dev_cgr_try(nfe, nvar, lu_on, ok)
    if (.not. ok) call dev_cgr_try(nfe, nvar, .false., ok)
  end subroutine dev_cgr

  !> dev_cgr with (lu = .true.) or without gpu_stab_cgr_lu.  ok = .false.: the LU was rejected, st_Gn and st_c(3) not valid.
  Subroutine dev_cgr_try(nfe, nvar, lu, ok)
    Implicit none
    Integer, intent(in) :: nfe, nvar
    Logical, intent(in) :: lu
    Logical, intent(out) :: ok
    Integer :: n, info
    Complex (Kind=Kind(0.d0)) :: ph0
    Logical :: use_lu, use_tr

    n = s_N
    ! RHS = U_R^dagger U_L  (sA),  T = V_R V_L  (sB)
    call la_zgemm('C', 'N', n, n, n, z1, udw_U(1,1,2,nfe), n, udw_U(1,1,1,nfe), n, z0, sA, n)
    call la_zgemm('N', 'N', n, n, n, z1, udw_V(1,1,2,nfe), n, udw_V(1,1,1,nfe), n, z0, sB, n)
#if defined(STABLOG)
    call k_tpup_log(n, sB, sA, udw_L(1,2,nfe), udw_L(1,1,nfe))
#elif defined(STAB3)
    call k_tpup_stab3(n, sB, sA, udw_D(1,2,nfe), udw_D(1,1,nfe))
#else
    ok = .true.
    if (lu) then
       call k_tpup_split(n, sB, sA, udw_D(1,2,nfe), udw_D(1,1,nfe))    ! T' (gpu_stab_cgr_lu)
    else
       call k_tpup(n, sB, sA, udw_D(1,2,nfe), udw_D(1,1,nfe))
    endif
#endif
    ! NOTE: upstream's one-time "Large number encountered" warning of CGR is omitted here (the scale test of decompose warns instead).
    ! det(U_R^dagger U_L): from the tracked dets of U_L and U_R (cs(7), on the device, no transfer) and / or from the LU of the RHS.
    use_tr = (cgr_mode /= 1)
    use_lu = (cgr_mode /= 0)
    ph0 = z1
    if (use_tr) then
       if (.not. (w_det_ok(1,nfe) .and. w_det_ok(2,nfe))) call untracked_fail(nfe)
       call k_det_phase_u(udw_det(1,nfe), st_c, merge(1, 0, fault == 4))
    endif
    if (use_lu) then
       ! LU of the RHS (sA is not read after k_tpup, cgr_solve overwrites it).  The kernel returns the normalised phase and the raw
       ! determinant, the host selects (LU_PHASE_SAFE rule) and forms Phase = conj(det)/|det|.
       if (associated(kn_lu_rhs)) then        ! a backend with its own LU of the RHS (debug modes 1, 2 only)
          call kn_lu_rhs(n, info)
       else
          call la_zgetrf(n, n, sA, n, st_ipiv, info)
       endif
       if (info < 0) call lapack_fail('CGR: zgetrf', info)
       call k_det_phase(n, sA, n, st_ipiv, st_c)
       ! D->H: normalised LU phase and raw determinant (32 B)
       call Sync_to_host('CGR determinant check', 2, st_c(4))
       ph0 = conjg(gpu_lu_phase_select(st_c(5), st_c(4)))
       ph0 = ph0/abs(ph0)
    endif
    if (cgr_mode == 2) then
       ! check mode (debug): D->H of the tracked phase (16 B), compared with the LU phase on the host
       call Sync_to_host('CGR determinant check', 1, st_c(7))
       call check_phase(ph0, st_c(7))
    endif
#if !(defined(STABLOG) || defined(STAB3))
    if (lu) then
       if (nvar == 1) then
          call cgr_lu_solve(nfe, nvar, sB, ph0, use_tr, ok)
       else
          call k_ct(n, sB, n, sC, n)                       ! T' = T'^dagger
          call cgr_lu_solve(nfe, nvar, sC, ph0, use_tr, ok)
       endif
       return
    endif
#endif
    if (nvar == 1) then
       call cgr_solve(nfe, nvar, sB, ph0, use_tr)
    else
       call k_ct(n, sB, n, sC, n)                          ! T = T^dagger
       call cgr_solve(nfe, nvar, sC, ph0, use_tr)
    endif
  end subroutine dev_cgr_try

  !> Check mode (cgr_phase_check): |tracked phase - LU phase| counted and maximised; above PH_ABORT (or not finite) the run stops.
  Subroutine check_phase(p_lu, p_tr)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: p_lu, p_tr
    Real (Kind=Kind(0.d0)) :: dif
    Character (len=200) :: msg
    dif = abs(p_lu - p_tr)
    ph_ncmp = ph_ncmp + 1
    if (Control_Is_Finite(dif)) then
       if (dif > ph_maxdiff) ph_maxdiff = dif
       if (dif <= PH_ABORT) return
    endif
    write(msg,'(A,ES10.3,A,I0)') 'CGR phase check (cgr_phase_check): tracked det phase differs from the LU phase by ', dif, &
         & ' (limit 1e-8) at comparison ', ph_ncmp
    if (in_selftest) call selftest_fail('stab: '//trim(msg))
    write(error_unit,*)
    write(error_unit,*) 'Error in the GPU stabilisation: ', trim(msg)
    call info_line('GPU error: '//trim(msg))
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine check_phase

  !> Fail-fast: CGR needs det(U) of a slot whose det is not tracked (never a silent LU fallback)
  Subroutine untracked_fail(nfe)
    Implicit none
    Integer, intent(in) :: nfe
    write(error_unit,*)
    write(error_unit,*) 'Error in the GPU stabilisation: untracked U in CGR (flavour ', nfe, '): det(U) of udvl or udvr is not known.'
    write(error_unit,*) '       Every writer of a device U must set its det (decompose, reset, copy, gpu_stab_put_udv).'
    call info_line('GPU error: untracked U in CGR')
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine untracked_fail

!> @brief Test hook: marks slot (1 udvl, 2 udvr) of flavour nfe as untracked (the next tracked CGR must stop the run).
  Subroutine gpu_stab_untrack(slot, nfe)
    Implicit none
    Integer, intent(in) :: slot, nfe
    w_det_ok(slot,nfe) = .false.
  end subroutine gpu_stab_untrack


  !> The part of CGR after the matrix T = TPUP is built: QR, phase, solve.  T is destroyed.  Result in st_Gn, phase st_c(3).
  !> ph0: the LU phase (host), used if devph is .false.; devph: the tracked phase st_c(7) on the device is used instead.
  Subroutine cgr_solve(nfe, nvar, T, ph0, devph)
    Implicit none
    Integer, intent(in) :: nfe, nvar
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(s_N,s_N)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph0
    Logical, intent(in) :: devph
    Integer :: n, sgn, info
    Complex (Kind=Kind(0.d0)) :: ph1
    Logical :: bgs

    n = s_N
    bgs = .false.
    info = 0
#if defined(STABLOG) || defined(STAB3)
    ! STABLOG, STAB3: host ZGEQP3 (upstream numerics; for STAB3 the pre-pivoted QR doubled the Precision Green, P2_6_stab_design.md): D->H of T, H->D of the factors, tau, ipvt (unavoidable: no device QRCP, 16 N^2 B each way)
    call Sync_to_host('host QR of the stabilisation', size(T), T)
    st_ipvt = 0
    call la_zgeqp3(n, n, T, n, st_ipvt, st_tau, st_work, s_lw, st_rw, info)
    if (info /= 0) call lapack_fail('CGR: zgeqp3', info)
    call Sync_to_device('host QR of the stabilisation', size(T), T)
    call Sync_to_device('host QR of the stabilisation', size(st_tau), st_tau)
    call Sync_to_device_i('host QR of the stabilisation', size(st_ipvt), st_ipvt)
    call fault_perm()
#else
    ! experimental gpu_stab_bgs_cgr: Q explicit in the free one of sB / sC, T = R, st_c(4) = det(Q)/|det Q| (LU of Q);
    ! backup of T in st_Gn (free until the solve), work sA (free until the RHS is formed).  .false.: T unchanged, Householder.
    if (bgs_cgr_on) then
       if (nvar == 1) then                               ! T is sB: Q in sC
          bgs = dev_bgs_qr(2, n, T, sC, st_Gn, sA)
       else                                              ! T is sC: Q in sB
          bgs = dev_bgs_qr(2, n, T, sB, st_Gn, sA)
       endif
    endif
    if (.not. bgs) then
       call la_zqrpp(n, n, T, n, st_ipvt, st_tau, st_work, s_lw, info)
       if (info /= 0) call lapack_fail('CGR: la_zqrpp (-101: NaN or Inf in the matrix)', info)
    endif
    call fault_perm()
    if (bgs) call k_zero_c(n, st_tau)                     ! no reflectors: det(H_i) = 1 in k_cgr_phase, det(Q) enters below
#endif
    call k_diagabs(n, T, n, st_Dl)
    call k_divrows(n, T, n, st_Dl)
    ph1 = z1
    call Pivot_phase(ph1, st_ipvt, n)
    sgn = nint(real(ph1))
    call k_cgr_phase(n, T, n, st_tau, st_c, nvar, sgn, merge(1, 0, fault == 2), ph0, merge(1, 0, devph))
#if !(defined(STABLOG) || defined(STAB3))
    if (bgs) then
       call k_mul_cgr_det(st_c, nvar)                     ! cs(3) = cs(3) * det(Q) (nvar 1) or conj(det(Q)) (nvar 2)
       if (cgr_mode == 2) call bgs_cgr_check(n, sgn, st_Gn, sA)
       if (nvar == 1) then
          call bgs_cgr_apply(nfe, nvar, T, sC)            ! result in st_Gn
       else
          call bgs_cgr_apply(nfe, nvar, T, sB)
       endif
       return
    endif
#endif
    if (nvar == 1) then
       call k_ct(n, udw_U(1,1,2,nfe), n, sA, n)             ! RHS = U_R^dagger
#if defined(STABLOG)
       call k_rowscale_log(n, sA, n, udw_L(1,2,nfe))
#elif defined(STAB3)
       call k_rowscale_d(n, sA, n, udw_D(1,2,nfe))
#endif
       call la_zunmqr('L', 'C', n, n, n, T, n, st_tau, sA, n, st_work, s_lw, info)
       call k_rowdiv(n, sA, n, st_Dl)
       call la_ztrsm('L', 'U', 'N', 'N', n, n, z1, T, n, sA, n)
       call k_iperm_rows(n, sA, n, st_ipvt, sC, n)           ! ZLAPMR backward  (sC is free: T is sB)
#if defined(STABLOG)
       call k_rowscale_log(n, sC, n, udw_L(1,1,nfe))
#elif defined(STAB3)
       call k_rowscale_d(n, sC, n, udw_D(1,1,nfe))
#endif
       call la_zgemm('N', 'N', n, n, n, z1, udw_U(1,1,1,nfe), n, sC, n, z0, st_Gn, n)
    else
       call k_copy_c(n*n, udw_U(1,1,1,nfe), sA)              ! RHS = U_L
#if defined(STABLOG)
       call k_colscale_log(n, sA, n, udw_L(1,1,nfe))
#elif defined(STAB3)
       call k_colscale_d(n, sA, n, udw_D(1,1,nfe))
#endif
       call la_zunmqr('R', 'N', n, n, n, T, n, st_tau, sA, n, st_work, s_lw, info)
       call k_colinv(n, sA, n, st_Dl)
       call la_ztrsm('R', 'U', 'C', 'N', n, n, z1, T, n, sA, n)
       call k_iperm_cols(n, sA, n, st_ipvt, sB, n)           ! ZLAPMT backward  (sB is free: T is sC)
#if defined(STABLOG)
       call k_colscale_log(n, sB, n, udw_L(1,2,nfe))
#elif defined(STAB3)
       call k_colscale_d(n, sB, n, udw_D(1,2,nfe))
#endif
       call la_zgemm('N', 'C', n, n, n, z1, sB, n, udw_U(1,1,2,nfe), n, z0, st_Gn, n)
    endif
    if (info /= 0) call lapack_fail('CGR: zunmqr', info)
  end subroutine cgr_solve

#if !(defined(STABLOG) || defined(STAB3))
  !> gpu_stab_cgr_lu: LU solve of the CGR with split scales (default stabilisation).  T: T' (nvar 1, in sB) or T'^dagger (nvar 2,
  !> in sC), destroyed.  G = U_L Dmax_L^-1 T'^-1 Dmax_R^-1 U_R^dagger, result in st_Gn; phase st_c(3) = (tracked or LU phase of
  !> det(U_R^dagger U_L)) * phase det(T') (Dmax > 0: phase det T' = phase det T of the default CGR).
  !>   nvar 1: T' = P L U,  T'^-1 X = U^-1 L^-1 P^T X                        (row swaps, ZTRSM L-L-N-U, ZTRSM L-U-N-N)
  !>   nvar 2: S = T'^dagger = P L U,  Z T'^-1 = Z P L^-dagger U^-dagger      (column swaps, ZTRSM R-L-C-U, ZTRSM R-U-C-N)
  !> Check mode (cgr_phase_check): the phase is also computed from the Householder QR of the same matrix (copy in st_Gn) and
  !> compared; a difference above PH_ABORT stops the run.
  !> ok = .false. (counted, nothing solved): ZGETRF info > 0, a zero or non-finite pivot, or min|U_ii| / max|U_ii| < LU_COND_MIN
  !> (16 B D->H per call); the caller redoes the CGR by the replaced path.  Test hooks ALF_GPU_FAULT_STAB = lusing / lucond force
  !> the two rejections.
  Subroutine cgr_lu_solve(nfe, nvar, T, ph0, devph, ok)
    Implicit none
    Integer, intent(in) :: nfe, nvar
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(s_N,s_N)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph0
    Logical, intent(in) :: devph
    Logical, intent(out) :: ok
    Integer :: n, info, sgn
    Complex (Kind=Kind(0.d0)) :: ph1, pref
    n = s_N
    lu_calls = lu_calls + 1
    if (cgr_mode == 2) then
       ! reference phase: pre-pivoted Householder QR of a copy of the same matrix (check mode only)
       call k_copy_c(n*n, T, st_Gn)
       call la_zqrpp(n, n, st_Gn, n, st_ipvt, st_tau, st_work, s_lw, info)
       if (info /= 0) call lapack_fail('CGR LU check: la_zqrpp', info)
       ph1 = z1
       call Pivot_phase(ph1, st_ipvt, n)
       sgn = nint(real(ph1))
       call k_cgr_phase(n, st_Gn, n, st_tau, st_c, nvar, sgn, 0, ph0, merge(1, 0, devph))
       ! D->H: reference phase (16 B, check mode)
       call Sync_to_host('CGR LU check', 1, st_c(3))
       pref = st_c(3)
    endif
    call la_zgetrf(n, n, T, n, st_ipiv, info)
    if (info < 0) call lapack_fail('CGR: zgetrf of T''', info)
    if (fault == 1) call k_fault_ipiv(n, st_ipiv)            ! negative control: wrong pivot
    call k_lu_phase(n, T, n, st_ipiv, st_c, st_r, nvar, merge(1, 0, fault == 2), ph0, merge(1, 0, devph))
    ! D->H: this call's min|U_ii|/max|U_ii| and the zero / non-finite pivot flag (16 B)
    call Sync_to_host_r('CGR LU guard', 2, st_r(10))
    ok = .false.
    if (info > 0 .or. st_r(11) > 0.5d0 .or. fault == 5) then
       lu_fb_sing = lu_fb_sing + 1
       return
    endif
    if (.not. (st_r(10) >= LU_COND_MIN) .or. fault == 6) then
       lu_fb_cond = lu_fb_cond + 1
       return
    endif
    ok = .true.
    if (cgr_mode == 2) call lu_check(pref)
    if (nvar == 1) then
       call k_ct(n, udw_U(1,1,2,nfe), n, sA, n)             ! X = U_R^dagger
       call k_rowscale_imax(n, sA, n, udw_D(1,2,nfe))       ! Dmax_R^-1 X
       call k_laswp_rows(n, sA, n, st_ipiv)                 ! P^T X
       call la_ztrsm('L', 'L', 'N', 'U', n, n, z1, T, n, sA, n)
       call la_ztrsm('L', 'U', 'N', 'N', n, n, z1, T, n, sA, n)
       call k_rowscale_imax(n, sA, n, udw_D(1,1,nfe))       ! Dmax_L^-1 T'^-1 Dmax_R^-1 U_R^dagger
       call la_zgemm('N', 'N', n, n, n, z1, udw_U(1,1,1,nfe), n, sA, n, z0, st_Gn, n)
    else
       call k_copy_c(n*n, udw_U(1,1,1,nfe), sA)              ! Z = U_L
       call k_colscale_imax(n, sA, n, udw_D(1,1,nfe))       ! Z Dmax_L^-1
       call k_laswp_cols(n, sA, n, st_ipiv)                 ! Z P
       call la_ztrsm('R', 'L', 'C', 'U', n, n, z1, T, n, sA, n)
       call la_ztrsm('R', 'U', 'C', 'N', n, n, z1, T, n, sA, n)
       call k_colscale_imax(n, sA, n, udw_D(1,2,nfe))       ! U_L Dmax_L^-1 T'^-1 Dmax_R^-1
       call la_zgemm('N', 'C', n, n, n, z1, sA, n, udw_U(1,1,2,nfe), n, z0, st_Gn, n)
    endif
  end subroutine cgr_lu_solve

  !> gpu_stab_cgr_lu, check mode: the LU phase st_c(3) against the Householder QR phase pref of the same matrix
  Subroutine lu_check(pref)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: pref
    Real (Kind=Kind(0.d0)) :: dif
    Character (len=200) :: msg
    ! D->H: LU phase (16 B, check mode)
    call Sync_to_host('CGR LU check', 1, st_c(3))
    dif = abs(st_c(3) - pref)
    lph_ncmp = lph_ncmp + 1
    if (Control_Is_Finite(dif)) then
       if (dif > lph_maxdiff) lph_maxdiff = dif
       if (dif <= PH_ABORT) return
    endif
    write(msg,'(A,ES10.3,A,I0)') 'CGR gpu_stab_cgr_lu check: LU phase differs from the QR phase of T'' by ', dif, &
         & ' (limit 1e-8) at comparison ', lph_ncmp
    if (in_selftest) call selftest_fail('stab: '//trim(msg))
    write(error_unit,*)
    write(error_unit,*) 'Error in the GPU stabilisation: ', trim(msg)
    call info_line('GPU error: '//trim(msg))
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine lu_check

  !> gpu_stab_bgs_cgr: the solve of cgr_solve (default stabilisation) with the explicit Q: ZUNMQR('L','C') / ('R','N') become
  !> ZGEMMs.  T = R (rows divided by |R_ii|, st_Dl), Q explicit, st_ipvt the pivots.  Result in st_Gn.  Arrays: nvar 1: T = sB,
  !> Q = sC; nvar 2: T = sC, Q = sB; sA the right-hand side.
  Subroutine bgs_cgr_apply(nfe, nvar, T, Q)
    Implicit none
    Integer, intent(in) :: nfe, nvar
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(s_N,s_N), Q(s_N,s_N)
    Integer :: n
    n = s_N
    if (nvar == 1) then
       call k_ct(n, udw_U(1,1,2,nfe), n, sA, n)             ! RHS = U_R^dagger
       call la_zgemm('C', 'N', n, n, n, z1, Q, n, sA, n, z0, st_Gn, n)     ! Q^dagger RHS
       call k_rowdiv(n, st_Gn, n, st_Dl)
       call la_ztrsm('L', 'U', 'N', 'N', n, n, z1, T, n, st_Gn, n)
       call k_iperm_rows(n, st_Gn, n, st_ipvt, Q, n)        ! ZLAPMR backward (Q is free now)
       call la_zgemm('N', 'N', n, n, n, z1, udw_U(1,1,1,nfe), n, Q, n, z0, st_Gn, n)
    else
       call k_copy_c(n*n, udw_U(1,1,1,nfe), sA)              ! RHS = U_L
       call la_zgemm('N', 'N', n, n, n, z1, sA, n, Q, n, z0, st_Gn, n)      ! RHS Q
       call k_colinv(n, st_Gn, n, st_Dl)
       call la_ztrsm('R', 'U', 'C', 'N', n, n, z1, T, n, st_Gn, n)
       call k_iperm_cols(n, st_Gn, n, st_ipvt, Q, n)        ! ZLAPMT backward (Q is free now)
       call la_zgemm('N', 'C', n, n, n, z1, Q, n, udw_U(1,1,2,nfe), n, z0, st_Gn, n)
    endif
  end subroutine bgs_cgr_apply

  !> gpu_stab_bgs_cgr, check mode (cgr_phase_check): det(Q)/|det Q| by the LU of Q (st_c(4)) against the phase of the LU of the
  !> matrix T itself (Bk, the backup of the input of the QR): T(:,ipvt) = Q R with R_ii > 0, so det(Q) = sgn det(T) (phases).
  !> Debug only (one more LU); a difference above PH_ABORT stops the run like check_phase.  W: work (overwritten).
  Subroutine bgs_cgr_check(n, sgn, Bk, W)
    Implicit none
    Integer, intent(in) :: n, sgn
    Complex (Kind=Kind(0.d0)), intent(inout) :: Bk(n,n), W(n,n)
    Complex (Kind=Kind(0.d0)) :: dq, dt
    Real (Kind=Kind(0.d0)) :: dif
    Integer :: info
    Character (len=200) :: msg
    ! D->H: det(Q) phase (16 B, check mode)
    call Sync_to_host('CGR bgs check', 1, st_c(4))
    dq = st_c(4)
    call k_copy_c(n*n, Bk, W)
    call la_zgetrf(n, n, W, n, st_ipiv, info)
    call k_det_phase(n, W, n, st_ipiv, st_c)
    ! D->H: det(T) phase (16 B, check mode)
    call Sync_to_host('CGR bgs check', 1, st_c(4))
    dt = st_c(4)*real(sgn, kind(0.d0))
    dif = abs(dq - dt)
    if (info /= 0) dif = huge(1.d0)
    bph_ncmp = bph_ncmp + 1
    if (Control_Is_Finite(dif)) then
       if (dif > bph_maxdiff) bph_maxdiff = dif
       if (dif <= PH_ABORT) return
    endif
    write(msg,'(A,ES10.3,A,I0)') 'CGR gpu_stab_bgs_cgr check: det(Q) by LU differs from sgn det(T) by ', dif, &
         & ' (limit 1e-8) at comparison ', bph_ncmp
    if (in_selftest) call selftest_fail('stab: '//trim(msg))
    write(error_unit,*)
    write(error_unit,*) 'Error in the GPU stabilisation: ', trim(msg)
    call info_line('GPU error: '//trim(msg))
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine bgs_cgr_check
#endif

!--------------------------------------------------------------------
!> @brief
!> Test hook of the experimental decompose (52-gpu-stab bgs): one dev_decompose of the host input (U, D, V) on the device slot
!> udvr of flavour 1, with gpu_stab_bgs on (use_bgs) or off (the Householder path), and the result back on the host.
!> @details Needs gpu_stab_bgs = .true. in the acceleration file (work arrays).  The slot is left dirty (test programs only).
!> STABLOG builds: nothing is done (used = .false.).
!> @param[in] side 'R' or 'L'
!> @param[in] use_bgs .true.: the BCGS2 decompose, .false.: Householder
!> @param[inout] U, D, V the state to decompose on input, the new state on output
!> @param[out] cs st_c(1:8) after the call (1: Phase, 2: 1/Phase, 6: det(U_new) as tracked, 4: det(Q) phase of the BCGS2 path)
!> @param[out] used .true. if the BCGS2 result was used (no Householder fallback)
!> @param[in] reject optional, .true.: the orthogonality guard rejects the BCGS2 result (forces the Householder fallback)
!--------------------------------------------------------------------
  Subroutine gpu_stab_bgs_check(side, use_bgs, U, D, V, cs, used, reject)
    Implicit none
    Character (len=1), intent(in) :: side
    Logical, intent(in) :: use_bgs
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(:,:), D(:), V(:,:)
    Complex (Kind=Kind(0.d0)), intent(out) :: cs(8)
    Logical, intent(out) :: used
    Logical, intent(in), optional :: reject
#if !defined(STABLOG)
    Logical :: keep
    Integer(int64) :: c0, f0
    Integer :: n
#endif
    used = .false.
    cs = z0
#if !defined(STABLOG)
    if (.not. allocated(bg_G)) return
    n = s_N
    keep = bgs_on
    bgs_on = use_bgs
    bgs_force_reject = .false.
    if (present(reject)) bgs_force_reject = reject
    c0 = bgs_calls(1); f0 = bgs_fb_chol(1) + bgs_fb_orth(1) + bgs_fb_nan(1)
    udw_U(:,:,2,1) = U; udw_V(:,:,2,1) = V; udw_D(:,2,1) = D
    ! self-test: H->D of the input state
    call Sync_to_device('self-test', n*n, udw_U(1,1,2,1))
    call Sync_to_device('self-test', n*n, udw_V(1,1,2,1))
    call Sync_to_device('self-test', n, udw_D(1,2,1))
    call dev_decompose(side, udw_U(1,1,2,1), udw_V(1,1,2,1), udw_D(1,2,1))
    ! self-test: D->H of the result
    call Sync_to_host('self-test', n*n, udw_U(1,1,2,1))
    call Sync_to_host('self-test', n*n, udw_V(1,1,2,1))
    call Sync_to_host('self-test', n, udw_D(1,2,1))
    call Sync_to_host('self-test', 8, st_c(1))
    U = udw_U(:,:,2,1); V = udw_V(:,:,2,1); D = udw_D(:,2,1); cs = st_c(1:8)
    used = use_bgs .and. bgs_calls(1) == c0 + 1 .and. bgs_fb_chol(1) + bgs_fb_orth(1) + bgs_fb_nan(1) == f0
    bgs_on = keep
    bgs_force_reject = .false.
#endif
  end subroutine gpu_stab_bgs_check

!====================================================================
!  LU phase (the rule of LU_PHASE_SAFE, mymats_mod)
!====================================================================
!--------------------------------------------------------------------
!> @brief
!> Kernel: from the LU factors A, ipiv of ZGETRF the raw determinant cs(5) = prod_i A(i,i) (times the pivot sign, as DET_C)
!> and the normalised phase cs(4) = prod_i A(i,i)/|A(i,i)| (times the pivot sign, modulus 1).
!> @details A zero pivot sets cs(4) = 0.  The raw product underflows for large N while |det| = 1 (fix/det-phase-underflow);
!> the normalised product does not.  Serial loop on the device, no transfer.
!> @param[in] n order; A(lda,n) LU factors; ipiv(n) pivots (LAPACK convention)
!> @param[inout] cs scalar array, entries 4 and 5 are written
!--------------------------------------------------------------------
  Subroutine k_det_phase(n, A, lda, ipiv, cs)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,n)
    Integer, intent(in) :: ipiv(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Complex (Kind=Kind(0.d0)) :: raw, p
    Real (Kind=Kind(0.d0)) :: amod
    Integer :: i, sg
    Logical :: zero
    if (associated(kn_det_phase)) then
       call kn_det_phase(n, lda, A, ipiv, cs)
       return
    endif
    !$omp target
    raw = cmplx(1.d0, 0.d0, kind(0.d0))
    p = cmplx(1.d0, 0.d0, kind(0.d0))
    sg = 1
    zero = .false.
    do i = 1, n
       raw = raw*A(i,i)
       if (.not. zero) then
          amod = abs(A(i,i))
          if (amod == 0.d0) then
             zero = .true.
          else
             p = p*(A(i,i)/amod)
             if (ipiv(i) /= i) p = -p
          endif
       endif
       if (ipiv(i) /= i) sg = -sg
    enddo
    if (sg == -1) raw = -raw
    if (zero) p = cmplx(0.d0, 0.d0, kind(0.d0))
    cs(4) = p
    cs(5) = raw
    !$omp end target
  end subroutine k_det_phase

!--------------------------------------------------------------------
!> @brief
!> Host selection of the determinant phase: z_raw (raw product) if it is finite, of modulus in [1e-250, 1e250] and within
!> 1e-8 of the normalised product p; else p.  A zero pivot (p = 0) returns z_raw.
!> @details Same rule and constants as LU_PHASE_SAFE (mymats_mod); the test 52-gpu-stab compares the two bitwise.
!> @param[in] z_raw raw determinant (k_det_phase cs(5))
!> @param[in] p normalised phase (k_det_phase cs(4))
!--------------------------------------------------------------------
  Complex (Kind=Kind(0.d0)) Function gpu_lu_phase_select(z_raw, p)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: z_raw, p
    Real (Kind=Kind(0.d0)) :: x
    Real (Kind=Kind(0.d0)), parameter :: X_LOW = 1.d-250, X_HIGH = 1.d250, PHASE_TOL = 1.d-8
    gpu_lu_phase_select = z_raw
    if (abs(p) == 0.d0) return
    if (Control_Is_Finite(dble(z_raw)) .and. Control_Is_Finite(aimag(z_raw))) then
       x = abs(z_raw)
       if (x > X_LOW .and. x < X_HIGH) then
          if (abs(z_raw/x - p) < PHASE_TOL) return
       endif
    endif
    gpu_lu_phase_select = p
  end function gpu_lu_phase_select

!====================================================================
!  Determinant tracking (speedup S1)
!====================================================================
  !> det of the elementary reflector H = I - tau v v^H of ZGEQRF (v(1) = 1, |v|^2 = 2 Re(tau)/|tau|^2): -tau/conj(tau), modulus 1;
  !> 1 for tau = 0.  |tau| is 0 or in [1,2], so the division by |tau| cannot underflow.
  Complex (Kind=Kind(0.d0)) function refl_det(z)
    Implicit none
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: z
    Complex (Kind=Kind(0.d0)) :: u
    if (z == cmplx(0.d0, 0.d0, kind(0.d0))) then
       refl_det = cmplx(1.d0, 0.d0, kind(0.d0))
    else
       u = z/abs(z)
       refl_det = -(u*u)
    endif
  end function refl_det

  !> d(1:nel) = 1 (det of a unit matrix)
  Subroutine k_set_one(nel, d)
    Implicit none
    Integer, intent(in) :: nel
    Complex (Kind=Kind(0.d0)), intent(inout) :: d(nel)
    Integer :: i
    !$omp target teams distribute parallel do
    do i = 1, nel
       d(i) = cmplx(1.d0, 0.d0, kind(0.d0))
    enddo
  end subroutine k_set_one

  !> d(1) = det(A)/|det A| for A = Q R from ZGEQRF (A holds R and the reflectors, tau their scalars): prod det(H_i) * prod R_ii/|R_ii|.
  !> The raw product of the R_ii is never formed (it under/overflows for large N).  A zero R_ii gives d = 0.  Serial loop on the device.
  Subroutine k_det_qr(n, A, lda, tau, d)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,n), tau(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: d(1:1)
    Complex (Kind=Kind(0.d0)) :: p
    Real (Kind=Kind(0.d0)) :: amod
    Integer :: i
    !$omp target
    p = cmplx(1.d0, 0.d0, kind(0.d0))
    do i = 1, n
       amod = abs(A(i,i))
       if (amod == 0.d0) then
          p = cmplx(0.d0, 0.d0, kind(0.d0))
       else
          p = p*(A(i,i)/amod)*refl_det(tau(i))
       endif
    enddo
    d(1) = p
    !$omp end target
  end subroutine k_det_qr

  !> cs(7) = conj(det)/|det| with det = det(U_R^dagger U_L) = conj(dR) dL, the tracked dets dw(1) = U_L, dw(2) = U_R (one tracked CGR
  !> phase, no LU).  bad = 1: fault injection (ALF_GPU_FAULT_STAB=det, the sign of the phase is flipped).
  Subroutine k_det_phase_u(dw, cs, bad)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: dw(2)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Integer, intent(in) :: bad
    Complex (Kind=Kind(0.d0)) :: det
    !$omp target
    det = conjg(conjg(dw(2))*dw(1))
    det = det/abs(det)
    if (bad == 1) det = -det
    cs(7) = det
    !$omp end target
  end subroutine k_det_phase_u

!--------------------------------------------------------------------
!> @brief
!> H->D upload of the UDV stacks of the walker together with det(U) of every uploaded U (the only way the stacks may be re-uploaded).
!> @details gpu_put_udv, then a QR of each uploaded U on the device (udvst, udvl, udvr) gives its tracked det (k_det_qr).  A zero
!> or non-finite det leaves the slot untracked: the first CGR that needs it stops the run ("untracked U in CGR").
!> One D->H of the (2 + NSTM) N_FL_eff dets, to set the flags.
!> @param[in] walker walker holding udvst, udvl, udvr
!--------------------------------------------------------------------
  Subroutine gpu_stab_put_udv(walker)
    Implicit none
    Type (qmc_walker_t), intent(in) :: walker
    Integer :: nfe, slot, nst
    call gpu_put_udv(walker)
    if (s_proj) return                                    ! projector: CGRP takes its phase from the LU of S, no det tracking
    do nfe = 1, s_nfe
       do slot = 1, 2
          call upload_det(udw_U(1,1,slot,nfe), udw_det(slot,nfe))
       enddo
       do nst = 1, s_nstm
          call upload_det(udv_U(1,1,nst,nfe), udv_det(nst,nfe))
       enddo
    enddo
    ! D->H of the dets of the uploaded slots, to set the flags (once per run)
    call Sync_to_host('reflector determinants', size(udw_det), udw_det)
    call Sync_to_host('reflector determinants', size(udv_det), udv_det)
    do nfe = 1, s_nfe
       do slot = 1, 2
          w_det_ok(slot,nfe) = det_valid(udw_det(slot,nfe))
       enddo
       do nst = 1, s_nstm
          st_det_ok(nst,nfe) = det_valid(udv_det(nst,nfe))
       enddo
    enddo
  end subroutine gpu_stab_put_udv

!--------------------------------------------------------------------
!> @brief
!> Tempering (TEMPERING without PARALLEL_PARAMS), before Exchange_Step, and before Global_Updates (Global_moves): the host walker becomes current.  Exchange_Step is
!> host code (weights from udvl/udvst, MPI swap of nsigma, GR and the stacks); on the device path the device owns them.
!> D->H of udvst, udvl, udvr and of G.  The call site is the start of a sweep: no low-rank update may be pending.
!> @param[inout] walker the active walker
!--------------------------------------------------------------------
  Subroutine gpu_temper_pre(walker)
    Implicit none
    Type (qmc_walker_t), intent(inout) :: walker
    if (.not. gpu_stab_on) return
    if (gpu_lr_pending() /= 0) then
       write(error_unit,*) 'gpu_temper_pre: pending low-rank update at the tempering exchange'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    call gpu_get_udv(walker)
    call gpu_g_host(walker%GR)
  end subroutine gpu_temper_pre

!--------------------------------------------------------------------
!> @brief
!> Tempering, after Exchange_Step, and after Global_Updates: fields, stacks and G of the (possibly new) configuration back to the device.  The stacks go
!> through gpu_stab_put_udv (it re-derives the tracked det(U) of every slot); G was written by the host (CGR or MPI swap), the
!> device copy is marked stale and uploaded at its next use.  ALF_GPU_FAULT=temper keeps the old nsigma_d (negative control).
!> @param[in] walker the active walker
!--------------------------------------------------------------------
  Subroutine gpu_temper_post(walker)
    Implicit none
    Type (qmc_walker_t), intent(in) :: walker
    if (.not. gpu_active) return
    if (.not. gpu_env_is('ALF_GPU_FAULT', 'temper')) then
       nsigma_d = nsigma%f
       call Sync_to_device('fields, after host code', size(nsigma_d), nsigma_d)
    endif
    if (.not. gpu_stab_on) return
    call gpu_stab_put_udv(walker)
    call gpu_g_host_wrote()
  end subroutine gpu_temper_post

!--------------------------------------------------------------------
!> @brief
!> T12 B1 (N_walkers > 1): the device chain state of walker iw (G, which copy of G is current, the UDV stacks with their
!> tracked det(U), nsigma_d) is saved to (store) or restored from (load) slot iw of the wk_* arrays, device to device.
!> Walkers run one after another, so the device scratch and the low-rank state (empty at a sweep boundary) are shared.
!> Bitwise: the restored state is the state the walker left, so each chain runs exactly as a separate process would.
!> @param[in] iw walker index, nw number of walkers in the process
!--------------------------------------------------------------------
  Subroutine gpu_walker_store(iw, nw)
    Implicit none
    Integer, intent(in) :: iw, nw
    if (.not. gpu_active .or. nw == 1) return
    if (gpu_lr_pending() /= 0) then
       write(error_unit,*) 'gpu_walker_store: pending low-rank update at the walker switch'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    call walker_xfer(iw, nw, .true.)
  end subroutine gpu_walker_store

  Subroutine gpu_walker_load(iw, nw)
    Implicit none
    Integer, intent(in) :: iw, nw
    if (.not. gpu_active .or. nw == 1) return
    if (gpu_env_is('ALF_GPU_FAULT', 'walker')) return     ! negative control: the next walker runs on the state of the last one
    call walker_xfer(iw, nw, .false.)
  end subroutine gpu_walker_load

  Subroutine gpu_walker_finalize()
    Implicit none
    if (.not. allocated(wk_c)) return
    call Dev_unmap_walkers()
    deallocate(wk_c, wk_r, wk_gd, wk_gh)
    if (allocated(wk_wd)) deallocate(wk_wd, wk_sd)
  end subroutine gpu_walker_finalize

  Subroutine walker_xfer(iw, nw, store)
    Implicit none
    Integer, intent(in) :: iw, nw
    Logical, intent(in) :: store
    Integer :: oc, orr
    if (.not. allocated(wk_c)) then
       oc = size(G_d) + size(udv_U) + size(udv_V) + size(udv_D) + size(udw_U) + size(udw_V) + size(udw_D) + size(nsigma_d)
       if (gpu_stab_on) oc = oc + size(udw_det) + size(udv_det)
       allocate(wk_c(oc, nw), wk_r(size(udv_L) + size(udw_L), nw), wk_gd(size(g_dev_ok), nw), wk_gh(size(g_host_ok), nw))
       call Dev_map_walkers()
       if (gpu_stab_on) allocate(wk_wd(2, s_nfe, nw), wk_sd(s_nstm, s_nfe, nw))
    endif
    oc = 0; orr = 0
    call xc(size(G_d), G_d)
    call xc(size(udv_U), udv_U); call xc(size(udv_V), udv_V); call xc(size(udv_D), udv_D)
    call xc(size(udw_U), udw_U); call xc(size(udw_V), udw_V); call xc(size(udw_D), udw_D)
    call xc(size(nsigma_d), nsigma_d)
    call xr(size(udv_L), udv_L); call xr(size(udw_L), udw_L)
    if (store) then
       wk_gd(:,iw) = g_dev_ok; wk_gh(:,iw) = g_host_ok
    else
       g_dev_ok = wk_gd(:,iw); g_host_ok = wk_gh(:,iw)
       ! the host copy of nsigma_d is kept in step with the device one (the low-rank fast path reads it): D->H
       ! (GPU=host shares the memory, so only an offload device sees a stale host copy here)
       call Sync_to_host('fields, walker load', size(nsigma_d), nsigma_d)
    endif
    if (.not. gpu_stab_on) return
    call xc(size(udw_det), udw_det); call xc(size(udv_det), udv_det)
    if (store) then
       wk_wd(:,:,iw) = w_det_ok; wk_sd(:,:,iw) = st_det_ok
    else
       w_det_ok = wk_wd(:,:,iw); st_det_ok = wk_sd(:,:,iw)
    endif
  contains
    Subroutine xc(n, a)
      Integer, intent(in) :: n
      Complex (Kind=Kind(0.d0)), intent(inout) :: a(n)
      if (store) then
         call k_copy_c(n, a, wk_c(oc+1, iw))
      else
         call k_copy_c(n, wk_c(oc+1, iw), a)
      endif
      oc = oc + n
    end subroutine xc
    Subroutine xr(n, a)
      Integer, intent(in) :: n
      Real (Kind=Kind(0.d0)), intent(inout) :: a(n)
      if (store) then
         call k_copy_r(n, a, wk_r(orr+1, iw))
      else
         call k_copy_r(n, wk_r(orr+1, iw), a)
      endif
      orr = orr + n
    end subroutine xr
  end subroutine walker_xfer

  !> det of the uploaded U (n x n, device) into d(1): QR of a copy in sA
  Subroutine upload_det(U, d)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: U(s_N,s_N)
    Complex (Kind=Kind(0.d0)), intent(inout) :: d(1:1)
    integer :: info
    call k_copy_c(s_N*s_N, U, sA)
    call la_zgeqrf(s_N, s_N, sA, s_N, st_tau, st_work, s_lw, info)
    if (info /= 0) call lapack_fail('upload det: zgeqrf', info)
    call k_det_qr(s_N, sA, s_N, st_tau, d)
  end subroutine upload_det

  Logical function det_valid(d)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: d
    det_valid = Control_Is_Finite(dble(d)) .and. Control_Is_Finite(aimag(d)) .and. abs(d) > 0.d0
  end function det_valid

!====================================================================
!  Device kernels (plain arrays; synchronous target regions)
!====================================================================
  ! U(:,j) = U(:,j) * D(j)
  Subroutine k_scale_cols(n, U, ld, D)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(ld,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    if (associated(kn_scale_cols)) then
       call kn_scale_cols(n, ld, U, D)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          U(i,j) = U(i,j)*D(j)
       enddo
    enddo
  end subroutine k_scale_cols

  ! D(i) = |U(i,i)| (complex, zero imaginary part)
  Subroutine k_diagabs(n, U, ld, D)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: D(n)
    Integer :: i
    if (associated(kn_diagabs)) then
       call kn_diagabs(n, ld, U, D)
       return
    endif
    !$omp target teams distribute parallel do
    do i = 1, n
       D(i) = cmplx(abs(U(i,i)), 0.d0, kind(0.d0))
    enddo
  end subroutine k_diagabs

  ! U(i,j) = U(i,j) / D(i), j >= i   (D real valued)
  Subroutine k_divrows(n, U, ld, D)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(ld,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: x
    if (associated(kn_divrows)) then
       call kn_divrows(n, ld, U, D)
       return
    endif
    !$omp target teams distribute parallel do collapse(2) private(x)
    do j = 1, n
       do i = 1, n
          if (j >= i) then
             x = real(D(i))
             U(i,j) = U(i,j) / x
          endif
       enddo
    enddo
  end subroutine k_divrows

  ! Phase = prod_i U(i,i), times the permutation sign, conjugated for side L; cs(1) = Phase, cs(2) = 1/Phase.
  ! One serial loop on the device (N complex products, no transfer).
  ! cs(6) = det(U_new) = prod_i det(H_i) * cs(1): U_new = Q diag(Phase,1,..,1) with Q = H_1 ... H_n (tau = the QR reflector scalars)
  Subroutine k_phase(n, U, ld, sgn, cj, cs, tau)
    Implicit none
    Integer, intent(in) :: n, ld, sgn
    Logical, intent(in) :: cj
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n), tau(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Complex (Kind=Kind(0.d0)) :: ph, dq
    Integer :: i
    if (associated(kn_phase)) then
       call kn_phase(n, ld, U, sgn, cj, tau, cs)
       return
    endif
    !$omp target
    ph = cmplx(1.d0, 0.d0, kind(0.d0))
    dq = cmplx(1.d0, 0.d0, kind(0.d0))
    do i = 1, n
       ph = ph*U(i,i)
       dq = dq*refl_det(tau(i))
    enddo
    if (sgn < 0) ph = -ph
    if (cj) ph = conjg(ph)
    cs(1) = ph
    cs(2) = cmplx(1.d0, 0.d0, kind(0.d0)) / ph
    cs(6) = dq*ph
    !$omp end target
  end subroutine k_phase

  ! U(1,j) = cs(2) * U(1,j)   (ZSCAL of the first row of R with 1/Phase)
  Subroutine k_scale_row1(n, U, ld, cs)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(ld,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: cs(8)
    Integer :: j
    if (associated(kn_scale_row1)) then
       call kn_scale_row1(n, ld, U, cs)
       return
    endif
    !$omp target teams distribute parallel do
    do j = 1, n
       U(1,j) = cs(2)*U(1,j)
    enddo
  end subroutine k_scale_row1

  ! U(i,1) = cs(1) * U(i,1)   (ZSCAL of the first column of Q with Phase)
  Subroutine k_scale_col1(n, U, ld, cs)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(ld,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: cs(8)
    Integer :: i
    if (associated(kn_scale_col1)) then
       call kn_scale_col1(n, ld, U, cs)
       return
    endif
    !$omp target teams distribute parallel do
    do i = 1, n
       U(i,1) = cs(1)*U(i,1)
    enddo
  end subroutine k_scale_col1

  ! R(i,j) = U(i,j) for i <= j, else 0
  Subroutine k_triu(n, U, ld, R, ldr)
    Implicit none
    Integer, intent(in) :: n, ld, ldr
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: R(ldr,n)
    Integer :: i, j
    if (associated(kn_triu)) then
       call kn_triu(n, ld, U, ldr, R)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          if (i <= j) then
             R(i,j) = U(i,j)
          else
             R(i,j) = z0
          endif
       enddo
    enddo
  end subroutine k_triu

  ! W(i,j) = X(perm(i),j)        (ZLAPMR forward)
  Subroutine k_perm_rows(n, X, ldx, perm, W, ldw)
    Implicit none
    Integer, intent(in) :: n, ldx, ldw
    Integer, intent(in) :: perm(n)
    Complex (Kind=Kind(0.d0)), intent(in) :: X(ldx,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: W(ldw,n)
    Integer :: i, j
    if (associated(kn_perm)) then
       call kn_perm(0, n, X, ldx, perm, W, ldw)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          W(i,j) = X(perm(i),j)
       enddo
    enddo
  end subroutine k_perm_rows

  ! W(i,j) = X(i,perm(j))        (ZLAPMT forward)
  Subroutine k_perm_cols(n, X, ldx, perm, W, ldw)
    Implicit none
    Integer, intent(in) :: n, ldx, ldw
    Integer, intent(in) :: perm(n)
    Complex (Kind=Kind(0.d0)), intent(in) :: X(ldx,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: W(ldw,n)
    Integer :: i, j
    if (associated(kn_perm)) then
       call kn_perm(1, n, X, ldx, perm, W, ldw)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          W(i,j) = X(i,perm(j))
       enddo
    enddo
  end subroutine k_perm_cols

  ! W(perm(i),j) = X(i,j)        (ZLAPMR backward)
  Subroutine k_iperm_rows(n, X, ldx, perm, W, ldw)
    Implicit none
    Integer, intent(in) :: n, ldx, ldw
    Integer, intent(in) :: perm(n)
    Complex (Kind=Kind(0.d0)), intent(in) :: X(ldx,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: W(ldw,n)
    Integer :: i, j
    if (associated(kn_perm)) then
       call kn_perm(2, n, X, ldx, perm, W, ldw)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          W(perm(i),j) = X(i,j)
       enddo
    enddo
  end subroutine k_iperm_rows

  ! W(i,perm(j)) = X(i,j)        (ZLAPMT backward)
  Subroutine k_iperm_cols(n, X, ldx, perm, W, ldw)
    Implicit none
    Integer, intent(in) :: n, ldx, ldw
    Integer, intent(in) :: perm(n)
    Complex (Kind=Kind(0.d0)), intent(in) :: X(ldx,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: W(ldw,n)
    Integer :: i, j
    if (associated(kn_perm)) then
       call kn_perm(3, n, X, ldx, perm, W, ldw)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          W(i,perm(j)) = X(i,j)
       enddo
    enddo
  end subroutine k_iperm_cols

#if defined(STABLOG)
  ! W(i) = L(perm(i))
  Subroutine k_perm_vec(n, L, perm, W)
    Implicit none
    Integer, intent(in) :: n
    Integer, intent(in) :: perm(n)
    Real (Kind=Kind(0.d0)), intent(in) :: L(n)
    Real (Kind=Kind(0.d0)), intent(inout) :: W(n)
    Integer :: i
    if (associated(kn_perm_vec)) then
       call kn_perm_vec(n, L, perm, W)
       return
    endif
    !$omp target teams distribute parallel do
    do i = 1, n
       W(i) = L(perm(i))
    enddo
  end subroutine k_perm_vec
#endif

  ! B(i,j) = conjg(A(j,i))
  Subroutine k_ct(n, A, lda, B, ldb)
    Implicit none
    Integer, intent(in) :: n, lda, ldb
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: B(ldb,n)
    Integer :: i, j
    if (associated(kn_ct)) then
       call kn_ct(n, A, lda, B, ldb)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          B(i,j) = conjg(A(j,i))
       enddo
    enddo
  end subroutine k_ct

  ! A(i,j) = A(i,j) / D(i)   (complex division, as the CPU code)
  Subroutine k_rowdiv(n, A, lda, D)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    if (associated(kn_rowdiv)) then
       call kn_rowdiv(n, lda, A, D)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          A(i,j) = A(i,j) / D(i)
       enddo
    enddo
  end subroutine k_rowdiv

  ! A(i,j) = A(i,j) * (1/Re D(j))
  Subroutine k_colinv(n, A, lda, D)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: sv
    if (associated(kn_colinv)) then
       call kn_colinv(n, lda, A, D)
       return
    endif
    !$omp target teams distribute parallel do collapse(2) private(sv)
    do j = 1, n
       do i = 1, n
          sv = 1.d0 / real(D(j))
          A(i,j) = A(i,j) * sv
       enddo
    enddo
  end subroutine k_colinv

#if !defined(STABLOG)
  ! default CGR: T(i,j) = Dr(i) * T(i,j) * Dl(j) + RHS(i,j)
  Subroutine k_tpup(n, T, R, Dr, Dl)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: R(n,n), Dr(n), Dl(n)
    Integer :: i, j
    if (associated(kn_tpup)) then
       call kn_tpup(n, T, R, Dr, Dl)
       return
    endif
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          T(i,j) = Dr(i) * T(i,j) * Dl(j)
          T(i,j) = T(i,j) + R(i,j)
       enddo
    enddo
  end subroutine k_tpup

  ! gpu_stab_cgr_lu: T(i,j) = R(i,j) / max(Dr(i),1) / max(Dl(j),1) + min(Dr(i),1) * T(i,j) * min(Dl(j),1)   (D real, positive)
  Subroutine k_tpup_split(n, T, R, Dr, Dl)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: R(n,n), Dr(n), Dl(n)
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: xr, xl
    !$omp target teams distribute parallel do collapse(2) private(xr, xl)
    do j = 1, n
       do i = 1, n
          xr = real(Dr(i)); xl = real(Dl(j))
          T(i,j) = min(xr, 1.d0) * T(i,j) * min(xl, 1.d0)
          T(i,j) = T(i,j) + (R(i,j) / max(xr, 1.d0)) / max(xl, 1.d0)
       enddo
    enddo
  end subroutine k_tpup_split

  ! A(i,j) = A(i,j) / max(Re D(i), 1)
  Subroutine k_rowscale_imax(n, A, lda, D)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          A(i,j) = A(i,j) / max(real(D(i)), 1.d0)
       enddo
    enddo
  end subroutine k_rowscale_imax

  ! A(i,j) = A(i,j) / max(Re D(j), 1)
  Subroutine k_colscale_imax(n, A, lda, D)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          A(i,j) = A(i,j) / max(real(D(j)), 1.d0)
       enddo
    enddo
  end subroutine k_colscale_imax

  ! row interchanges of ZGETRF applied forward (ZLASWP, k = 1..n): A = P^T A; one column per thread
  Subroutine k_laswp_rows(n, A, lda, ipiv)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Integer, intent(in) :: ipiv(n)
    Integer :: j, k, p
    Complex (Kind=Kind(0.d0)) :: t
    !$omp target teams distribute parallel do private(k, p, t)
    do j = 1, n
       do k = 1, n
          p = ipiv(k)
          if (p /= k) then
             t = A(k,j); A(k,j) = A(p,j); A(p,j) = t
          endif
       enddo
    enddo
  end subroutine k_laswp_rows

  ! column interchanges of ZGETRF applied forward (k = 1..n): A = A P; one row per thread
  Subroutine k_laswp_cols(n, A, lda, ipiv)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Integer, intent(in) :: ipiv(n)
    Integer :: i, k, p
    Complex (Kind=Kind(0.d0)) :: t
    !$omp target teams distribute parallel do private(k, p, t)
    do i = 1, n
       do k = 1, n
          p = ipiv(k)
          if (p /= k) then
             t = A(i,k); A(i,k) = A(i,p); A(i,p) = t
          endif
       enddo
    enddo
  end subroutine k_laswp_cols

  ! gpu_stab_cgr_lu: cs(3) = base * pivot sign * prod_i A(i,i)/|A(i,i)| (conjugated for nvar 2: the LU is of T'^dagger);
  ! base = ph0 (host LU phase) or (dev = 1) the tracked cs(7).  A zero pivot gives cs(3) = 0.  cs(8) = min(cs(8), min|A_ii| /
  ! max|A_ii|) (running indicator).  r(10) = min|A_ii| / max|A_ii| of this call (0 if a pivot is zero or not finite), r(11) = 1
  ! if a pivot is zero or not finite (else 0): read by the host for the fallback decision of cgr_lu_solve.
  ! bad = 1: fault injection (phase sign flipped).  Serial loop, no transfer.
  Subroutine k_lu_phase(n, A, lda, ipiv, cs, r, nvar, bad, ph0, dev)
    Implicit none
    Integer, intent(in) :: n, lda, nvar, bad, dev
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,n)
    Integer, intent(in) :: ipiv(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Real (Kind=Kind(0.d0)), intent(inout) :: r(16)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph0
    Complex (Kind=Kind(0.d0)) :: ph, z
    Real (Kind=Kind(0.d0)) :: am, amin, amax, rr
    Integer :: i
    Logical :: zero
    !$omp target map(to: ph0)
    if (dev == 1) then
       ph = cs(7)
    else
       ph = ph0
    endif
    amin = 1.d300; amax = 0.d0; zero = .false.
    do i = 1, n
       am = abs(A(i,i))
       amin = min(amin, am); amax = max(amax, am)
       if (am == 0.d0 .or. is_nonfinite(real(A(i,i))) .or. is_nonfinite(aimag(A(i,i))) .or. is_nonfinite(am)) then
          zero = .true.
       else
          z = A(i,i)/am
          if (nvar /= 1) z = conjg(z)
          ph = ph*z
       endif
       if (ipiv(i) /= i) ph = -ph
    enddo
    if (zero) ph = cmplx(0.d0, 0.d0, kind(0.d0))
    if (bad == 1) ph = -ph
    cs(3) = ph
    rr = 0.d0
    if (amax > 0.d0) rr = amin/amax
    if (rr < real(cs(8))) cs(8) = cmplx(rr, 0.d0, kind(0.d0))
    if (zero) rr = 0.d0
    r(10) = rr
    r(11) = merge(1.d0, 0.d0, zero)
    !$omp end target
  end subroutine k_lu_phase

  ! negative control (ALF_GPU_FAULT_STAB=perm, gpu_stab_cgr_lu): a wrong first pivot (still a valid ZGETRF pivot vector)
  Subroutine k_fault_ipiv(n, ipiv)
    Implicit none
    Integer, intent(in) :: n
    Integer, intent(inout) :: ipiv(n)
    !$omp target
    if (ipiv(1) == 1) then
       ipiv(1) = 2
    else
       ipiv(1) = 1
    endif
    !$omp end target
  end subroutine k_fault_ipiv

#if defined(STAB3)
  ! STAB3 CGR: the four cases of cgr1_mod (scales > 1 enter as 1/D, so no product of two large scales is formed)
  Subroutine k_tpup_stab3(n, T, R, Dr, Dl)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: R(n,n), Dr(n), Dl(n)
    Integer :: i, j
    Complex (Kind=Kind(0.d0)) :: dup, dlj
    !$omp target teams distribute parallel do collapse(2) private(dup, dlj)
    do j = 1, n
       do i = 1, n
          if (real(Dr(i)) <= 1.d0) then
             dup = Dr(i)
          else
             dup = 1.d0/Dr(i)
          endif
          if (real(Dl(j)) <= 1.d0) then
             dlj = Dl(j)
             if (real(Dr(i)) <= 1.d0) then
                T(i,j) = R(i,j) + Dr(i)*Dl(j)*T(i,j)
             else
                T(i,j) = dup*R(i,j) + dlj*T(i,j)
             endif
          else
             dlj = 1.d0/Dl(j)
             if (real(Dr(i)) <= 1.d0) then
                T(i,j) = dlj*R(i,j) + dup*T(i,j)
             else
                T(i,j) = R(i,j)/Dr(i)/Dl(j) + T(i,j)
             endif
          endif
       enddo
    enddo
  end subroutine k_tpup_stab3

  ! STAB3 rows: A(i,:) *= 1/D(i) if Re D(i) > 1
  Subroutine k_rowscale_d(n, A, lda, D)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          if (real(D(i)) > 1.d0) A(i,j) = (1.d0/D(i)) * A(i,j)
       enddo
    enddo
  end subroutine k_rowscale_d

  ! STAB3 columns: A(:,j) *= 1/D(j) if Re D(j) > 1
  Subroutine k_colscale_d(n, A, lda, D)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          if (real(D(j)) > 1.d0) A(i,j) = (1.d0/D(j)) * A(i,j)
       enddo
    enddo
  end subroutine k_colscale_d
#endif
#else
  ! STABLOG CGR: the four cases of cgr1_mod (exponent signs chosen so that no exp overflows)
  Subroutine k_tpup_log(n, T, R, Lr, Ll)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: R(n,n)
    Real (Kind=Kind(0.d0)), intent(in) :: Lr(n), Ll(n)
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: lr_i, ll_j
    Complex (Kind=Kind(0.d0)) :: dup, dlj
    !$omp target teams distribute parallel do collapse(2) private(lr_i, ll_j, dup, dlj)
    do j = 1, n
       do i = 1, n
          lr_i = Lr(i); ll_j = Ll(j)
          if (lr_i <= 0.d0) then
             dup = cmplx(exp(lr_i), 0.d0, kind(0.d0))
          else
             dup = cmplx(exp(-lr_i), 0.d0, kind(0.d0))
          endif
          if (ll_j <= 0.d0) then
             dlj = cmplx(exp(ll_j), 0.d0, kind(0.d0))
             if (lr_i <= 0.d0) then
                T(i,j) = R(i,j) + cmplx(exp(lr_i+ll_j), 0.d0, kind(0.d0))*T(i,j)
             else
                T(i,j) = dup*R(i,j) + dlj*T(i,j)
             endif
          else
             dlj = cmplx(exp(-ll_j), 0.d0, kind(0.d0))
             if (lr_i <= 0.d0) then
                T(i,j) = dlj*R(i,j) + dup*T(i,j)
             else
                T(i,j) = cmplx(exp(-lr_i-ll_j), 0.d0, kind(0.d0))*R(i,j) + T(i,j)
             endif
          endif
       enddo
    enddo
  end subroutine k_tpup_log

  ! rows: A(j,:) *= exp(-L(j)) if L(j) > 0
  Subroutine k_rowscale_log(n, A, lda, L)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Real (Kind=Kind(0.d0)), intent(in) :: L(n)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          if (L(i) > 0.d0) A(i,j) = cmplx(exp(-L(i)), 0.d0, kind(0.d0)) * A(i,j)
       enddo
    enddo
  end subroutine k_rowscale_log

  ! columns: A(:,j) *= exp(-L(j)) if L(j) > 0
  Subroutine k_colscale_log(n, A, lda, L)
    Implicit none
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(inout) :: A(lda,n)
    Real (Kind=Kind(0.d0)), intent(in) :: L(n)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          if (L(j) > 0.d0) A(i,j) = cmplx(exp(-L(j)), 0.d0, kind(0.d0)) * A(i,j)
       enddo
    enddo
  end subroutine k_colscale_log
#endif

  ! cs(3) = ph0 * permutation sign * prod_i (R_ii phase) * reflector determinants   (cgr1_mod, after the QR); serial loop.
  ! ph0 = conj(det(U_R^dagger U_L))/|.| (host, from the LU), passed by value, or (dev = 1) the tracked phase cs(7) on the device.
  ! bad = 1: fault injection (phase sign flipped)
  Subroutine k_cgr_phase(n, T, ld, tau, cs, nvar, sgn, bad, ph0, dev)
    Implicit none
    Integer, intent(in) :: n, ld, nvar, sgn, bad, dev
    Complex (Kind=Kind(0.d0)), intent(in) :: T(ld,n), tau(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph0
    Complex (Kind=Kind(0.d0)) :: ph, z
    Real (Kind=Kind(0.d0)) :: x
    Integer :: i
    if (associated(kn_cgr_phase)) then
       call kn_cgr_phase(n, ld, T, tau, cs, nvar, sgn, bad, ph0, dev)
       return
    endif
    ! map(to:): nvfortran 25.7 drops the imaginary part of an implicitly firstprivate complex scalar in a serial target region
    ! (KNOWN_ISSUES G5)
    !$omp target map(to: ph0)
    if (dev == 1) then
       ph = cs(7)
    else
       ph = ph0
    endif
    if (sgn < 0) ph = -ph
    do i = 1, n
       z = tau(i)
       if (nvar == 1) then
          ph = ph * T(i,i)/abs(T(i,i))
       else
          ph = ph * conjg(T(i,i))/abs(T(i,i))
          z = conjg(z)
       endif
       if (z /= cmplx(0.d0, 0.d0, kind(0.d0))) then
          x = abs(z)
          z = 1.d0 - 2.d0 * (z/x) * (real(z)/x)
          ph = ph * z/abs(z)
       endif
    enddo
    if (bad == 1) ph = -ph
    cs(3) = ph
    !$omp end target
  end subroutine k_cgr_phase

  ! scale test: r(1) = number of NaN or Inf scales, r(2) = Re D(1), r(3) = Re D(n)
  Subroutine k_testscale(n, D, r)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Real (Kind=Kind(0.d0)), intent(inout) :: r(16)
    Integer :: i, nn
    Real (Kind=Kind(0.d0)) :: a, b
    if (associated(kn_testscale)) then
       call kn_testscale(n, D, r, merge(1, 0, fault == 3))
       return
    endif
    nn = 0
    !$omp target teams distribute parallel do reduction(+:nn) private(a, b)
    do i = 1, n
       a = real(D(i)); b = aimag(D(i))
       if (is_nonfinite(a) .or. is_nonfinite(b)) nn = nn + 1
    enddo
    if (fault == 3) nn = nn + 1                             ! negative control (ALF_GPU_FAULT_STAB=nan)
    !$omp target
    r(1) = real(nn, kind(0.d0))
    r(2) = real(D(1))
    r(3) = real(D(n))
    !$omp end target
  end subroutine k_testscale

  ! precision check: r(4) = max |A-B|, r(5) = sum |A-B|, r(6)/r(7) = number of NaN or Inf entries in A / B (not in max/sum)
  Subroutine k_prec(n, A, B, r)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: A(n,n), B(n,n)
    Real (Kind=Kind(0.d0)), intent(inout) :: r(16)
    Integer :: i, j, na, nb
    Real (Kind=Kind(0.d0)) :: xm, xs, d, cs
    Logical :: fa, fb
    if (associated(kn_prec)) then
       call kn_prec(n, A, B, r)
       return
    endif
    xm = 0.d0; xs = 0.d0; na = 0; nb = 0
    ! the sum has a fixed order: one thread per column sums serially into st_pw(j), then one thread adds the n column
    ! sums in order (max and the integer counts are order independent and stay reductions)
    !$omp target teams distribute parallel do reduction(max:xm) reduction(+:na, nb) private(i, d, fa, fb, cs)
    do j = 1, n
       cs = 0.d0
       do i = 1, n
          fa = is_nonfinite(real(A(i,j))) .or. is_nonfinite(aimag(A(i,j)))
          fb = is_nonfinite(real(B(i,j))) .or. is_nonfinite(aimag(B(i,j)))
          if (fa) na = na + 1
          if (fb) nb = nb + 1
          if (.not. (fa .or. fb)) then
             d = abs(A(i,j) - B(i,j))
             cs = cs + d
             xm = max(xm, d)
          endif
       enddo
       st_pw(j) = cs
    enddo
    !$omp target
    xs = 0.d0
    do j = 1, n
       xs = xs + st_pw(j)
    enddo
    r(5) = xs
    !$omp end target
    !$omp target
    r(4) = xm
    r(6) = real(na, kind(0.d0))
    r(7) = real(nb, kind(0.d0))
    !$omp end target
  end subroutine k_prec

  ! true for NaN and +-Inf (bit test on the exponent; comparisons are folded away under -ffast-math)
  !> .true. if the scales of a UDV state (D, or L with STABLOG) are all finite (bit test, no FP exception)
  Logical function state_finite(st)
    Implicit none
    Class (UDV_State), intent(in) :: st
    Integer :: i
    state_finite = .true.
#if defined(STABLOG)
    do i = 1, size(st%L)
       if (is_nonfinite(st%L(i))) state_finite = .false.
    enddo
#else
    do i = 1, size(st%D)
       if (is_nonfinite(real(st%D(i))) .or. is_nonfinite(aimag(st%D(i)))) state_finite = .false.
    enddo
#endif
  end function state_finite

  Logical function is_nonfinite(x)
    Implicit none
    !$omp declare target
    Real (Kind=Kind(0.d0)), intent(in) :: x
    Integer(int64), parameter :: expmask = int(z'7FF0000000000000', int64)
    Integer(int64) :: b
    b = transfer(x, 0_int64)
    is_nonfinite = (iand(b, expmask) == expmask)
  end function is_nonfinite

  ! EXPONENT(x) of a normal x > 0 from the bit pattern (x = f 2^e, f in [0.5, 1)); device-safe (no Fortran runtime call)
  Integer function bits_exponent(x)
    Implicit none
    !$omp declare target
    Real (Kind=Kind(0.d0)), intent(in) :: x
    bits_exponent = int(iand(shiftr(transfer(x, 0_int64), 52), int(z'7FF', int64))) - 1022
  end function bits_exponent

  ! 2^e for -1022 <= e <= 1023 (a normal power of two) from the bit pattern; device-safe
  Real (Kind=Kind(0.d0)) function bits_pow2(e)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: e
    bits_pow2 = transfer(shiftl(int(e + 1023, int64), 52), 0.d0)
  end function bits_pow2

#if defined(STABLOG)
  ! out(j) = log(|U(:,j)|_2) + L(j)   (the CPU's tmpnorm); scaled norm
  Subroutine k_lognorm(n, U, ld, L, out)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n)
    Real (Kind=Kind(0.d0)), intent(in) :: L(n)
    Real (Kind=Kind(0.d0)), intent(inout) :: out(n)
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: mx, s, v
    ! one thread per column, serial sums (fixed order; a device reduction combines in an unspecified order)
    !$omp target teams distribute parallel do private(i, mx, s, v)
    do j = 1, n
       mx = 0.d0
       do i = 1, n
          mx = max(mx, abs(real(U(i,j))), abs(aimag(U(i,j))))
       enddo
       s = 0.d0
       if (mx > 0.d0) then
          do i = 1, n
             v = real(U(i,j)) / mx
             s = s + v*v
             v = aimag(U(i,j)) / mx
             s = s + v*v
          enddo
          out(j) = log(mx*sqrt(s)) + L(j)
       else
          out(j) = -huge(1.d0)           ! CPU: log(0) = -Inf
       endif
    enddo
  end subroutine k_lognorm

  ! after the QR: U(i,j) *= exp(L(j) - L(i)) for j > i, then L(i) = log(Re D(i)) + L(i)
  Subroutine k_stablog_scale(n, U, ld, L, D)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(ld,n)
    Real (Kind=Kind(0.d0)), intent(inout) :: L(n)
    Complex (Kind=Kind(0.d0)), intent(in) :: D(n)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, n
          if (j > i) U(i,j) = U(i,j) * cmplx(exp(L(j)-L(i)), 0.d0, kind(0.d0))
       enddo
    enddo
    !$omp target teams distribute parallel do
    do i = 1, n
       L(i) = log(real(D(i))) + L(i)
    enddo
  end subroutine k_stablog_scale
#endif

!====================================================================
!  Hook and self-test
!====================================================================
!--------------------------------------------------------------------
!> @brief
!> Debug hook of Setup_gpu: arms the fault of ALF_GPU_FAULT_STAB (perm|phase|nan|det) and runs the self-test when
!> ALF_GPU_SELFTEST=3.  The self-test leaves the device slots dirty: afterwards they are reset to the identity states.
!--------------------------------------------------------------------
  Subroutine gpu_stab_hook()
    Implicit none
    Character (len=64) :: f
    Integer :: st, ib
    if (.not. gpu_stab_on) return
    if (gpu_env_get('ALF_GPU_FAULT_STAB', f)) then
       select case (trim(f))
       case ('perm');  fault = 1
       case ('phase'); fault = 2
       case ('nan');   fault = 3
       case ('det');   fault = 4
       case ('lusing'); fault = 5                          ! gpu_stab_cgr_lu test hook: every LU treated as singular (fallback)
       case ('lucond'); fault = 6                          ! gpu_stab_cgr_lu test hook: every LU below LU_COND_MIN (fallback)
       end select
       if ((fault == 5 .or. fault == 6) .and. .not. lu_on) then
          write(error_unit,*) 'Error: ALF_GPU_FAULT_STAB = '//trim(f)//' needs gpu_stab_cgr_lu (it would act on nothing, refused)'
          call info_line('GPU error: ALF_GPU_FAULT_STAB = '//trim(f)//' needs gpu_stab_cgr_lu')
          call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       endif
    endif
    if (gpu_env_is('ALF_GPU_SELFTEST', '3')) then
       if (s_proj) then
          call gpu_stab_selftest_proj()
       else
          call gpu_stab_selftest()
       endif
       do st = 1, s_nfe
          call gpu_stab_reset_l(st); call gpu_stab_reset_r(st)
          do ib = 1, s_nstm
             call gpu_stab_reset_st(ib, st)
          enddo
       enddo
    endif
  end subroutine gpu_stab_hook

  Subroutine say(line)
    Implicit none
    Character (len=*), intent(in) :: line
    call info_line(line)
    write(output_unit,'(1X,A)') trim(line)
  end subroutine say

  ! download / upload the state of a device slot to / from a host UDV_State object (self-test only)
  Subroutine dl_state(slot, nfe, ust)
    Implicit none
    Integer, intent(in) :: slot, nfe
    Class (UDV_State), intent(inout) :: ust
    ! self-test: D->H of the device state, the host oracle starts from it
    call Sync_to_host('self-test', size(udw_U,1)*size(udw_U,2), udw_U(1,1,slot,nfe))
    call Sync_to_host('self-test', size(udw_V,1)*size(udw_V,2), udw_V(1,1,slot,nfe))
    ust%U = udw_U(:,:,slot,nfe); ust%V = udw_V(:,:,slot,nfe)
    ! G8: the host object also needs the tracked det(U) of the device U.  Without it ust%det_U keeps the value of the host
    ! decomposition (hr: same block, other pivots; hl: an earlier block), and the host CGR of the self-test returned another phase for models
    ! with a complex phase (N_SUN = 2: Hubbard SU(2), Kondo, Spin_Peierls), although G agreed.
    call Sync_to_host('self-test', 1, udw_det(slot,nfe))
    ! (so the host CGR phase of the default mode is no independent check of det tracking: the tests ending in -lu use ALF_CGR_LU=1)
    ust%det_U = udw_det(slot,nfe); ust%det_ok = w_det_ok(slot,nfe)
#if defined(STABLOG)
    call Sync_to_host_r('self-test', size(udw_L,1), udw_L(1,slot,nfe))
    ust%L = udw_L(:,slot,nfe)
#else
    call Sync_to_host('self-test', size(udw_D,1), udw_D(1,slot,nfe))
    ust%D = udw_D(:,slot,nfe)
#endif
  end subroutine dl_state

  ! relative difference of two states: U, V (max |a-b| / max |b|), scales (componentwise relative, D; L absolute), and the
  ! matrix the state represents (U D V for side R, U D V^dagger for side L; default stabilisation only): invariant under the
  ! choice of the pivots
  Subroutine state_diff(a, b, dU, dV, dS, dP)
    Implicit none
    Class (UDV_State), intent(in) :: a, b
    Real (Kind=Kind(0.d0)), intent(out) :: dU, dV, dS, dP
    Integer :: i
    Real (Kind=Kind(0.d0)) :: d
    Complex (Kind=Kind(0.d0)), Allocatable :: Ma(:,:), Mb(:,:)
    dU = rel_diff(a%U, b%U)
    dV = rel_diff(a%V, b%V)
    dS = 0.d0
    dP = 0.d0
#if defined(STABLOG)
    do i = 1, size(a%L)
       if (.not. (is_finite(a%L(i)) .and. is_finite(b%L(i)))) then
          dS = huge(1.d0)
       else
          d = abs(a%L(i) - b%L(i)); if (d > dS) dS = d
       endif
    enddo
#else
    do i = 1, size(a%D)
       if (.not. (finite_c(a%D(i)) .and. finite_c(b%D(i)))) then
          dS = huge(1.d0)
       else
          d = abs(a%D(i) - b%D(i)) / max(abs(b%D(i)), tiny(1.d0)); if (d > dS) dS = d
       endif
    enddo
    allocate(Ma(size(a%U,1),size(a%V,1)), Mb(size(a%U,1),size(a%V,1)))
    Ma = represented(a); Mb = represented(b)
    dP = rel_diff(Ma, Mb)
    deallocate(Ma, Mb)
#endif
  end subroutine state_diff

#if !defined(STABLOG)
  function represented(a) result(M)
    Implicit none
    Class (UDV_State), intent(in) :: a
    Complex (Kind=Kind(0.d0)) :: M(size(a%U,1),size(a%V,1))
    Complex (Kind=Kind(0.d0)) :: UD(size(a%U,1),size(a%U,2))
    Integer :: j
    do j = 1, size(a%U,2)
       UD(:,j) = a%U(:,j)*a%D(j)
    enddo
    if (a%side == 'R' .or. a%side == 'r') then
       M = matmul(UD, a%V)
    else
       M = matmul(UD, conjg(transpose(a%V)))
    endif
  end function represented
#endif

  Subroutine mx(m, d)
    Implicit none
    Real (Kind=Kind(0.d0)), intent(inout) :: m
    Real (Kind=Kind(0.d0)), intent(in) :: d
    if (.not. is_finite(d)) then
       m = huge(1.d0)
    else if (d > m) then
       m = d
    endif
  end subroutine mx

  ! hp = a with the random matrix B = A + 1e-3 * noise
  Subroutine rand_perturb(A, B, seed)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: A(:,:)
    Complex (Kind=Kind(0.d0)), intent(out) :: B(:,:)
    Integer(int64), intent(inout) :: seed
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: re, im
    do j = 1, size(A,2)
       do i = 1, size(A,1)
          re = rnd(seed); im = rnd(seed)
          B(i,j) = A(i,j) + 1.d-3*cmplx(re, im, kind(0.d0))
       enddo
    enddo
  end subroutine rand_perturb

  ! device reduction of (A, B) next to the host COMPARE of the same matrices
  Subroutine dev_check_prec(A, B, xmax_h, xmean_h, xmax_d, xsum_d, nna, nnb)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: A(s_N,s_N), B(s_N,s_N)
    Real (Kind=Kind(0.d0)), intent(out) :: xmax_h, xmean_h, xmax_d, xsum_d
    Integer, intent(out) :: nna, nnb
    call COMPARE(A, B, xmax_h, xmean_h)
    st_Gn = A; st_Gt = B
    ! self-test: H->D of the two matrices of the reduction test
    call Sync_to_device('self-test', size(st_Gn), st_Gn)
    call Sync_to_device('self-test', size(st_Gt), st_Gt)
    call dev_prec(s_N, st_Gn, st_Gt, xmax_d, xsum_d, nna, nnb)
  end subroutine dev_check_prec

!--------------------------------------------------------------------
!> @brief
!> Self-test (ALF_GPU_SELFTEST=3): the fixed initial fields; one pass of the sweep.
!> @details
!> Left chain WRAPUL + decompose for NST = NSTM-1 .. 1, right chain WRAPUR + decompose for NST = 1 .. NSTM, and at every
!> stabilisation point CGR (NVAR = 1 and 2) from the states exchanged as in the sweep, each against the upstream host routines
!> (WRAPUL/WRAPUR/decompose/CGR on host UDV_State objects that hold the same input) and the precision reduction against
!> COMPARE.  Every block starts from the same input on both sides.  Compared: G and the CGR phase (tolerance 1e-10), the
!> matrix represented by the decomposed state U D V (default stabilisation; invariant under the choice of the pivots), and,
!> in a build whose host decomposition makes the same pivots (STABLOG, or -DQR_PREPIVOT), U, V and the scales one by one.
!> A failure ends the run with "GPU self-test FAILED".
!--------------------------------------------------------------------
  Subroutine gpu_stab_selftest()
    Implicit none
    Real (Kind=Kind(0.d0)), parameter :: tol = 1.d-10, tolr = 1.d-12
    Class (UDV_State), Allocatable :: hl(:), hr(:), dl_(:), dr_(:)
    Integer :: nfe, nf, nst, nvar, N
    Integer :: NT1, NT
    Real (Kind=Kind(0.d0)) :: dU, dV, dS, dP, mu(2), mv(2), ms(2), mp(2), mg(2), mph(2), d, xmax_h, xmean_h, xmax_d, xsum_d
    Real (Kind=Kind(0.d0)) :: dpr(4)
    Complex (Kind=Kind(0.d0)), Allocatable :: Gh(:,:), Gd(:,:,:), Gp(:,:)
    Complex (Kind=Kind(0.d0)) :: ph_h, ph_d
    Integer(int64) :: seed
    Integer :: nna, nnb, nblk(2)
    Logical :: same_pivots
    Character (len=512) :: line
    Integer :: mode_save, ncmp_save
    Real (Kind=Kind(0.d0)) :: maxdiff_save

    N = s_N
    seed = 20251101_int64
    in_selftest = .true.
    ! the self-test runs in check mode whatever the module default is: the tracked phase is used and compared with the LU phase
    mode_save = cgr_mode; ncmp_save = ph_ncmp; maxdiff_save = ph_maxdiff
    cgr_mode = 2; ph_ncmp = 0; ph_maxdiff = 0.d0
#if defined(STABLOG) || defined(QR_PREPIVOT)
    same_pivots = .true.
#else
    same_pivots = .false.
#endif
    call say('GPU stabilization self-test (step 1d) start')
    allocate(hl(s_nfe), hr(s_nfe), dl_(s_nfe), dr_(s_nfe))
    allocate(Gh(N,N), Gp(N,N), Gd(N,N,N_FL))
    mu = 0.d0; mv = 0.d0; ms = 0.d0; mp = 0.d0; mg = 0.d0; mph = 0.d0; dpr = 0.d0; nblk = 0
    do nfe = 1, s_nfe
       call hl(nfe)%init(N, 'l'); call hr(nfe)%init(N, 'r')
       call dl_(nfe)%init(N, 'l'); call dr_(nfe)%init(N, 'r')
       call gpu_stab_reset_l(nfe); call gpu_stab_reset_r(nfe)
       call gpu_stab_reset_st(s_nstm, nfe)
    enddo
    ! ---- left chain
    do nst = s_nstm-1, 1, -1
       NT1 = s_nt(nst+1); NT = s_nt(nst)
       do nfe = 1, s_nfe
          call dl_state(1, nfe, hl(nfe))               ! the host oracle starts from the device input
          ! a non-finite device state fails here: the host decomposition would trap on it (-ffpe-trap, CI debug job)
          if (.not. state_finite(hl(nfe))) call selftest_fail('stab: non-finite scales in the device state (WRAPUL + decompose)')
       enddo
       call WRAPUL(NT1, NT, hl)
       call gpu_stab_wrapul(NT1, NT)
       do nfe = 1, s_nfe
          call dl_state(1, nfe, dl_(nfe))              ! device result for the comparison
          call state_diff(dl_(nfe), hl(nfe), dU, dV, dS, dP)
          call mx(mu(1), dU); call mx(mv(1), dV); call mx(ms(1), dS); call mx(mp(1), dP)
          call gpu_stab_store_l(nst, nfe)
       enddo
       nblk(1) = nblk(1) + 1
    enddo
    write(line,'(A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES8.1)') 'GPU stab self-test WRAPUL+decompose over ', nblk(1), &
         & ' blocks: max rel diff U ', mu(1), ', V ', mv(1), ', scales ', ms(1), ', represented matrix ', mp(1), ' (tol ', tol
    call say(line)
    ! fail before the right chain uses the stored left states (a NaN in them would stop CGR with another message)
    if (.not. (mp(1) <= tol)) call selftest_fail('stab: WRAPUL + decompose (represented matrix)')
    if (same_pivots) then
       if (.not. (mu(1) <= tol .and. mv(1) <= tol .and. ms(1) <= tol)) call selftest_fail('stab: WRAPUL + decompose')
    endif
    ! ---- right chain with CGR at every stabilisation point
    do nst = 1, s_nstm
       NT1 = s_nt(nst-1); NT = s_nt(nst)
       do nfe = 1, s_nfe
          call dl_state(2, nfe, hr(nfe))
       enddo
       call WRAPUR(NT1, NT, hr)
       call gpu_stab_wrapur(NT1, NT)
       do nfe = 1, s_nfe
          call dl_state(2, nfe, dr_(nfe))
          call state_diff(dr_(nfe), hr(nfe), dU, dV, dS, dP)
          call mx(mu(2), dU); call mx(mv(2), dV); call mx(ms(2), dS); call mx(mp(2), dP)
       enddo
       nblk(2) = nblk(2) + 1
       ! CGR as in the sweep: udvl = udvst(NST), udvst(NST) = udvr (device), then compare with the host CGR on the same states
       do nfe = 1, s_nfe
          nf = Calc_Fl_map(nfe)
          call gpu_stab_exchange(nst, nfe, .true., hr(nfe))   ! (the host object is only written in the backward direction)
          call dl_state(1, nfe, hl(nfe))
          call dl_state(2, nfe, hr(nfe))
          do nvar = 1, 2
             call CGR(ph_h, nvar, Gh, hr(nfe), hl(nfe))
             call gpu_stab_cgr(nfe, nf, nvar, Gd, ph_d, .false.)
             d = rel_diff(Gd(:,:,nf), Gh)
             call mx(mg(nvar), d)
             call mx(mph(nvar), abs(ph_d - ph_h))
             ! precision reduction vs COMPARE: (new G, reference G) and (new G, G + noise of order 1e-3)
             call rand_perturb(Gh, Gp, seed)
             call dev_check_prec(Gd(:,:,nf), Gh, xmax_h, xmean_h, xmax_d, xsum_d, nna, nnb)
             call mx(dpr(1), abs(xmax_d - xmax_h) / max(xmax_h, tiny(1.d0)))
             call mx(dpr(2), abs(xsum_d/dble(N*N) - xmean_h) / max(xmean_h, tiny(1.d0)))
             call dev_check_prec(Gd(:,:,nf), Gp, xmax_h, xmean_h, xmax_d, xsum_d, nna, nnb)
             call mx(dpr(3), abs(xmax_d - xmax_h) / max(xmax_h, tiny(1.d0)))
             call mx(dpr(4), abs(xsum_d/dble(N*N) - xmean_h) / max(xmean_h, tiny(1.d0)))
             if (nna /= 0 .or. nnb /= 0) call selftest_fail('stab: non-finite count of the precision reduction')
          enddo
       enddo
    enddo
    write(line,'(A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES8.1)') 'GPU stab self-test WRAPUR+decompose over ', nblk(2), &
         & ' blocks: max rel diff U ', mu(2), ', V ', mv(2), ', scales ', ms(2), ', represented matrix ', mp(2), ' (tol ', tol
    call say(line)
    write(line,'(A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3,A,ES8.1)') 'GPU stab self-test CGR at ', nblk(2), &
         & ' stabilization points x flavours: max rel diff G NVAR=1 ', mg(1), ', NVAR=2 ', mg(2), '; phase NVAR=1 ', mph(1), &
         & ', NVAR=2 ', mph(2), ' (tol ', tol
    call say(line)
    write(line,'(A,I0,A,ES10.3,A,ES8.1)') 'GPU stab self-test CGR phase, tracked det(U) against the LU phase over ', ph_ncmp, &
         & ' calls: max difference ', ph_maxdiff, ' (limit ', PH_ABORT
    call say(trim(line)//')')
    write(line,'(A,ES10.3,A,ES10.3,A,ES10.3,A,ES8.1)') 'GPU stab self-test precision reduction vs COMPARE: rel diff max/mean ', &
         & dpr(1), ' / ', dpr(2), ' (G vs G_ref), ', max(dpr(3),dpr(4)), ' (G vs perturbed) (tol ', tolr
    call say(line)
    if (.not. (mp(1) <= tol .and. mp(2) <= tol)) call selftest_fail('stab: WRAPUL/WRAPUR + decompose (represented matrix)')
    if (same_pivots) then
       if (.not. (mu(1) <= tol .and. mv(1) <= tol .and. ms(1) <= tol .and. mu(2) <= tol .and. mv(2) <= tol .and. ms(2) <= tol)) &
            & call selftest_fail('stab: WRAPUL/WRAPUR + decompose')
    endif
    if (.not. (mg(1) <= tol .and. mg(2) <= tol .and. mph(1) <= tol .and. mph(2) <= tol)) call selftest_fail('stab: CGR')
    if (.not. (dpr(1) <= tolr .and. dpr(2) <= tolr .and. dpr(3) <= tolr .and. dpr(4) <= tolr)) &
         & call selftest_fail('stab: precision reduction')
    do nfe = 1, s_nfe
       call hl(nfe)%dealloc; call hr(nfe)%dealloc; call dl_(nfe)%dealloc; call dr_(nfe)%dealloc
    enddo
    deallocate(hl, hr, dl_, dr_, Gh, Gp, Gd)
    in_selftest = .false.
    cgr_mode = mode_save; ph_ncmp = ncmp_save; ph_maxdiff = maxdiff_save
    call say('GPU stab self-test PASSED')
  end subroutine gpu_stab_selftest

!====================================================================
!  Projector code (Projector = .T.): every U is Ndim x N_part (the first s_nc(nfe) columns of its slot), no V, no tracked det;
!  CGRP in place of CGR.  Finite-temperature runs never reach these routines (s_proj = .false.).
!====================================================================
!> @brief Projector setup: N_part per flavour (s_nc), WF_L%P and WF_R%P uploaded once (p_wf), CGRP buffers.
  Subroutine proj_setup()
    Implicit none
    Integer :: nfe, nf, np
    s_npm = 0
    do nfe = 1, s_nfe
       nf = Calc_Fl_map(nfe)
       s_nc(nfe) = size(WF_R(nf)%P, 2)
       if (size(WF_L(nf)%P, 2) /= s_nc(nfe) .or. size(WF_L(nf)%P, 1) /= s_N .or. size(WF_R(nf)%P, 1) /= s_N) then
          write(error_unit,*) 'GPU stabilisation (projector): WF_L and WF_R of flavour ', nf, ' differ in shape'
          call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       endif
       s_npm = max(s_npm, s_nc(nfe))
    enddo
    allocate(p_wf(s_N, s_npm, 2, s_nfe), p_S(s_npm, s_npm), p_R(s_npm, s_N))
    p_wf = z0
    do nfe = 1, s_nfe
       nf = Calc_Fl_map(nfe); np = s_nc(nfe)
       p_wf(:,1:np,1,nfe) = WF_L(nf)%P
       p_wf(:,1:np,2,nfe) = WF_R(nf)%P
    enddo
    ! H->D once: the trial wave functions (resets of the sweeps)
    call Dev_map_proj()
  end subroutine proj_setup

!> @brief Projector decompose of an Ndim x np state (decompose_UDV_state without V): QR, U = Q, column 1 times the phase.
!> @details Pre-pivoted QR (la_zqrpp; the CPU uses ZGEQP3, or a log-norm sort in STABLOG builds): another pivot order only
!> changes U by a matrix of positive determinant (Q R P^-1 times the phase of det R P^-1), so CGRP's G and phase are the same.
  Subroutine dev_decompose_p(side, np, U)
    Implicit none
    Character (len=1), intent(in) :: side
    Integer, intent(in) :: np
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(s_N,s_N)
    Integer :: n, sgn, info
    Complex (Kind=Kind(0.d0)) :: ph1

    n = s_N
    call la_zqrpp(n, np, U, n, st_ipvt, st_tau, st_work, s_lw, info)
    if (info /= 0) call lapack_fail('decompose (projector): la_zqrpp (-101: NaN or Inf in the matrix to decompose)', info)
    call fault_perm()
    call k_diagabs(np, U, n, st_Dl)
    call k_divrows(np, U, n, st_Dl)                       ! R(i,j) /= |R(i,i)| (QDRP_decompose)
    ph1 = z1
    call Pivot_phase(ph1, st_ipvt, np)
    sgn = nint(real(ph1))
    call k_phase(np, U, n, sgn, .not. (side == 'R' .or. side == 'r'), st_c, st_tau)
    call k_ident(n, sC, n)
    call la_zunmqr('L', 'N', n, np, np, U, n, st_tau, sC, n, st_work, s_lw, info)   ! Q (first np columns)
    if (info /= 0) call lapack_fail('decompose (projector): zunmqr', info)
    call k_copy_c(n*np, sC, U)
    call k_scale_col1(n, U, n, st_c)                      ! first column of U times the phase
  end subroutine dev_decompose_p

!> @brief CGRP (cgr1_mod) on the device states of flavour nfe: S = U_L^dagger U_R, G = 1 - U_R S^-1 U_L^dagger -> st_Gn,
!> phase of the LU of S -> st_c(3).
!> @details The LU of S (np x np) runs on host LAPACK (16 np^2 B each way): the phase is CGRP's loop bit for bit, the pivots
!> become one row permutation, applied while R = U_L^dagger is formed; the two triangular solves (= ZGETRS) and the GEMM run
!> on the device.
  Subroutine dev_cgrp(nfe)
    Implicit none
    Integer, intent(in) :: nfe
    Integer :: n, np, ld, i, j, info
    Complex (Kind=Kind(0.d0)), Allocatable :: hS(:,:)
    Integer, Allocatable :: hp(:)
    Complex (Kind=Kind(0.d0)) :: ph

    n = s_N; np = s_nc(nfe); ld = s_npm
    call la_zgemm('C', 'N', np, np, n, z1, udw_U(1,1,1,nfe), n, udw_U(1,1,2,nfe), n, z0, p_S, ld)
    call la_device_sync()                                 ! (CUDA) S complete before the D->H
    call Sync_to_host('projector CGR, host LU', size(p_S), p_S)
    allocate(hS(np,np), hp(np))
    hS = p_S(1:np,1:np)                                   ! unmapped copy: linalg_mod takes the host path
    call la_zgetrf(np, np, hS, np, hp, info)
    ph = z1
    do i = 1, np
       if (hp(i) /= i) then
          ph = -ph * hS(i,i)/abs(hS(i,i))
       else
          ph =  ph * hS(i,i)/abs(hS(i,i))
       endif
    enddo
    if (fault == 2) ph = -ph                              ! negative control: flipped phase
    do i = 1, np
       st_perm(i) = i
    enddo
    do i = 1, np                                          ! ZLASWP: row i <-> row hp(i), in order
       j = st_perm(i); st_perm(i) = st_perm(hp(i)); st_perm(hp(i)) = j
    enddo
    if (fault == 1 .and. np > 1) then                     ! negative control: wrong row permutation (a wrong pivot sign of the
       j = st_perm(1); st_perm(1) = st_perm(2); st_perm(2) = j   ! decompose alone is a constant sign of every CGRP: invisible)
    endif
    p_S(1:np,1:np) = hS
    st_c(3) = ph
    call Sync_to_device('projector CGR, host LU', size(p_S), p_S)
    call Sync_to_device('projector CGR, host LU', 1, st_c(3))
    call Sync_to_device_i('projector CGR, host LU', np, st_perm(1))
    deallocate(hS, hp)
    ! R = P U_L^dagger (np x n)
    !$omp target teams distribute parallel do collapse(2)
    do j = 1, n
       do i = 1, np
          p_R(i,j) = conjg(udw_U(j, st_perm(i), 1, nfe))
       enddo
    enddo
    call la_ztrsm('L', 'L', 'N', 'U', np, n, z1, p_S, ld, p_R, ld)
    call la_ztrsm('L', 'U', 'N', 'N', np, n, z1, p_S, ld, p_R, ld)
    call k_ident(n, st_Gn, n)
    call la_zgemm('N', 'N', n, n, np, -z1, udw_U(1,1,2,nfe), n, p_R, ld, z1, st_Gn, n)
  end subroutine dev_cgrp

!> @brief Projector, Ltau = 1: D->H of the device udvr (slot 2) into the host walker%udvr, which the host Tau_p reads.
!> @param[inout] udvr host objects walker%udvr (U, N_part columns, side)
  Subroutine gpu_stab_export_r(udvr)
    Implicit none
    Class (UDV_State), Dimension(:), intent(inout) :: udvr
    Integer :: nfe
    do nfe = 1, s_nfe
       call Sync_to_host('right UDV state, export to the host', size(udw_U,1)*(s_nc(nfe)), udw_U(1,1,2,nfe))
       udvr(nfe)%U = udw_U(:,1:s_nc(nfe),2,nfe)
       udvr(nfe)%side = 'r'
    enddo
  end subroutine gpu_stab_export_r

!> @brief Self-test of the projector path (ALF_GPU_SELFTEST=3, Projector = .T.): left chain from WF_L, right chain from WF_R
!> with WRAPUL / WRAPUR + decompose on host and device, CGRP at every stabilisation point: G and phase against the host CGRP
!> (both are independent of the pivot choice of the decompositions).  ALF_GPU_FAULT_STAB=perm (CGRP row permutation) and phase
!> must make it fail.
  Subroutine gpu_stab_selftest_proj()
    Implicit none
    Real (Kind=Kind(0.d0)), parameter :: tol = 1.d-10
    Class (UDV_State), Allocatable :: hl(:), hr(:), hst(:,:)
    Complex (Kind=Kind(0.d0)), Allocatable :: Gh(:,:), Gd(:,:,:)
    Complex (Kind=Kind(0.d0)) :: ph_h, ph_d
    Integer :: N, nfe, nf, nst, NT1, NT, nblk
    Real (Kind=Kind(0.d0)) :: mg, mph
    Character (len=256) :: line

    N = s_N
    in_selftest = .true.
    call say('GPU stabilization self-test (projector) start')
    allocate(hl(s_nfe), hr(s_nfe), hst(s_nstm, s_nfe), Gh(N,N), Gd(N,N,N_FL))
    Gd = z0
    do nfe = 1, s_nfe
       nf = Calc_Fl_map(nfe)
       call hl(nfe)%init(N, 'l', WF_L(nf)%P); call hr(nfe)%init(N, 'r', WF_R(nf)%P)
       do nst = 1, s_nstm
          call hst(nst,nfe)%alloc(N, s_nc(nfe))
       enddo
       hst(s_nstm,nfe) = hl(nfe)
       call gpu_stab_reset_l(nfe); call gpu_stab_reset_r(nfe)
       call gpu_stab_reset_st(s_nstm, nfe)
    enddo
    do nst = s_nstm-1, 1, -1
       NT1 = s_nt(nst+1); NT = s_nt(nst)
       call WRAPUL(NT1, NT, hl)
       call gpu_stab_wrapul(NT1, NT)
       do nfe = 1, s_nfe
          hst(nst,nfe) = hl(nfe)
          call gpu_stab_store_l(nst, nfe)
       enddo
    enddo
    mg = 0.d0; mph = 0.d0; nblk = 0
    do nst = 1, s_nstm
       NT1 = s_nt(nst-1); NT = s_nt(nst)
       call WRAPUR(NT1, NT, hr)
       call gpu_stab_wrapur(NT1, NT)
       do nfe = 1, s_nfe
          nf = Calc_Fl_map(nfe)
          call gpu_stab_exchange(nst, nfe, .true., hr(nfe))   ! device: udvl = udvst(nst) (host object not written)
          call CGRP(ph_h, Gh, hr(nfe), hst(nst,nfe))
          call gpu_stab_cgr(nfe, nf, 1, Gd, ph_d, .false.)
          call mx(mg, rel_diff(Gd(:,:,nf), Gh))
          call mx(mph, abs(ph_d - ph_h))
       enddo
       nblk = nblk + 1
    enddo
    write(line,'(A,I0,A,ES10.3,A,ES10.3,A,ES8.1,A)') 'GPU stab self-test projector CGRP at ', nblk, &
         & ' stabilization points x flavours: max rel diff G ', mg, ', phase ', mph, ' (tol ', tol, ')'
    call say(line)
    if (.not. (mg <= tol .and. mph <= tol)) call selftest_fail('stab: projector CGRP')
    do nfe = 1, s_nfe
       call hl(nfe)%dealloc; call hr(nfe)%dealloc
       do nst = 1, s_nstm
          call hst(nst,nfe)%dealloc
       enddo
    enddo
    deallocate(hl, hr, hst, Gh, Gd)
    in_selftest = .false.
    call say('GPU stab self-test PASSED')
  end subroutine gpu_stab_selftest_proj

End Module gpu_stab_mod
#endif
