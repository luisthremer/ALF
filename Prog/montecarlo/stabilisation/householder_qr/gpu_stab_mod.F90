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
!> Environment (debug runs): ALF_GPU_FAULT_STAB=perm|phase|nan|det|reject injects a fault (negative controls of the self-test; det: sign of
!> the tracked phase flipped, seen by mode 2).
!--------------------------------------------------------------------
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module gpu_stab_mod
  Use accel_kernels_mod, only: kn_cgr_phase, kn_colinv, kn_copyz, kn_ct, kn_det_phase, kn_diagabs, kn_divrows, &
       &                       kn_ident, kn_perm, kn_perm_vec, kn_phase, kn_prec, kn_rowdiv, kn_scale_col1, &
       &                       kn_scale_cols, kn_scale_row1, kn_setd, kn_setl, kn_testscale, kn_tpup, kn_triu, &
       &                       kn_lu_rhs

  Use iso_fortran_env, only: output_unit, error_unit, int64
  Use gpu_uprof_mod, only: st_tic, st_toc, ST_PROP, ST_DEC, ST_EXCH, ST_CGR
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC, Is_finite
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Op_V, Projector, WF_L, WF_R
  Use QDRP_mod, only: Pivot_phase
  Use Control, only: Control_PrecisionG_vals, Control_Check_Phase, Control_Is_Finite
  Use MyMats, only: COMPARE
  Use omp_lib, only: omp_get_wtime
  Use wrapur_mod, only: WRAPUR
  Use wrapul_mod, only: WRAPUL
  Use cgr1_mod, only: CGR, CGRP, CGR_workspace
  Use linalg_mod, only: la_zgemm, la_ztrsm, la_zunmqr, la_zgeqrf, la_zgetrf, la_zqrpp, la_device_sync, la_zpotrf, &
       &                la_not_finite, la_qrpp_order
#if defined(STABLOG) || defined(STAB3)
  Use linalg_mod, only: la_zgeqp3
#endif
  Use QMC_runtime_var, only: get_Ltau
  Use accel_config_mod, only: Accel_get_str, Accel_get_log, Accel_get_int
  Use accel_coverage_mod, only: Coverage_add, COV_ASSISTED
  Use debug_config_mod, only: Debug_get, Debug_is
  Use qmc_walker_mod, only: qmc_walker_t
  Use stabilisation_mod, only: g_check_t
  Use UDV_State_mod, only: UDV_State
  Use device_memory_mod, only: Dev_map_proj, Dev_map_stab, Dev_map_walkers, Dev_unmap_proj, Dev_unmap_stab, &
       &                       Dev_unmap_walkers, nsigma_d, G_d, udv_U, udv_V, udv_D, udv_L, udw_U, udw_V, udw_D, udw_L, sA, &
       &                       sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c, st_r, st_nrm, st_Lt, st_pw, st_ipvt, st_perm, &
       &                       st_ipiv, udw_det, udv_det, p_wf, p_S, p_R, wk_c, wk_r, Sync_to_device, Sync_to_host, &
       &                       Sync_to_device_r, Sync_to_host_r, Sync_to_device_i, bg_G, bg_T, bg_T2, bg_W, bg_s, &
       &                       Dev_map_bgs, Dev_unmap_bgs
  Use device_memory_mod, only: Device_workspace, Dev_require_free_slot
  Use gpu_state_mod, only: gpu_put_udv, gpu_get_udv, gpu_active, info_line, &
       &                        selftest_fail, rnd, rel_diff, finite_c, say
  Use gpu_update_mod, only: gpu_upd_enabled, gpu_g_host, gpu_g_host_wrote
  Use gpu_lowrank_mod, only: gpu_lr_pending
  Use gpu_wrap_mod, only: gpu_wrapur_slices, gpu_wrapul_slices, gpu_fuse_on

  Implicit none

  Private
  Public :: gpu_column_norm, is_nonfinite, div_re, gpu_scale_guard
  Integer(int64), public, protected :: gpu_precision_map_bytes=0
  Public :: h2_overflow_stop, PH_ABORT, gpu_tpup_entry
  Public :: gpu_qr_phase, gpu_cgr_factor_phase, gpu_tracked_phase, gpu_lu_products, gpu_column_deviation
  Public :: gpu_stab_on, gpu_stab_setup, gpu_stab_finalize, gpu_stab_prepare, gpu_stab_require
  Public :: gpu_stab_wrapur, gpu_stab_wrapul, gpu_stab_exchange, gpu_stab_store_l, gpu_stab_cgr
  Public :: gpu_stab_reset_l, gpu_stab_reset_r, gpu_stab_reset_st, gpu_stab_put_udv, gpu_stab_untrack, gpu_stab_export_r
  Public :: gpu_temper_pre, gpu_temper_post
  Public :: gpu_walker_store, gpu_walker_load, gpu_walker_finalize   ! T12 B1: device state per walker
  Public :: gpu_stab_load_l, gpu_stab_get_st   ! p26-langevin: read-only access to the storage
  Public :: gpu_lu_phase_select, k_det_phase, gpu_stab_hook, gpu_stab_selftest
  Public :: k_det_qr, k_det_phase_u, k_set_one   ! det tracking (tests)
  Public :: gpu_stab_bgs_check                    ! experimental decompose gpu_stab_bgs (test 52-gpu-stab bgs)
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
  ! the b x b Cholesky on the host; det(Q) by LU (option A of the QR benchmark, #55).  Guard: a failed Cholesky, a non-finite
  ! column norm or ||Q^H Q - I||_max > BGS_ORTH_TOL restores the input and runs the Householder path (counted, info file).
  ! gpu_stab_bgs_cgr (independent flag): the same QR for the matrix T of the CGR, Q applied by ZGEMM instead of ZUNMQR.
  ! Counters and maxima: index 1 decompose, 2 CGR.
  Logical, Save :: bgs_on = .false., bgs_cgr_on = .false.
  Integer (int64), Save :: bgs_calls(2) = 0, bgs_fb_chol(2) = 0, bgs_fb_orth(2) = 0, bgs_fb_nan(2) = 0
  Real (Kind=Kind(0.d0)), Save :: bgs_orth_ok(2) = 0.d0, bgs_orth_bad(2) = 0.d0  ! largest accepted / rejected ||Q^H Q - I||_max
  ! part timers of dev_bgs_qr (debug namelist gpu_uprof = "1" only; each mark synchronises the device): 1 pre-pivot (norms, sort,
  ! pivots, copies), 2 panel kernels and GEMMs/TRSM on the device, 3 host Cholesky with its transfers, 4 guard (Q^H Q, k_orth,
  ! D->H), 5 LU of Q and its phase.  Second index: 1 decompose, 2 CGR.
  Logical, Save :: bt_on = .false.
  Real (Kind=Kind(0.d0)), Save :: bt_sum(5,2) = 0.d0, bt_t0 = 0.d0
  Integer (int64), Save :: bt_n(2) = 0
  Integer, Save :: bph_ncmp = 0                                   ! check mode, CGR: det(Q) by LU against the LU of T, compared
  Real (Kind=Kind(0.d0)), Save :: bph_maxdiff = 0.d0              ! check mode, CGR: max |det(Q) - sgn det(T)| (phases)
  Real (Kind=Kind(0.d0)), Parameter :: BGS_ORTH_TOL = 1.d-12
  Logical, Save :: bgs_force_reject = .false.             ! test hook (gpu_stab_bgs_check): the guard rejects every Q
  Integer, Save :: bgs_passes = 2                         ! test hook (gpu_stab_bgs_check): CholQR passes per panel (1 = planted defect)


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
    Type (qmc_walker_t), intent(inout) :: walker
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
    bgs_on = .false.; bgs_cgr_on = .false.
#if !(defined(STAB1) || defined(STAB2))
    bgs_on = Accel_get_log('gpu_stab_bgs')               ! declared by householder_qr_device_mod
    bgs_cgr_on = Accel_get_log('gpu_stab_bgs_cgr')
#endif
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
    allocate(udw_det(2,s_nfe), udv_det(s_nstm,s_nfe))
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
    call prepare_pivot(walker%device)
    call la_zgeqp3(n, n, sA, n, st_ipvt, st_tau, wq, -1, walker%device%st_rw, info)
    lw = max(lw, int(real(wq(1))))
    ! plain LAPACK on the host for every backend (no device QRCP): D->H of T, H->D of the factors, tau and the permutation
    call Coverage_add('stab_scheme', 'la_zgeqp3 (CGR)', COV_ASSISTED, 'host QR with column pivoting in the CGR (STABLOG / STAB3): D->H, ZGEQP3, H->D')
#endif
    s_lw = max(lw, 1)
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
            & 'panels, nb = ', lw, ', Cholesky on the host, det(Q) by LU; Householder retry (Cholesky failure or ' // &
            & '||Q^H Q - I||_max > ', BGS_ORTH_TOL, ')'
       call info_line(line)
       ! the panel Cholesky is plain LAPACK on the host (ADR 0011: an optional host switch, named in the report)
       call Coverage_add('stab_scheme', 'la_zpotrf (decompose)', COV_ASSISTED, 'panel Cholesky of the QR on the host ' // &
            & '(Gram D->H, ZPOTRF, factor H->D): gpu_stab_bgs = .true.')
    endif
    if (bgs_cgr_on) then
       call Coverage_add('stab_scheme', 'la_zpotrf (CGR)', COV_ASSISTED, 'panel Cholesky of the QR on the host ' // &
            & '(Gram D->H, ZPOTRF, factor H->D): gpu_stab_bgs_cgr = .true.')
       write(line,'(A,I0,A,ES8.1,A)') 'GPU CGR: gpu_stab_bgs_cgr (EXPERIMENTAL) ON: QR of T by pre-pivot + BCGS2 (scaled ' // &
            & 'CholeskyQR2 panels, nb = ', lw, ', Cholesky on the host), Q applied by ZGEMM, det(Q) by LU; Householder ' // &
            & 'retry (Cholesky failure or ||Q^H Q - I||_max > ', BGS_ORTH_TOL, ')'
       call info_line(line)
    endif
    call gpu_stab_prepare(walker%device)
    do nfe = 1, s_nfe
       call gpu_stab_reset_l(walker%device, nfe)
       call gpu_stab_reset_r(walker%device, nfe)
       call gpu_stab_reset_st(walker%device, s_nstm, nfe)
    enddo
    gpu_stab_on = .true.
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

  !> @brief Check the exclusive slot before reading or writing device UDV data.
  Subroutine gpu_stab_require(device)
    Type(Device_workspace), intent(in) :: device
    ! The time-displaced pass owns the right UDV state until Tau_dev_end.
    if (.not.device%g%bound() .or. .not.device%stack_on_device .or. device%host_sweep .or. device%tau_active) then
       write(error_unit,'(A)') 'Inactive device stabilisation workspace'
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
  end subroutine gpu_stab_require

#if defined(STABLOG) || defined(STAB3)
  ! The first walker's buffer is also needed by the workspace query.
  Subroutine prepare_pivot(device)
    Type(Device_workspace), intent(inout) :: device
    Integer :: ierr
    if (allocated(device%st_rw)) return
    allocate(device%st_rw(2*s_N),stat=ierr)
    if (ierr/=0) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine prepare_pivot
#endif

  !> @brief Prepare host workspace and determinant validity before the first sweep.
  !> @details Actual device determinants travel with U in the mapped walker
  !> slots. Their validity belongs to the walker even while it is parked.
  Subroutine gpu_stab_prepare(device)
    Type(Device_workspace), intent(inout) :: device
    Integer :: ierr, nb
    Character(len=256) :: message
    if (device%stack_on_device) then
       call gpu_stab_require(device)
       return
    endif
#if defined(STABLOG) || defined(STAB3)
    call prepare_pivot(device)
#endif
    allocate(device%st_work(s_lw),device%w_det_ok(2,s_nfe),device%st_det_ok(s_nstm,s_nfe),stat=ierr,errmsg=message)
    if (ierr==0 .and. (bgs_on .or. bgs_cgr_on)) then
       nb=size(bg_G,1)
       allocate(device%bg_hc(nb,nb),stat=ierr,errmsg=message)
    endif
    if (ierr/=0) then
       write(error_unit,'(A)') trim(message)
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    device%w_det_ok=.false.
    device%st_det_ok=.false.
    device%stack_on_device=.true.
  end subroutine gpu_stab_prepare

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
            & ', Householder retries ', bgs_fb_chol(1) + bgs_fb_orth(1) + bgs_fb_nan(1), ' (Cholesky ', bgs_fb_chol(1), &
            & ', orthogonality ', bgs_fb_orth(1), ', non-finite ', bgs_fb_nan(1), '), max ||Q^H Q - I|| accepted ', &
            & bgs_orth_ok(1), ', rejected ', bgs_orth_bad(1)
       call info_line(line)
    endif
    if (bgs_cgr_on) then
       write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2)') 'GPU CGR gpu_stab_bgs_cgr: calls ', bgs_calls(2), &
            & ', Householder retries ', bgs_fb_chol(2) + bgs_fb_orth(2) + bgs_fb_nan(2), ' (Cholesky ', bgs_fb_chol(2), &
            & ', orthogonality ', bgs_fb_orth(2), ', non-finite ', bgs_fb_nan(2), '), max ||Q^H Q - I|| accepted ', &
            & bgs_orth_ok(2), ', rejected ', bgs_orth_bad(2)
       call info_line(line)
       if (cgr_mode == 2) then
          write(line,'(A,I0,A,ES10.3)') 'GPU CGR gpu_stab_bgs_cgr check (cgr_phase_check): det(Q) by LU against the LU of T, ' // &
               & 'compared ', bph_ncmp, ', max |phase difference| ', bph_maxdiff
          call info_line(line)
       endif
    endif
    if (bt_on .and. (bgs_on .or. bgs_cgr_on)) call bt_report()
    if (bgs_on .or. bgs_cgr_on) then
       call Dev_unmap_bgs()
       deallocate(bg_G, bg_T, bg_T2, bg_W, bg_s)
    endif
    call Dev_unmap_stab()
    deallocate(sA, sB, sC, st_Gn, st_Gt, st_tau, st_Dl, st_c, st_r, st_nrm, st_Lt, st_pw, st_ipvt, st_perm, st_ipiv, s_nt)
    deallocate(udw_det, udv_det, s_nc)
    if (s_proj) then
       call Dev_unmap_proj()
       deallocate(p_wf, p_S, p_R)
    endif
    gpu_stab_on = .false.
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do OMP_TARGET_TL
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
    !$omp target teams distribute parallel do OMP_TARGET_TL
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
    !$omp target teams distribute parallel do OMP_TARGET_TL
    do i = 1, nel
       b(i) = a(i)
    enddo
  end subroutine k_copy_c

!> Ticket #154 (fuse_stab): U = V = 1, det = 1, D = 1 (L = 0 for LOG) of one UDV slot in one serial region (k_ident,
!> k_ident, k_set_one, k_setD / k_setL).
  Subroutine k_udv_reset(n, U, V, det, S)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(n,n), V(n,n), det(1)
#if defined(STABLOG)
    Real (Kind=Kind(0.d0)), intent(inout) :: S(n)
#else
    Complex (Kind=Kind(0.d0)), intent(inout) :: S(n)
#endif
    Integer :: i, j
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    do j = 1, n
       do i = 1, n
          if (i == j) then
             U(i,j) = z1; V(i,j) = z1
          else
             U(i,j) = z0; V(i,j) = z0
          endif
       enddo
    enddo
    det(1) = z1
    do i = 1, n
#if defined(STABLOG)
       S(i) = 0.d0
#else
       S(i) = z1
#endif
    enddo
    enddo
  end subroutine k_udv_reset

!> Ticket #154 (fuse_stab): one UDV slot copied to another (U, V, det, D or L) in one serial region (four k_copy_c / k_copy_r).
  Subroutine k_udv_copy(n, Ua, Va, da, Sa, Ub, Vb, db, Sb)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: Ua(n,n), Va(n,n), da(1)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Ub(n,n), Vb(n,n), db(1)
#if defined(STABLOG)
    Real (Kind=Kind(0.d0)), intent(in) :: Sa(n)
    Real (Kind=Kind(0.d0)), intent(inout) :: Sb(n)
#else
    Complex (Kind=Kind(0.d0)), intent(in) :: Sa(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Sb(n)
#endif
    Integer :: i, j
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    do j = 1, n
       do i = 1, n
          Ub(i,j) = Ua(i,j); Vb(i,j) = Va(i,j)
       enddo
    enddo
    db(1) = da(1)
    do i = 1, n
       Sb(i) = Sa(i)
    enddo
    enddo
  end subroutine k_udv_copy

  Subroutine k_copy_r(nel, a, b)
    Implicit none
    Integer, intent(in) :: nel
    Real (Kind=Kind(0.d0)), intent(in) :: a(nel)
    Real (Kind=Kind(0.d0)), intent(inout) :: b(nel)
    Integer :: i
    !$omp target teams distribute parallel do OMP_TARGET_TL
    do i = 1, nel
       b(i) = a(i)
    enddo
  end subroutine k_copy_r

  !> U = V = 1, D = 1 / L = 0 for slot of udw (1 = udvl, 2 = udvr)
  Subroutine reset_w(device, slot, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: slot, nfe
    if (s_proj) then                                      ! projector: U = WF_L%P (slot 1) or WF_R%P (slot 2)
       call k_copy_c(s_N*s_nc(nfe), p_wf(1,1,slot,nfe), udw_U(1,1,slot,nfe)); return
    endif
    if (fuse_stab()) then                                 ! ticket #154: one region
#if defined(STABLOG)
       call k_udv_reset(s_N, udw_U(1,1,slot,nfe), udw_V(1,1,slot,nfe), udw_det(slot,nfe), udw_L(1,slot,nfe))
#else
       call k_udv_reset(s_N, udw_U(1,1,slot,nfe), udw_V(1,1,slot,nfe), udw_det(slot,nfe), udw_D(1,slot,nfe))
#endif
       device%w_det_ok(slot,nfe) = .true.; return
    endif
    call k_ident(s_N, udw_U(1,1,slot,nfe), s_N)
    call k_ident(s_N, udw_V(1,1,slot,nfe), s_N)
    call k_set_one(1, udw_det(slot,nfe)); device%w_det_ok(slot,nfe) = .true.     ! det(1) = 1
#if defined(STABLOG)
    call k_setL(s_N, udw_L(1,slot,nfe))
#else
    call k_setD(s_N, udw_D(1,slot,nfe))
#endif
  end subroutine reset_w

!> @brief udvl of flavour nfe = identity state (device)
  Subroutine gpu_stab_reset_l(device, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nfe
    call reset_w(device, 1, nfe)
  end subroutine gpu_stab_reset_l

!> @brief udvr of flavour nfe = identity state (device)
  Subroutine gpu_stab_reset_r(device, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nfe
    call reset_w(device, 2, nfe)
  end subroutine gpu_stab_reset_r

!> @brief udvst(nst, nfe) = identity state (device)
  Subroutine gpu_stab_reset_st(device, nst, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nst, nfe
    if (s_proj) then                                      ! projector: left state at Ltrot = WF_L%P
       call k_copy_c(s_N*s_nc(nfe), p_wf(1,1,1,nfe), udv_U(1,1,nst,nfe)); return
    endif
    if (fuse_stab()) then                                 ! ticket #154: one region
#if defined(STABLOG)
       call k_udv_reset(s_N, udv_U(1,1,nst,nfe), udv_V(1,1,nst,nfe), udv_det(nst,nfe), udv_L(1,nst,nfe))
#else
       call k_udv_reset(s_N, udv_U(1,1,nst,nfe), udv_V(1,1,nst,nfe), udv_det(nst,nfe), udv_D(1,nst,nfe))
#endif
       device%st_det_ok(nst,nfe) = .true.; return
    endif
    call k_ident(s_N, udv_U(1,1,nst,nfe), s_N)
    call k_ident(s_N, udv_V(1,1,nst,nfe), s_N)
    call k_set_one(1, udv_det(nst,nfe)); device%st_det_ok(nst,nfe) = .true.      ! det(1) = 1
#if defined(STABLOG)
    call k_setL(s_N, udv_L(1,nst,nfe))
#else
    call k_setD(s_N, udv_D(1,nst,nfe))
#endif
  end subroutine gpu_stab_reset_st

  !> dst = src slot copies: wslot (1/2) -> udvst(nst)
  Subroutine copy_w_to_st(device, wslot, nfe, nst)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: wslot, nfe, nst
    if (fuse_stab()) then                                 ! ticket #154: one region
#if defined(STABLOG)
       call k_udv_copy(s_N, udw_U(1,1,wslot,nfe), udw_V(1,1,wslot,nfe), udw_det(wslot,nfe), udw_L(1,wslot,nfe), &
            &          udv_U(1,1,nst,nfe), udv_V(1,1,nst,nfe), udv_det(nst,nfe), udv_L(1,nst,nfe))
#else
       call k_udv_copy(s_N, udw_U(1,1,wslot,nfe), udw_V(1,1,wslot,nfe), udw_det(wslot,nfe), udw_D(1,wslot,nfe), &
            &          udv_U(1,1,nst,nfe), udv_V(1,1,nst,nfe), udv_det(nst,nfe), udv_D(1,nst,nfe))
#endif
       device%st_det_ok(nst,nfe) = device%w_det_ok(wslot,nfe); return
    endif
    call k_copy_c(s_N*s_N, udw_U(1,1,wslot,nfe), udv_U(1,1,nst,nfe))
    call k_copy_c(s_N*s_N, udw_V(1,1,wslot,nfe), udv_V(1,1,nst,nfe))
    call k_copy_c(1, udw_det(wslot,nfe), udv_det(nst,nfe)); device%st_det_ok(nst,nfe) = device%w_det_ok(wslot,nfe)
#if defined(STABLOG)
    call k_copy_r(s_N, udw_L(1,wslot,nfe), udv_L(1,nst,nfe))
#else
    call k_copy_c(s_N, udw_D(1,wslot,nfe), udv_D(1,nst,nfe))
#endif
  end subroutine copy_w_to_st

  !> udvst(nst) -> wslot (1/2)
  Subroutine copy_st_to_w(device, nst, nfe, wslot)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: wslot, nfe, nst
    if (fuse_stab()) then                                 ! ticket #154: one region
#if defined(STABLOG)
       call k_udv_copy(s_N, udv_U(1,1,nst,nfe), udv_V(1,1,nst,nfe), udv_det(nst,nfe), udv_L(1,nst,nfe), &
            &          udw_U(1,1,wslot,nfe), udw_V(1,1,wslot,nfe), udw_det(wslot,nfe), udw_L(1,wslot,nfe))
#else
       call k_udv_copy(s_N, udv_U(1,1,nst,nfe), udv_V(1,1,nst,nfe), udv_det(nst,nfe), udv_D(1,nst,nfe), &
            &          udw_U(1,1,wslot,nfe), udw_V(1,1,wslot,nfe), udw_det(wslot,nfe), udw_D(1,wslot,nfe))
#endif
       device%w_det_ok(wslot,nfe) = device%st_det_ok(nst,nfe); return
    endif
    call k_copy_c(s_N*s_N, udv_U(1,1,nst,nfe), udw_U(1,1,wslot,nfe))
    call k_copy_c(s_N*s_N, udv_V(1,1,nst,nfe), udw_V(1,1,wslot,nfe))
    call k_copy_c(1, udv_det(nst,nfe), udw_det(wslot,nfe)); device%w_det_ok(wslot,nfe) = device%st_det_ok(nst,nfe)
#if defined(STABLOG)
    call k_copy_r(s_N, udv_L(1,nst,nfe), udw_L(1,wslot,nfe))
#else
    call k_copy_c(s_N, udv_D(1,nst,nfe), udw_D(1,wslot,nfe))
#endif
  end subroutine copy_st_to_w

!> @brief udvl(nfe) = udvst(nst, nfe), the storage unchanged (device to device; Langevin force pass, as udvl = udvst(NST))
  Subroutine gpu_stab_load_l(device, nst, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nst, nfe
    call copy_st_to_w(device, nst, nfe, 1)
  end subroutine gpu_stab_load_l

!> @brief host object ust = udvst(nst, nfe) (D->H, the device storage unchanged; for host readers of walker%udvst)
  Subroutine gpu_stab_get_st(device, nst, nfe, ust)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nst, nfe
    Class (UDV_State), intent(inout) :: ust
    call gpu_stab_require(device)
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
  Subroutine gpu_stab_store_l(device, nst, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nst, nfe
    call copy_w_to_st(device, 1, nfe, nst)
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
  Subroutine gpu_stab_exchange(device, nst, nfe, fwd, ust)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nst, nfe
    Logical, intent(in) :: fwd
    Class (UDV_State), intent(inout) :: ust
    call st_tic(ST_EXCH)
    if (fwd) then
       call copy_st_to_w(device, nst, nfe, 1)
       call copy_w_to_st(device, 2, nfe, nst)
    else
       call copy_st_to_w(device, nst, nfe, 2)
       call copy_w_to_st(device, 1, nfe, nst)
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
    call st_toc(ST_EXCH)
  end subroutine gpu_stab_exchange

!====================================================================
!  WRAPUR / WRAPUL
!====================================================================
!> @brief WRAPUR(ntau, ntau1, udvr) for all flavours: slices ntau+1..ntau1 on U of udvr, decompose, scale test.
  Subroutine gpu_stab_wrapur(device, ntau, ntau1)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: ntau, ntau1
    Integer :: nfe, nf
    call st_tic(ST_PROP)
    do nfe = 1, s_nfe
       nf = Calc_Fl_map(nfe)
       call gpu_wrapur_slices(udw_U(1,1,2,nfe), s_N, s_nc(nfe), nf, ntau, ntau1)
       call decompose_slot(device, 'R', 2, nfe)
    enddo
    call st_toc(ST_PROP)
  end subroutine gpu_stab_wrapur

!> @brief WRAPUL(ntau1, ntau, udvl) for all flavours: slices ntau1..ntau+1 (descending) on U of udvl, decompose, scale test.
  Subroutine gpu_stab_wrapul(device, ntau1, ntau)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: ntau1, ntau
    Integer :: nfe, nf
    call st_tic(ST_PROP)
    do nfe = 1, s_nfe
       nf = Calc_Fl_map(nfe)
       call gpu_wrapul_slices(udw_U(1,1,1,nfe), s_N, s_nc(nfe), nf, ntau, ntau1)
       call decompose_slot(device, 'L', 1, nfe)
    enddo
    call st_toc(ST_PROP)
  end subroutine gpu_stab_wrapul

  Subroutine decompose_slot(device, side, slot, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Character (len=1), intent(in) :: side
    Integer, intent(in) :: slot, nfe
#if !defined(STABLOG)
    Logical :: tail
#endif
    call st_tic(ST_DEC)
    if (s_proj) then
       call dev_decompose_p(device, side, s_nc(nfe), udw_U(1,1,slot,nfe)); call st_toc(ST_DEC); return
    endif
#if defined(STABLOG)
    call dev_decompose(device, side, udw_U(1,1,slot,nfe), udw_V(1,1,slot,nfe), udw_L(1,slot,nfe))
#else
    tail = .true.
    call dev_decompose(device, side, udw_U(1,1,slot,nfe), udw_V(1,1,slot,nfe), udw_D(1,slot,nfe), tail)
    if (tail) then                                        ! ticket #154: the tail, the scale test and det(U) in one region
       call k_dec_tail(s_N, sC, udw_U(1,1,slot,nfe), st_c, udw_D(1,slot,nfe), udw_det(slot,nfe), st_r, merge(1, 0, fault == 3))
       call testscale_check()
       device%w_det_ok(slot,nfe) = .true.
       call st_toc(ST_DEC)
       return
    endif
    call dev_testscale(udw_D(1,slot,nfe))
#endif
    ! det(U) of the new U (k_phase), kept with the slot: U is rebuilt from the reflectors here, so its det is known exactly
    call k_copy_c(1, st_c(6), udw_det(slot,nfe)); device%w_det_ok(slot,nfe) = .true.
    call st_toc(ST_DEC)
  end subroutine decompose_slot

!--------------------------------------------------------------------
!> decompose_UDV_state on the device.  U, V: N x N device arrays; S: D (default, complex) or L (STABLOG, real).
!> On input U holds B * U_old (propagated), D/L and V the previous factors; side R: A = U D V, side L: A = U D V^dagger.
!--------------------------------------------------------------------
  Subroutine dev_decompose(device, side, U, V, S, tail)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
#if defined(STABLOG)
    Real (Kind=Kind(0.d0)), intent(inout) :: S(s_N)
#else
    Complex (Kind=Kind(0.d0)), intent(inout) :: S(s_N)
#endif
    Character (len=1), intent(in) :: side
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(s_N,s_N), V(s_N,s_N)
    Logical, intent(inout), optional :: tail    ! ticket #154: in .true.: the caller may do the tail (U = sC, scale_col1:
                                                ! k_dec_tail); out: .true. if it has to (fuse_stab, Householder path)
    Integer :: n, nswap, sgn, info
    Logical :: rside, bgs, fz
    Complex (Kind=Kind(0.d0)) :: ph1
#if defined(STABLOG)
    Integer :: kk
#endif

    n = s_N
    rside = (side == 'R' .or. side == 'r')
    bgs = .false.
    fz = .false.
    if (present(tail)) then
       fz = tail
       tail = .false.
    endif
#if !defined(STABLOG)
    ! U(:,i) = U(:,i) * D(i)   (V is allocated for finite T)
    call k_scale_cols(n, U, n, S)
    ! experimental gpu_stab_bgs: sC = Q, U = R (positive diagonal), st_ipvt; .false.: U unchanged, the Householder path below
    if (bgs_on) bgs = dev_bgs_qr(device, 1, n, U, sC, sA, sB)
    if (.not. bgs) then
       ! column-norm pre-pivot + unpivoted QR: U holds the reflectors and R, st_ipvt the permutation (ZGEQP3 semantics)
       call la_zqrpp(n, n, U, n, st_ipvt, st_tau, device%st_work, s_lw, info)
       if (info /= 0) call lapack_fail('decompose: la_zqrpp (-101: NaN or Inf in the matrix to decompose)', info)
    endif
    call fault_perm()
    fz = fz .and. (.not. bgs) .and. fuse_stab()
    ph1 = z1
    call Pivot_phase(ph1, st_ipvt, n)                     ! permutation sign, host (st_ipvt is valid on the host)
    sgn = nint(real(ph1))
    if (fz) then                                          ! ticket #154: k_diagabs .. k_ident (below) in one region
       call k_dec_mid(n, U, V, S, sgn, rside, st_c, st_tau, st_ipvt, sA, sB, sC)
       if (rside) then
          call la_zgemm('N', 'N', n, n, n, z1, sA, n, sB, n, z0, V, n)
       else
          call la_zgemm('N', 'C', n, n, n, z1, sB, n, sA, n, z0, V, n)
       endif
       call la_zunmqr('L', 'N', n, n, n, U, n, st_tau, sC, n, device%st_work, s_lw, info)
       if (info /= 0) call lapack_fail('decompose: zunmqr', info)
       tail = .true.
       return                                             ! U = sC, scale_col1: k_dec_tail of the caller
    endif
    ! separate D (|R_ii|) from R: U(i,j) = U(i,j)/|R_ii|, j >= i
    call k_diagabs(n, U, n, S)
    call k_divrows(n, U, n, S)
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
    call la_zgeqrf(n, n, U, n, st_tau, device%st_work, s_lw, info)   ! unpivoted QR (CPU: ZGEQP3 with all columns fixed)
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
       call la_zunmqr('L', 'N', n, n, n, U, n, st_tau, sC, n, device%st_work, s_lw, info)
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
!> @details Port of bgs(b, "PCPC", host Cholesky) of the QR benchmark driver (#55).  Panels Y of nb columns, left to right; per
!> panel twice: P (W = Q1^H Y, Y = Y - Q1 W, R12 = R12 + W T; Q1 = the finished columns) and C (power-of-two column scaling S,
!> Gram G = Y^H Y by ZGEMM, G = Rc^H Rc by ZPOTRF on the host, Y = Y Rc^-1, T = Rc S T); A_p = Q1 R12 + Y T holds after every
!> step.  On entry U holds the matrix (columns already scaled by D).  .true.: Q = Q, U = R (upper triangle, real positive
!> diagonal, zeros below), st_ipvt = the pivots (host and device), st_c(4) = det(Q)/|det Q| from the LU of Q (k_det_phase).
!> .false. (Householder retry, counted): a non-finite column norm (U untouched), a failed or non-finite Cholesky, or
!> ||Q^H Q - I||_max above BGS_ORTH_TOL (U restored from Bk).  Arrays (device, n x n, distinct): Q the explicit Q, Bk the copy
!> of the input, W work (Q^H Q, then the LU of Q).  k: counters, 1 decompose (Q = sC, Bk = sA, W = sB), 2 CGR.
!> Transfers per call: n norms D->H and the n pivots H->D, per panel 2 x (nb^2 x 16 B each way) for the host Cholesky,
!> 16 B D->H for the orthogonality guard.
!> @param[in] k 1 decompose, 2 CGR (counters); n order; U(n,n) device matrix
!--------------------------------------------------------------------
  Logical Function dev_bgs_qr(device, k, n, U, Q, Bk, W)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: k, n
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(n,n), Q(n,n), Bk(n,n), W(n,n)
    Integer :: j, p, c0, m, nb, pass, info
    Logical :: ok
    dev_bgs_qr = .false.
    bgs_calls(k) = bgs_calls(k) + 1
    call bt_start(k)
    nb = size(bg_G,1)
    ! pre-pivot as la_zqrpp: column norms on the device, the stable descending order on the host, columns permuted into Q
    call k_colnorm(n, U, n, st_nrm)
    ! D->H: n column norms for the host sort (gpu_stab_bgs)
    call Sync_to_host_r('decompose bgs, column norms', n, st_nrm(1))
    do j = 1, n
       if (la_not_finite(st_nrm(j))) then                 ! U untouched: the Householder path reports the NaN or Inf
          bgs_fb_nan(k) = bgs_fb_nan(k) + 1
          return
       endif
    enddo
    call la_qrpp_order(n, st_nrm, st_ipvt)
    ! H->D: the n pivots (valid on host and device)
    call Sync_to_device_i('decompose bgs, pivot order', n, st_ipvt(1))
    call k_copy_c(n*n, U, Bk)                             ! input kept for the Householder retry
    call k_perm_cols(n, U, n, st_ipvt, Q, n)             ! Q(:,j) = U(:,ipvt(j))
    call k_zero_c(n*n, U)                                 ! R accumulates here
    call bt_mark(k, 1)
    ok = .true.
    do p = 0, (n-1)/nb
       c0 = p*nb
       m = min(nb, n - c0)
       call k_ident(m, bg_T, nb)
       do pass = 1, bgs_passes
          if (c0 > 0) then                                ! P: project against the finished columns Q(:,1:c0)
             call la_zgemm('C', 'N', c0, m, n, z1, Q, n, Q(1,c0+1), n, z0, bg_W, n)
             call la_zgemm('N', 'N', n, m, c0, -z1, Q, n, bg_W, n, z1, Q(1,c0+1), n)
             call la_zgemm('N', 'N', c0, m, m, z1, bg_W, n, bg_T, nb, z1, U(1,c0+1), n)
          endif
          ! C: scaled CholeskyQR of the panel
          call k_colscale_pow2(n, m, Q(1,c0+1), n, bg_s)
          call la_zgemm('C', 'N', m, m, n, z1, Q(1,c0+1), n, Q(1,c0+1), n, z0, bg_G, nb)
          call bt_mark(k, 2)
          ok = bgs_chol_host(device, m, nb)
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
    call Sync_to_host_r('decompose bgs, orthogonality', 2, st_r(8))
    if (st_r(9) > 0.5d0 .or. la_not_finite(st_r(8)) .or. .not. (st_r(8) <= BGS_ORTH_TOL) .or. bgs_force_reject) then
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
    dev_bgs_qr = .true.
  end function dev_bgs_qr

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
    Character (len=10), Parameter :: kn(2) = [ Character(len=10) :: 'decompose', 'CGR' ]
    Character (len=200) :: line
    Integer :: i, k
    do k = 1, 2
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
  Logical Function bgs_chol_host(device, m, ld)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: m, ld
    Integer :: i, j, info
    call la_device_sync()                                 ! the Gram ZGEMM has finished before the copy
    ! D->H: the Gram matrix of the panel (host Cholesky)
    call Sync_to_host('decompose bgs, Gram matrix', ld*m, bg_G(1,1))
    device%bg_hc(1:m,1:m) = bg_G(1:m,1:m)
    call la_zpotrf('U', m, device%bg_hc, size(device%bg_hc,1), info)
    bgs_chol_host = (info == 0)
    if (.not. bgs_chol_host) return
    do j = 1, m
       do i = 1, m
          if (i > j) then
             device%bg_hc(i,j) = z0
          else if (la_not_finite(real(device%bg_hc(i,j))) .or. la_not_finite(aimag(device%bg_hc(i,j)))) then
             bgs_chol_host = .false.
          endif
       enddo
    enddo
    if (.not. bgs_chol_host) return
    bg_G(1:m,1:m) = device%bg_hc(1:m,1:m)
    ! H->D: the Cholesky factor of the panel
    call Sync_to_device('decompose bgs, Cholesky factor', ld*m, bg_G(1,1))
  end function bgs_chol_host

  ! gpu_stab_bgs: nrm(j) = ||U(:,j)||_2, two passes (max, then the scaled sum: no over- or underflow); one thread per column
  ! (fixed summation order).  A NaN or Inf column gives a non-finite norm.
  Subroutine k_colnorm(n, U, ld, nrm)
    Implicit none
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n)
    Real (Kind=Kind(0.d0)), intent(inout) :: nrm(n)
    Integer :: j
    !$omp target teams distribute parallel do OMP_TARGET_TL
    do j = 1, n
       nrm(j) = gpu_column_norm(n,U(1,j))
    enddo
  end subroutine k_colnorm

  !> @brief Scaled column norm for pre-pivoting on the device.
  !> @details The bit test also catches invalid entries under fast math.
  Real (Kind=Kind(0.d0)) Function gpu_column_norm(n,x) Result(norm)
    !$omp declare target
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: x(n)
    Integer :: i
    Real (Kind=Kind(0.d0)) :: mx, s, v
    mx = 0.d0
    do i = 1, n
       if (is_nonfinite(real(x(i))) .or. is_nonfinite(aimag(x(i)))) then
          norm = transfer(int(z'7ff8000000000000',int64),0.d0)
          return
       endif
       mx = max(mx,abs(real(x(i))),abs(aimag(x(i))))
    enddo
    s = 0.d0
    if (mx > 0.d0) then
       do i = 1, n
          v = real(x(i)) / mx
          s = s + v*v
          v = aimag(x(i)) / mx
          s = s + v*v
       enddo
    endif
    ! A column can have finite components but a norm outside binary64.
    ! sqrt(s) <= sqrt(2*n), so only very large mx can need the check.
    if (mx > 2.d0**990) then
       if (product_overflows(mx,sqrt(s))) then
          norm = transfer(int(z'7ff8000000000000',int64),0.d0)
          return
       endif
    endif
    norm = mx*sqrt(s)
  end function gpu_column_norm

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
    !$omp target teams distribute parallel do private(i, e0, e, mx, acc, a, b, f) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
    do j = 1, m
       do i = 1, m
          T(i,j) = T(i,j)*s(i)
       enddo
    enddo
  end subroutine k_rowscale_s

  ! B(1:m,1:nc) = A(1:m,1:nc).  The dummies have exactly the extent the copy touches (ld*(nc-1)+m), not ld*nc: B may be an
  ! interior block such as U(c0+1,c0+1), and a declared extent past the touched elements would map memory beyond the end of
  ! the device array (the CUDA runtime then lost the mapping of the next array: A30, #55)
  Subroutine k_copy2d(m, nc, A, lda, B, ldb)
    Implicit none
    Integer, intent(in) :: m, nc, lda, ldb
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda*(nc-1)+m)
    Complex (Kind=Kind(0.d0)), intent(inout) :: B(ldb*(nc-1)+m)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
    do j = 1, nc
       do i = 1, m
          B(i+(j-1)*ldb) = A(i+(j-1)*lda)
       enddo
    enddo
  end subroutine k_copy2d

  ! a(1:nel) = 0
  Subroutine k_zero_c(nel, a)
    Implicit none
    Integer, intent(in) :: nel
    Complex (Kind=Kind(0.d0)), intent(inout) :: a(nel)
    Integer :: i
    !$omp target teams distribute parallel do OMP_TARGET_TL
    do i = 1, nel
       a(i) = z0
    enddo
  end subroutine k_zero_c

  ! gpu_stab_bgs guard: r(8) = max_ij |G(i,j) - delta_ij| over the finite entries, r(9) = number of NaN or Inf entries of G
  Subroutine k_orth(n, G, ld, r)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n, ld
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,n)
    Real (Kind=Kind(0.d0)), intent(inout) :: r(16)
    Integer :: i, j, nn
    Real (Kind=Kind(0.d0)) :: xm, d
    Complex (Kind=Kind(0.d0)) :: z
    xm = 0.d0; nn = 0
    !$omp target teams distribute parallel do collapse(2) reduction(max:xm) reduction(+:nn) private(d, z) map(tofrom: xm, nn) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    r(8) = xm
    r(9) = real(nn, kind(0.d0))
    enddo
  end subroutine k_orth

  ! gpu_stab_bgs_cgr: cs(3) = cs(3) * cs(4) (nvar 1) or cs(3) * conj(cs(4)) (nvar 2): the CGR phase with det(Q) from the LU
  ! (k_cgr_phase ran with tau = 0; for nvar 2 the QR is of T^dagger, conjugated as in k_cgr_phase)
  Subroutine k_mul_cgr_det(cs, nvar)
    Implicit none
    Integer :: ser_i
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Integer, intent(in) :: nvar
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    if (nvar == 1) then
       cs(3) = cs(3)*cs(4)
    else
       cs(3) = cs(3)*conjg(cs(4))
    endif
    enddo
  end subroutine k_mul_cgr_det

  ! gpu_stab_bgs: cs(6) = cs(6) * cs(4) (det(U_new) = det(Q) * Phase; k_phase ran with tau = 0, cs(4) = det(Q)/|det Q| by LU)
  Subroutine k_mul_det(cs)
    Implicit none
    Integer :: ser_i
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    cs(6) = cs(6)*cs(4)
    enddo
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
    call testscale_check()
  end subroutine dev_testscale

  !> The host part of dev_testscale: st_r(1:3) of k_testscale (or k_dec_tail) to the host, error / warnings.
  Subroutine testscale_check()
    Implicit none
    ! D->H: NaN/Inf count and the extreme scales (testscale of UDV_State, 24 B)
    call Sync_to_host_r('scale test', 3, st_r(1))
    call gpu_scale_guard(st_r(1),st_r(2),st_r(3))
  end subroutine testscale_check

  !> @brief Check the scale diagnostics of a single factorisation.
  !> @details Width one and resident groups issue the same warnings.
  Subroutine gpu_scale_guard(bad,largest,smallest)
    Real (Kind=Kind(0.d0)), intent(in) :: bad,largest,smallest
    if (bad > 0.5d0) then
       if (in_selftest) call selftest_fail('stab: NaN or Inf scale in decompose')
       write(error_unit,*)
       write(error_unit,*) "Error: At least one scale is NaN or Inf."
       write(error_unit,*) "       Switch to LOG is required."
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    if (largest > 0.1d0*huge(1.d0) .and. warn_once) then
       write(error_unit,*)
       write(error_unit,*) "Warning: Largest scale is approaching the largest representable value."
       write(error_unit,*) "         Consider switching to LOG."
       warn_once = .false.
    endif
    if (smallest < 10.d0*tiny(1.d0) .and. warn_once) then
       write(error_unit,*)
       write(error_unit,*) "Warning: Smallest scale is approaching the smallest representable value."
       write(error_unit,*) "         Consider switching to LOG."
       warn_once = .false.
    endif
  end subroutine gpu_scale_guard

!> Ticket #154: .true. when the chains of small stabilisation kernels run as one serial target region each: small N
!> (gpu_fuse_on) and none of their kernels replaced by a backend (kernel table).
  Logical function fuse_stab()
    Implicit none
    fuse_stab = gpu_fuse_on() .and. .not. (associated(kn_copyz) .or. associated(kn_ident) .or. associated(kn_setd) .or. &
         & associated(kn_setl) .or. associated(kn_diagabs) .or. associated(kn_divrows) .or. associated(kn_phase) .or. &
         & associated(kn_scale_row1) .or. associated(kn_scale_col1) .or. associated(kn_triu) .or. associated(kn_perm) .or. &
         & associated(kn_testscale))
  end function fuse_stab

!> Ticket #154: the part of dev_decompose (default STAB, Householder) between the QR and the GEMM in one serial target region:
!> k_diagabs, k_divrows (D = |R_ii|, R scaled), k_phase (cs), k_scale_row1, the forward pivot of V into sB (k_perm_rows side R,
!> k_perm_cols side L), k_triu (R into sA) and k_ident (sC).  Same element operations in the same order as the kernels.
  Subroutine k_dec_mid(n, U, V, D, sgn, rside, cs, tau, ipvt, R, W, Q)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n, sgn
    Logical, intent(in) :: rside
    Integer, intent(in) :: ipvt(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(n,n), D(n), cs(8), R(n,n), W(n,n), Q(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: V(n,n), tau(n)
    Integer :: i, j
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    do i = 1, n
       D(i) = cmplx(abs(U(i,i)), 0.d0, kind(0.d0))
    enddo
    do j = 1, n
       do i = 1, n
          if (j >= i) U(i,j) = div_re(U(i,j), D(i))
       enddo
    enddo
    call gpu_qr_phase(n,U,n,sgn,.not.rside,cs,tau)
    do j = 1, n
       U(1,j) = cs(2)*U(1,j)
    enddo
    do j = 1, n
       do i = 1, n
          if (rside) then
             W(i,j) = V(ipvt(i),j)
          else
             W(i,j) = V(i,ipvt(j))
          endif
       enddo
    enddo
    ! Seed Q with the identity before applying the reflectors. A conditional
    ! store in this fused loop compiled to an all-ones matrix on a device (#357).
    do j = 1, n
       do i = 1, n
          if (i <= j) then
             R(i,j) = U(i,j)
          else
             R(i,j) = z0
          endif
          Q(i,j) = z0
       enddo
       Q(j,j) = z1
    enddo
    enddo
  end subroutine k_dec_mid

!> Ticket #154: the tail of dev_decompose and decompose_slot in one serial target region: U = Q (k_copy_c), first column of
!> U times Phase (k_scale_col1), the scale test of D into r(1:3) (k_testscale; flt = 1 adds one non-finite scale, negative
!> control) and det(U) = cs(6) of the slot.
  Subroutine k_dec_tail(n, Q, U, cs, D, det, r, flt)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n, flt
    Complex (Kind=Kind(0.d0)), intent(in) :: Q(n,n), cs(8), D(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(n,n), det(1)
    Real (Kind=Kind(0.d0)), intent(inout) :: r(16)
    Integer :: i, j, nn
    Real (Kind=Kind(0.d0)) :: a, b
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    do j = 1, n
       do i = 1, n
          U(i,j) = Q(i,j)
       enddo
    enddo
    do i = 1, n
       U(i,1) = cs(1)*U(i,1)
    enddo
    nn = 0
    do i = 1, n
       a = real(D(i)); b = aimag(D(i))
       if (is_nonfinite(a) .or. is_nonfinite(b)) nn = nn + 1
    enddo
    nn = nn + flt
    r(1) = real(nn, kind(0.d0))
    r(2) = real(D(1))
    r(3) = real(D(n))
    det(1) = cs(6)
    enddo
  end subroutine k_dec_tail

!====================================================================
!  CGR
!====================================================================
  !> @brief Diagnose a non-finite scaled matrix or phase in the default CGR.
  !> Report both working scales and, for a group, the failed member and flavour.
  !> @details Same cause and message as CGR_check_overflow of cgr1_mod (the default stabilisation forms DR(i) VR VL DL(j) in k_tpup, which leaves the double range at
  !> Beta of order 30 at U = 8). No check on the hot path: the phase is already on the host.
  Subroutine h2_overflow_stop(nfe,owner,nf)
    Implicit none
    Integer, intent(in) :: nfe
    Integer, intent(in), optional :: owner,nf
    Integer :: i
    Real (Kind=Kind(0.d0)) :: xr, xl, scale
    call Sync_to_host('overflow check', size(udw_D,1)*2, udw_D(1,1,nfe))
    xr = 0.d0; xl = 0.d0
    do i = 1, size(udw_D,1)
       ! An unscaled complex modulus can overflow on a finite factor.
       scale = gpu_column_norm(1,udw_D(i,2,nfe))
       if (Control_Is_Finite(scale)) xr = max(xr,scale)
       scale = gpu_column_norm(1,udw_D(i,1,nfe))
       if (Control_Is_Finite(scale)) xl = max(xl,scale)
    enddo
    if (present(owner) .and. present(nf)) then
       write(error_unit,'(A,I0,A,I0)') 'Resident group: non-finite CGR, walker=',owner,' flavour=',nf
       write(error_unit,'(A)') '     The scaled matrix of the default stabilisation may have overflowed (H2).'
    else
       write(error_unit,'(A)') 'CGR (GPU path): the determinant phase is not finite; most likely the scaled matrix of the default stabilisation overflowed (H2).'
    endif
    write(error_unit,'(A,ES11.3E3,A,ES11.3E3)') '     largest finite scales: right ', xr, ', left ', xl
    write(error_unit,'(A)') '     The inverse temperature is too large for the default stabilisation: configure with LOG (log scales, works on such inputs) or reduce Beta, U or Nwrap.'
    call info_line('GPU error: non-finite CGR phase, scaled matrix overflow (H2)')
    call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
  end subroutine h2_overflow_stop

!--------------------------------------------------------------------
!> @brief
!> CGR(Phase, NVAR, GRUP, udvr, udvl) of cgr1_mod for the device states of flavour nfe (udvl = slot 1, udvr = slot 2).
!> @details
!> During a sweep (resident), G is device-authoritative.  The wrapped G for the precision check is G_d(:,:,nf) (device to
!> device; uploaded from G once if the device copy is stale), the new G goes to G_d(:,:,nf) and the host G is NOT written
!> (host readers fetch the stale copy through gpu_g_host). In a self-test (resident = .false.) G(:,:,nf) on the
!> host receives the new Green function and G_d is not touched.
!> with_prec: the precision check of Control_PrecisionG against the incoming G (the wrapped one), as a device reduction.
!> The returned phase is checked by Control_Check_Phase.
!> @param[in] nfe, nf, nvar flavour index (stored), flavour, CGR variant
!> @param[inout] G Green function (host)
!> @param[out] phase phase of the determinant, as CGR
!> @param[in] with_prec precision check on/off
!> @param[inout] device owner of the UDV flags, solver scratch and G mirror
!> @param[in] resident keep the result in G_d for subsequent device operations
!> @param[out] chk optional (with_prec): the four numbers of the check, xmax, xsum, number of non-finite entries of the new and
!>   of the wrapped G; if present they are returned and Control_PrecisionG_vals is NOT called (the stabilisation slot judges
!>   them, stabilisation_mod), if absent the check is judged here (Langevin force pass, tests)
!--------------------------------------------------------------------
  Subroutine gpu_stab_cgr(device, nfe, nf, nvar, G, phase, with_prec, resident, chk, stats)
    Use walker_report_mod, only: control_stats_t
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nfe, nf, nvar
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(Ndim,Ndim,N_FL)
    Complex (Kind=Kind(0.d0)), intent(out) :: phase
    Logical, intent(in) :: with_prec
    Logical, intent(in) :: resident
    Type (g_check_t), intent(inout), optional :: chk
    Type(control_stats_t), optional, intent(inout) :: stats
    Integer :: n, i, j
    Real (Kind=Kind(0.d0)) :: xmax, xsum
    Integer :: nna, nnb
    Integer :: id

    call st_tic(ST_CGR)
    n = s_N
    call gpu_stab_require(device)
    if (resident) id=device%g%owner()
    if (with_prec) then
       if (resident) then
          call device%g%to_device(id,nf,G,'G, before the stabilisation')
          call device%g%device_read(id,nf)
          !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
       call dev_cgr(device, nfe, nvar)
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
    if (resident .and. with_prec .and. fuse_stab() .and. .not. associated(kn_prec)) then
       ! ticket #154: the new G into G_d and the precision numbers (k_prec) in one region
       call k_cgr_end(n, st_Gn, G_d(1,1,nf), st_Gt, st_r, st_pw)
       call device%g%device_wrote(id,nf)
       call Sync_to_host_r('precision numbers', 4, st_r(4))
       xmax = st_r(4); xsum = st_r(5); nna = nint(st_r(6)); nnb = nint(st_r(7))
       if (present(chk)) then
          chk%xmax = xmax; chk%xsum = xsum; chk%n_bad_new = nna; chk%n_bad_old = nnb
       else
          If (.not.present(stats)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          call Control_PrecisionG_vals(stats,xmax, xsum, nna, nnb, n)
       endif
       call st_toc(ST_CGR)
       return
    endif
    if (resident) then
       ! the new G becomes the device Green function (device to device)
       !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
       do j = 1, n
          do i = 1, n
             G_d(i,j,nf) = st_Gn(i,j)
          enddo
       enddo
       call device%g%device_wrote(id,nf)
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
          If (.not.present(stats)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          call Control_PrecisionG_vals(stats,xmax, xsum, nna, nnb, n)
       endif
    endif
    call st_toc(ST_CGR)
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
  Subroutine dev_cgr(device, nfe, nvar)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nfe, nvar
    Integer :: n, info
    Complex (Kind=Kind(0.d0)) :: ph0
    Logical :: use_lu, use_tr

    n = s_N
    ! RHS = U_R^dagger U_L  (sA),  T = V_R V_L  (sB)
    call la_zgemm('C', 'N', n, n, n, z1, udw_U(1,1,2,nfe), n, udw_U(1,1,1,nfe), n, z0, sA, n)
    call la_zgemm('N', 'N', n, n, n, z1, udw_V(1,1,2,nfe), n, udw_V(1,1,1,nfe), n, z0, sB, n)
#if !(defined(STABLOG) || defined(STAB3))
    if (cgr_mode == 0 .and. fuse_stab() .and. .not. associated(kn_tpup)) then
       ! ticket #154: k_tpup, the tracked phase (k_det_phase_u) and T^dagger (nvar 2) in one region
       if (.not. (device%w_det_ok(1,nfe) .and. device%w_det_ok(2,nfe))) call untracked_fail(nfe)
       call k_cgr_pre(n, sB, sA, udw_D(1,2,nfe), udw_D(1,1,nfe), udw_det(1,nfe), st_c, merge(1, 0, fault == 4), nvar, sC)
       if (nvar == 1) then
          call cgr_solve(device, nfe, nvar, sB, z1, .true.)
       else
          call cgr_solve(device, nfe, nvar, sC, z1, .true.)
       endif
       return
    endif
#endif
#if defined(STABLOG)
    call k_tpup_log(n, sB, sA, udw_L(1,2,nfe), udw_L(1,1,nfe))
#elif defined(STAB3)
    call k_tpup_stab3(n, sB, sA, udw_D(1,2,nfe), udw_D(1,1,nfe))
#else
    call k_tpup(n, sB, sA, udw_D(1,2,nfe), udw_D(1,1,nfe))
#endif
    ! NOTE: upstream's one-time "Large number encountered" warning of CGR is omitted here (the scale test of decompose warns instead).
    ! det(U_R^dagger U_L): from the tracked dets of U_L and U_R (cs(7), on the device, no transfer) and / or from the LU of the RHS.
    use_tr = (cgr_mode /= 1)
    use_lu = (cgr_mode /= 0)
    ph0 = z1
    if (use_tr) then
       if (.not. (device%w_det_ok(1,nfe) .and. device%w_det_ok(2,nfe))) call untracked_fail(nfe)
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
    if (nvar == 1) then
       call cgr_solve(device, nfe, nvar, sB, ph0, use_tr)
    else
       call k_ct(n, sB, n, sC, n)                          ! T = T^dagger
       call cgr_solve(device, nfe, nvar, sC, ph0, use_tr)
    endif
  end subroutine dev_cgr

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
  Subroutine gpu_stab_untrack(device, slot, nfe)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: slot, nfe
    device%w_det_ok(slot,nfe) = .false.
  end subroutine gpu_stab_untrack


  !> The part of CGR after the matrix T = TPUP is built: QR, phase, solve.  T is destroyed.  Result in st_Gn, phase st_c(3).
  !> ph0: the LU phase (host), used if devph is .false.; devph: the tracked phase st_c(7) on the device is used instead.
  Subroutine cgr_solve(device, nfe, nvar, T, ph0, devph)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Integer, intent(in) :: nfe, nvar
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(s_N,s_N)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph0
    Logical, intent(in) :: devph
    Integer :: n, sgn, info
    Complex (Kind=Kind(0.d0)) :: ph1
    Logical :: bgs, fz

    n = s_N
    bgs = .false.
    info = 0
#if defined(STABLOG) || defined(STAB3)
    ! STABLOG, STAB3: host ZGEQP3 (upstream numerics; for STAB3 the pre-pivoted QR doubled the Precision Green, P2_6_stab_design.md): D->H of T, H->D of the factors, tau, ipvt (unavoidable: no device QRCP, 16 N^2 B each way)
    call Sync_to_host('host QR of the stabilisation', size(T), T)
    st_ipvt = 0
    call la_zgeqp3(n, n, T, n, st_ipvt, st_tau, device%st_work, s_lw, device%st_rw, info)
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
          bgs = dev_bgs_qr(device, 2, n, T, sC, st_Gn, sA)
       else                                              ! T is sC: Q in sB
          bgs = dev_bgs_qr(device, 2, n, T, sB, st_Gn, sA)
       endif
    endif
    if (.not. bgs) then
       call la_zqrpp(n, n, T, n, st_ipvt, st_tau, device%st_work, s_lw, info)
       if (info /= 0) call lapack_fail('CGR: la_zqrpp (-101: NaN or Inf in the matrix)', info)
    endif
    call fault_perm()
    if (bgs) call k_zero_c(n, st_tau)                     ! no reflectors: det(H_i) = 1 in k_cgr_phase, det(Q) enters below
#endif
    ph1 = z1
    call Pivot_phase(ph1, st_ipvt, n)
    sgn = nint(real(ph1))
    fz = (.not. bgs) .and. fuse_stab() .and. .not. (associated(kn_cgr_phase) .or. associated(kn_ct))
    if (fz) then
       ! ticket #154: k_diagabs, k_divrows, k_cgr_phase and the right-hand side (k_ct / k_copy_c below) in one region
       if (nvar == 1) then
          call k_cgr_mid(n, T, st_Dl, st_tau, st_c, nvar, sgn, merge(1, 0, fault == 2), ph0, merge(1, 0, devph), &
               &         udw_U(1,1,2,nfe), sA)
       else
          call k_cgr_mid(n, T, st_Dl, st_tau, st_c, nvar, sgn, merge(1, 0, fault == 2), ph0, merge(1, 0, devph), &
               &         udw_U(1,1,1,nfe), sA)
       endif
    else
       call k_diagabs(n, T, n, st_Dl)
       call k_divrows(n, T, n, st_Dl)
       call k_cgr_phase(n, T, n, st_tau, st_c, nvar, sgn, merge(1, 0, fault == 2), ph0, merge(1, 0, devph))
    endif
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
       if (.not. fz) call k_ct(n, udw_U(1,1,2,nfe), n, sA, n)   ! RHS = U_R^dagger
#if defined(STABLOG)
       call k_rowscale_log(n, sA, n, udw_L(1,2,nfe))
#elif defined(STAB3)
       call k_rowscale_d(n, sA, n, udw_D(1,2,nfe))
#endif
       call la_zunmqr('L', 'C', n, n, n, T, n, st_tau, sA, n, device%st_work, s_lw, info)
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
       if (.not. fz) call k_copy_c(n*n, udw_U(1,1,1,nfe), sA)   ! RHS = U_L
#if defined(STABLOG)
       call k_colscale_log(n, sA, n, udw_L(1,1,nfe))
#elif defined(STAB3)
       call k_colscale_d(n, sA, n, udw_D(1,1,nfe))
#endif
       call la_zunmqr('R', 'N', n, n, n, T, n, st_tau, sA, n, device%st_work, s_lw, info)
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
!> @param[out] used .true. if the BCGS2 result was used (no Householder retry)
!> @param[in] reject optional, .true.: the orthogonality guard rejects the BCGS2 result (forces the Householder retry)
!> @param[in] passes optional, CholQR passes per panel (default 2; 1 plants a less orthogonal Q for the guard test)
!> @param[out] orth optional, ||Q^H Q - I||_max measured by the guard (-1 if the guard was not reached)
!--------------------------------------------------------------------
  Subroutine gpu_stab_bgs_check(device, side, use_bgs, U, D, V, cs, used, reject, passes, orth)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Character (len=1), intent(in) :: side
    Logical, intent(in) :: use_bgs
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(:,:), D(:), V(:,:)
    Complex (Kind=Kind(0.d0)), intent(out) :: cs(8)
    Logical, intent(out) :: used
    Logical, intent(in), optional :: reject
    Integer, intent(in), optional :: passes
    Real (Kind=Kind(0.d0)), intent(out), optional :: orth
#if !defined(STABLOG)
    Logical :: keep
    Integer(int64) :: c0, f0
    Integer :: n
#endif
    used = .false.
    cs = z0
    if (present(orth)) orth = -1.d0
#if !defined(STABLOG)
    if (.not. allocated(bg_G)) return
    n = s_N
    keep = bgs_on
    bgs_on = use_bgs
    bgs_force_reject = .false.
    if (present(reject)) bgs_force_reject = reject
    if (present(passes)) bgs_passes = passes
    st_r(8) = -1.d0
    c0 = bgs_calls(1); f0 = bgs_fb_chol(1) + bgs_fb_orth(1) + bgs_fb_nan(1)
    udw_U(:,:,2,1) = U; udw_V(:,:,2,1) = V; udw_D(:,2,1) = D
    ! self-test: H->D of the input state
    call Sync_to_device('self-test', n*n, udw_U(1,1,2,1))
    call Sync_to_device('self-test', n*n, udw_V(1,1,2,1))
    call Sync_to_device('self-test', n, udw_D(1,2,1))
    call dev_decompose(device, side, udw_U(1,1,2,1), udw_V(1,1,2,1), udw_D(1,2,1))
    ! self-test: D->H of the result
    call Sync_to_host('self-test', n*n, udw_U(1,1,2,1))
    call Sync_to_host('self-test', n*n, udw_V(1,1,2,1))
    call Sync_to_host('self-test', n, udw_D(1,2,1))
    call Sync_to_host('self-test', 8, st_c(1))
    U = udw_U(:,:,2,1); V = udw_V(:,:,2,1); D = udw_D(:,2,1); cs = st_c(1:8)
    used = use_bgs .and. bgs_calls(1) == c0 + 1 .and. bgs_fb_chol(1) + bgs_fb_orth(1) + bgs_fb_nan(1) == f0
    if (present(orth)) orth = st_r(8)                   ! ||Q^H Q - I||_max measured by the guard (-1: not reached)
    bgs_on = keep
    bgs_force_reject = .false.
    bgs_passes = 2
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
    Integer :: ser_i
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,n)
    Integer, intent(in) :: ipiv(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    if (associated(kn_det_phase)) then
       call kn_det_phase(n, lda, A, ipiv, cs)
       return
    endif
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    call gpu_lu_products(n,A,lda,ipiv,cs)
    enddo
  end subroutine k_det_phase

  !> @brief Return the normalised and raw products of a pivoted LU.
  !> @details gpu_lu_phase_select chooses between them on the host.
  Subroutine gpu_lu_products(n,A,lda,ipiv,cs)
    !$omp declare target
    Integer, intent(in) :: n, lda, ipiv(n)
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Complex (Kind=Kind(0.d0)) :: raw, p
    Real (Kind=Kind(0.d0)) :: amod
    Integer :: i, sg
    Logical :: zero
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
  end subroutine gpu_lu_products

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
    !$omp target teams distribute parallel do OMP_TARGET_TL
    do i = 1, nel
       d(i) = cmplx(1.d0, 0.d0, kind(0.d0))
    enddo
  end subroutine k_set_one

  !> d(1) = det(A)/|det A| for A = Q R from ZGEQRF (A holds R and the reflectors, tau their scalars): prod det(H_i) * prod R_ii/|R_ii|.
  !> The raw product of the R_ii is never formed (it under/overflows for large N).  A zero R_ii gives d = 0.  Serial loop on the device.
  Subroutine k_det_qr(n, A, lda, tau, d)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n, lda
    Complex (Kind=Kind(0.d0)), intent(in) :: A(lda,n), tau(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: d(1:1)
    Complex (Kind=Kind(0.d0)) :: p
    Real (Kind=Kind(0.d0)) :: amod
    Integer :: i
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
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
    enddo
  end subroutine k_det_qr

  !> cs(7) = conj(det)/|det| with det = det(U_R^dagger U_L) = conj(dR) dL, the tracked dets dw(1) = U_L, dw(2) = U_R (one tracked CGR
  !> phase, no LU).  bad = 1: fault injection (ALF_GPU_FAULT_STAB=det, the sign of the phase is flipped).
  Subroutine k_det_phase_u(dw, cs, bad)
    Implicit none
    Integer :: ser_i
    Complex (Kind=Kind(0.d0)), intent(in) :: dw(2)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Integer, intent(in) :: bad
    Complex (Kind=Kind(0.d0)) :: det
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    det = gpu_tracked_phase(dw)
    if (bad == 1) det = -det
    cs(7) = det
    enddo
  end subroutine k_det_phase_u

  !> @brief Phase from the tracked left and right determinants.
  !> @details dw(1) belongs to U_L, dw(2) to U_R.
  Complex (Kind=Kind(0.d0)) Function gpu_tracked_phase(dw) Result(det)
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: dw(2)
    det = conjg(conjg(dw(2))*dw(1))
    det = det/abs(det)
  end function gpu_tracked_phase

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
    Type (qmc_walker_t), intent(inout) :: walker
    Integer :: nfe, slot, nst
    call gpu_stab_require(walker%device)
    call gpu_put_udv(walker)
    if (s_proj) return                                    ! projector: CGRP takes its phase from the LU of S, no det tracking
    do nfe = 1, s_nfe
       do slot = 1, 2
          call upload_det(walker%device, udw_U(1,1,slot,nfe), udw_det(slot,nfe))
       enddo
       do nst = 1, s_nstm
          call upload_det(walker%device, udv_U(1,1,nst,nfe), udv_det(nst,nfe))
       enddo
    enddo
    ! D->H of the dets of the uploaded slots, to set the flags (once per run)
    call Sync_to_host('reflector determinants', size(udw_det), udw_det)
    call Sync_to_host('reflector determinants', size(udv_det), udv_det)
    do nfe = 1, s_nfe
       do slot = 1, 2
          walker%device%w_det_ok(slot,nfe) = det_valid(udw_det(slot,nfe))
       enddo
       do nst = 1, s_nstm
          walker%device%st_det_ok(nst,nfe) = det_valid(udv_det(nst,nfe))
       enddo
    enddo
  end subroutine gpu_stab_put_udv

!--------------------------------------------------------------------
!> @brief
!> Tempering (TEMPERING without PARALLEL_PARAMS), before Exchange_Step, and before Global_Updates (Global_moves): the host walker becomes current.  Exchange_Step is
!> host code (weights from udvl/udvst, MPI swap of nsigma, GR and the stacks); on the device path the device owns them.
!> D->H of udvst, udvl, udvr and of G.  The call site is the start of a sweep: no low-rank update may be pending.
!> @param[inout] walker the owner of the tempering configuration
!--------------------------------------------------------------------
  Subroutine gpu_temper_pre(walker)
    Implicit none
    Type (qmc_walker_t), intent(inout) :: walker
    if (.not. gpu_stab_on) return
    if (gpu_lr_pending() /= 0) then
       write(error_unit,*) 'gpu_temper_pre: pending low-rank update at the tempering exchange'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    call gpu_stab_require(walker%device)
    call gpu_get_udv(walker)
    call gpu_g_host(walker%device%g,walker%GR)
  end subroutine gpu_temper_pre

!--------------------------------------------------------------------
!> @brief
!> Tempering, after Exchange_Step, and after Global_Updates: fields, stacks and G of the (possibly new) configuration back to the device.  The stacks go
!> through gpu_stab_put_udv (it re-derives the tracked det(U) of every slot); G was written by the host (CGR or MPI swap), the
!> device copy is marked stale and uploaded at its next use.  ALF_GPU_FAULT=temper keeps the old nsigma_d (negative control).
!> @param[in] walker the owner of the tempering configuration
!--------------------------------------------------------------------
  Subroutine gpu_temper_post(walker)
    Implicit none
    Type (qmc_walker_t), intent(inout) :: walker
    if (.not. gpu_active) return
    if (gpu_stab_on) call gpu_stab_require(walker%device)
    if (.not. Debug_is('gpu_fault', 'temper')) then
       nsigma_d = walker%sigma%f
       call Sync_to_device('fields, after host code', size(nsigma_d), nsigma_d)
    endif
    if (.not. gpu_stab_on) return
    call gpu_stab_put_udv(walker)
    call gpu_g_host_wrote(walker%device%g)
  end subroutine gpu_temper_post

!--------------------------------------------------------------------
!> @brief
!> For N_walkers > 1, save the device values of G, UDV, determinants and fields
!> in slot iw. Validity stays with the walker while its slot is parked.
!> The mapped scratch is reused only after completion and the low-rank flush.
!> @param[inout] walker owner of the parked or restored device state
!> @param[in] iw walker index, nw number of walkers in the process
!--------------------------------------------------------------------
  Subroutine gpu_walker_store(walker, iw, nw)
    Implicit none
    Type(qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: iw, nw
    if (.not. gpu_active .or. nw == 1) return
    if (gpu_lr_pending() /= 0) then
       write(error_unit,*) 'gpu_walker_store: pending low-rank update at the walker switch'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    if (walker%updates%gsave_on .or. walker%updates%valid) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    call walker%device%require_idle()
    call walker%device%g%complete(walker%logical_id,gpu_lr_pending())
    call walker_xfer(iw, nw, .true.)
    call walker%device%g%park(walker%logical_id,iw)
  end subroutine gpu_walker_store

  Subroutine gpu_walker_load(walker, iw, nw)
    Implicit none
    Type(qmc_walker_t), intent(inout) :: walker
    Integer, intent(in) :: iw, nw
    if (.not. gpu_active .or. nw == 1) return
    if (.not.allocated(wk_c)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (iw<1 .or. iw>size(wk_c,2)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    call walker%device%g%resume(walker%logical_id,walker%GR,iw)
    if (Debug_is('gpu_fault', 'walker')) return     ! negative control: the next walker runs on the state of the last one
    call walker_xfer(iw, nw, .false.)
  end subroutine gpu_walker_load

  Subroutine gpu_walker_finalize()
    Implicit none
    if (.not. allocated(wk_c)) return
    call Dev_unmap_walkers()
    deallocate(wk_c, wk_r)
  end subroutine gpu_walker_finalize

  Subroutine walker_xfer(iw, nw, store)
    Implicit none
    Integer, intent(in) :: iw, nw
    Logical, intent(in) :: store
    Integer :: oc, orr, status
    Integer(int64) :: nc, nr
    Character(len=256) :: message
    if (iw<1 .or. iw>nw) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (.not. allocated(wk_c)) then
       nc = size(G_d,kind=int64) + size(udv_U,kind=int64) + size(udv_V,kind=int64) + size(udv_D,kind=int64) + &
            & size(udw_U,kind=int64) + size(udw_V,kind=int64) + size(udw_D,kind=int64) + size(nsigma_d,kind=int64)
       nr = size(udv_L,kind=int64) + size(udw_L,kind=int64)
       if (gpu_stab_on) nc=nc+size(udw_det,kind=int64)+size(udv_det,kind=int64)
       ! The k_copy offsets and lengths are default integers.
       if (max(nc,nr)>huge(0) .or. nc>huge(0_int64)/nw/16 .or. nr>huge(0_int64)/nw/8) then
          write(error_unit,'(A)') 'Walker slot extent overflow'
          call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       endif
       allocate(wk_c(nc,nw),wk_r(nr,nw),stat=status,errmsg=message)
       if (status/=0) then
          write(error_unit,'(A)') trim(message)
          call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       endif
       call Dev_map_walkers()
    endif
    if (nw/=size(wk_c,2)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (store) call Dev_require_free_slot(iw)
    oc = 0; orr = 0
    call xc(size(G_d), G_d)
    call xc(size(udv_U), udv_U); call xc(size(udv_V), udv_V); call xc(size(udv_D), udv_D)
    call xc(size(udw_U), udw_U); call xc(size(udw_V), udw_V); call xc(size(udw_D), udw_D)
    call xc(size(nsigma_d), nsigma_d)
    call xr(size(udv_L), udv_L); call xr(size(udw_L), udw_L)
    if (.not.store) then
       ! the host copy of nsigma_d is kept in step with the device one (the low-rank fast path reads it): D->H
       ! (GPU=host shares the memory, so only an offload device sees a stale host copy here)
       call Sync_to_host('fields, walker load', size(nsigma_d), nsigma_d)
    endif
    if (.not. gpu_stab_on) return
    call xc(size(udw_det), udw_det); call xc(size(udv_det), udv_det)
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
  Subroutine upload_det(device, U, d)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Complex (Kind=Kind(0.d0)), intent(in) :: U(s_N,s_N)
    Complex (Kind=Kind(0.d0)), intent(inout) :: d(1:1)
    integer :: info
    call k_copy_c(s_N*s_N, U, sA)
    call la_zgeqrf(s_N, s_N, sA, s_N, st_tau, device%st_work, s_lw, info)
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) private(x) OMP_TARGET_TL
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
    Integer :: ser_i
    Integer, intent(in) :: n, ld, sgn
    Logical, intent(in) :: cj
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n), tau(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    if (associated(kn_phase)) then
       call kn_phase(n, ld, U, sgn, cj, tau, cs)
       return
    endif
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    call gpu_qr_phase(n,U,ld,sgn,cj,cs,tau)
    enddo
  end subroutine k_phase

  !> @brief Phase of V and the tracked determinant of the new U.
  !> @details All Householder kernels use the same permutation sign,
  !> side-dependent conjugation and unit-modulus reflector factors.
  Subroutine gpu_qr_phase(n,U,ld,sgn,cj,cs,tau)
    !$omp declare target
    Integer, intent(in) :: n, ld, sgn
    Logical, intent(in) :: cj
    Complex (Kind=Kind(0.d0)), intent(in) :: U(ld,n), tau(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Complex (Kind=Kind(0.d0)) :: ph, dq
    Integer :: i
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
  end subroutine gpu_qr_phase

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
    !$omp target teams distribute parallel do OMP_TARGET_TL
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
    !$omp target teams distribute parallel do OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do OMP_TARGET_TL
    do i = 1, n
       W(i) = L(perm(i))
    enddo
  end subroutine k_perm_vec
#endif

#if !(defined(STABLOG) || defined(STAB3))
!> Ticket #154 (fuse_stab, default STAB, tracked phase): the part of dev_cgr between the GEMMs and the QR in one serial region:
!> T = Dr T Dl + R (k_tpup), cs(7) = tracked phase conj(det)/|det|, det = conj(dw(2)) dw(1) (k_det_phase_u; bad = 1 flips it) and,
!> for nvar = 2, Tc = T^dagger (k_ct).  Same element operations in the same order as the kernels.
  Subroutine k_cgr_pre(n, T, R, Dr, Dl, dw, cs, bad, nvar, Tc)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n, bad, nvar
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(n,n), cs(8), Tc(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: R(n,n), Dr(n), Dl(n), dw(2)
    Integer :: i, j
    Complex (Kind=Kind(0.d0)) :: det
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    do j = 1, n
       do i = 1, n
          T(i,j) = tpup_product(Dr(i),T(i,j),Dl(j))
          T(i,j) = T(i,j) + R(i,j)
       enddo
    enddo
    det = gpu_tracked_phase(dw)
    if (bad == 1) det = -det
    cs(7) = det
    if (nvar == 2) then
       do j = 1, n
          do i = 1, n
             Tc(i,j) = conjg(T(j,i))
          enddo
       enddo
    endif
    enddo
  end subroutine k_cgr_pre
#endif

!> Ticket #154 (fuse_stab): the part of cgr_solve after the QR in one serial region: Dl = |R_ii| (k_diagabs), R scaled (k_divrows),
!> cs(3) = the CGR phase (k_cgr_phase, arguments as there) and the right-hand side B = Us^dagger (nvar 1, k_ct of U_R) or Us
!> (nvar 2, k_copy_c of U_L).
  Subroutine k_cgr_mid(n, T, Dl, tau, cs, nvar, sgn, bad, ph0, dev, Us, B)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n, nvar, sgn, bad, dev
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(n,n), Dl(n), cs(8), B(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: tau(n), Us(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph0
    Complex (Kind=Kind(0.d0)) :: ph
    Real (Kind=Kind(0.d0)) :: ph0r, ph0i
    Integer :: i, j
    ! ph0 enters as two reals (no complex scalar in a target region, KNOWN_ISSUES G5; no map(to:) copy per launch)
    ph0r = real(ph0, kind(0.d0)); ph0i = aimag(ph0)
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    do i = 1, n
       Dl(i) = cmplx(abs(T(i,i)), 0.d0, kind(0.d0))
    enddo
    do j = 1, n
       do i = 1, n
          if (j >= i) T(i,j) = div_re(T(i,j), Dl(i))
       enddo
    enddo
    if (dev == 1) then
       ph = cs(7)
    else
       ph = cmplx(ph0r, ph0i, kind(0.d0))
    endif
    ph = gpu_cgr_factor_phase(n,T,n,tau,nvar,sgn,ph)
    if (bad == 1) ph = -ph
    cs(3) = ph
    do j = 1, n
       do i = 1, n
          if (nvar == 1) then
             B(i,j) = conjg(Us(j,i))
          else
             B(i,j) = Us(i,j)
          endif
       enddo
    enddo
    enddo
  end subroutine k_cgr_mid

!> Ticket #154 (fuse_stab): the end of gpu_stab_cgr (with mirror and precision check) in one serial region: Gd = Gn, then the
!> precision numbers of k_prec (r(4) max |Gn - Gt|, r(5) the sum in k_prec's order: column sums pw(j), added in order,
!> r(6), r(7) the non-finite entries of Gn, Gt).
  Subroutine k_cgr_end(n, Gn, Gd, Gt, r, pw)
    Implicit none
    Integer :: ser_i
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: Gn(n,n), Gt(n,n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gd(n,n)
    Real (Kind=Kind(0.d0)), intent(inout) :: r(16), pw(n)
    Integer :: i, j, na, nb
    Real (Kind=Kind(0.d0)) :: xm, xs, cs
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    do j = 1, n
       do i = 1, n
          Gd(i,j) = Gn(i,j)
       enddo
    enddo
    xm = 0.d0; na = 0; nb = 0
    do j = 1, n
       call gpu_column_deviation(n,Gn(1,j),Gt(1,j),xm,cs,na,nb)
       pw(j) = cs
    enddo
    xs = 0.d0
    do j = 1, n
       xs = xs + pw(j)
    enddo
    r(5) = xs
    r(4) = xm
    r(6) = real(na, kind(0.d0))
    r(7) = real(nb, kind(0.d0))
    enddo
  end subroutine k_cgr_end

  !> @brief Add one column to a matrix precision check in fixed row order.
  !> @details Return its sum separately so each column can run independently.
  Subroutine gpu_column_deviation(n,Gn,Gt,xm,cs,na,nb)
    !$omp declare target
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(in) :: Gn(n), Gt(n)
    Real (Kind=Kind(0.d0)), intent(inout) :: xm
    Real (Kind=Kind(0.d0)), intent(out) :: cs
    Integer, intent(inout) :: na,nb
    Real (Kind=Kind(0.d0)) :: d
    Logical :: fa,fb
    Integer :: i
    cs = 0.d0
    do i = 1, n
       fa = is_nonfinite(real(Gn(i))) .or. is_nonfinite(aimag(Gn(i)))
       fb = is_nonfinite(real(Gt(i))) .or. is_nonfinite(aimag(Gt(i)))
       if (fa) na = na + 1
       if (fb) nb = nb + 1
       if (.not. (fa .or. fb)) then
          d = abs(Gn(i) - Gt(i))
          cs = cs + d
          xm = max(xm, d)
       endif
    enddo
  end subroutine gpu_column_deviation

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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) private(sv) OMP_TARGET_TL
    do j = 1, n
       do i = 1, n
          sv = 1.d0 / real(D(j))
          A(i,j) = A(i,j) * sv
       enddo
    enddo
  end subroutine k_colinv

  ! Check x*y for finite nonnegative inputs without a division by a
  ! near-limit factor. If their binary exponents sum to 1025, the two
  ! significands in [1,2) decide whether the rounded product reaches 2^1024.
  Logical Function product_overflows(x,y) Result(overflow)
    !$omp declare target
    Real (Kind=Kind(0.d0)), intent(in) :: x,y
    Integer(int64), parameter :: fraction_mask=int(z'000fffffffffffff',int64), unit=int(z'3ff0000000000000',int64)
    Integer :: e
    Real (Kind=Kind(0.d0)) :: a,b
    e = bits_exponent(x) + bits_exponent(y)
    overflow = e > 1025
    if (e == 1025) then
       a = transfer(ior(iand(transfer(x,0_int64),fraction_mask),unit),0.d0)
       b = transfer(ior(iand(transfer(y,0_int64),fraction_mask),unit),0.d0)
       overflow = a*b >= 2.d0
    endif
  end function product_overflows

  !> @brief Form one entry of the grouped default CGR, checking both scales.
  !> @details D is real and positive. For extreme inputs check each product
  !> in order. A non-finite sentinel reaches the usual column-norm transfer
  !> and identifies the walker and flavour before QR, also with traps enabled.
  Complex (Kind=Kind(0.d0)) Function gpu_tpup_entry(dr,v,dl,rhs) Result(t)
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: dr,v,dl,rhs
    Complex (Kind=Kind(0.d0)) :: scaled
    Real (Kind=Kind(0.d0)) :: m,bad
    m = max(abs(real(v)),abs(aimag(v)))
    if (max(real(dr),real(dl),m) < 2.d0**340) then
       t = tpup_product(dr,v,dl) + rhs
    else
       ! Use a scalar bit transfer. A constant array here can introduce
       ! an address with no device symbol in the target procedure.
       bad = transfer(int(z'7ff8000000000000',int64),0.d0)
       t = cmplx(bad,0.d0,kind=kind(0.d0))
       if (product_overflows(real(dr),m)) return
       scaled = real(dr)*v
       if (product_overflows(real(dl),max(abs(real(scaled)),abs(aimag(scaled))))) return
       t = scaled*real(dl) + rhs
    endif
  end function gpu_tpup_entry

  ! The individual kernels assign the scaled entry before adding the
  ! right hand side. Moving the addition into this function changes
  ! contraction in the width-one reconstruction under fast math.
  Complex (Kind=Kind(0.d0)) Function tpup_product(dr,v,dl) Result(t)
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: dr,v,dl
    t = dr * v * dl
  end function tpup_product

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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
    do j = 1, n
       do i = 1, n
          T(i,j) = tpup_product(Dr(i),T(i,j),Dl(j))
          T(i,j) = T(i,j) + R(i,j)
       enddo
    enddo
  end subroutine k_tpup

#if defined(STAB3)
  ! STAB3 CGR: the four cases of cgr1_mod (scales > 1 enter as 1/D, so no product of two large scales is formed)
  Subroutine k_tpup_stab3(n, T, R, Dr, Dl)
    Implicit none
    Integer, intent(in) :: n
    Complex (Kind=Kind(0.d0)), intent(inout) :: T(n,n)
    Complex (Kind=Kind(0.d0)), intent(in) :: R(n,n), Dr(n), Dl(n)
    Integer :: i, j
    Complex (Kind=Kind(0.d0)) :: dup, dlj
    !$omp target teams distribute parallel do collapse(2) private(dup, dlj) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) private(lr_i, ll_j, dup, dlj) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
    Integer :: ser_i
    Integer, intent(in) :: n, ld, nvar, sgn, bad, dev
    Complex (Kind=Kind(0.d0)), intent(in) :: T(ld,n), tau(n)
    Complex (Kind=Kind(0.d0)), intent(inout) :: cs(8)
    Complex (Kind=Kind(0.d0)), intent(in) :: ph0
    Complex (Kind=Kind(0.d0)) :: ph
    Real (Kind=Kind(0.d0)) :: ph0r, ph0i
    if (associated(kn_cgr_phase)) then
       call kn_cgr_phase(n, ld, T, tau, cs, nvar, sgn, bad, ph0, dev)
       return
    endif
    ! map(to:): nvfortran 25.7 drops the imaginary part of an implicitly firstprivate complex scalar in a serial target region
    ! (KNOWN_ISSUES G5); ph0 enters as two reals
    ph0r = real(ph0, kind(0.d0)); ph0i = aimag(ph0)
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    if (dev == 1) then
       ph = cs(7)
    else
       ph = cmplx(ph0r, ph0i, kind(0.d0))
    endif
    ph = gpu_cgr_factor_phase(n,T,ld,tau,nvar,sgn,ph)
    if (bad == 1) ph = -ph
    cs(3) = ph
    enddo
  end subroutine k_cgr_phase

  !> @brief Finish the CGR phase from the pre-pivoted Householder factors.
  !> @details For variant 2 the input matrix was conjugate-transposed,
  !> so both the diagonal and the reflectors must be conjugated here.
  Complex (Kind=Kind(0.d0)) Function gpu_cgr_factor_phase(n,T,ld,tau,nvar,sgn,base) Result(ph)
    !$omp declare target
    Integer, intent(in) :: n, ld, nvar, sgn
    Complex (Kind=Kind(0.d0)), intent(in) :: T(ld,n), tau(n), base
    Complex (Kind=Kind(0.d0)) :: z
    Real (Kind=Kind(0.d0)) :: x
    Integer :: i
    ph = base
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
  end function gpu_cgr_factor_phase

  ! scale test: r(1) = number of NaN or Inf scales, r(2) = Re D(1), r(3) = Re D(n)
  Subroutine k_testscale(n, D, r)
    Implicit none
    Integer :: ser_i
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
    !$omp target teams distribute parallel do reduction(+:nn) private(a, b) map(tofrom: nn) OMP_TARGET_TL
    do i = 1, n
       a = real(D(i)); b = aimag(D(i))
       if (is_nonfinite(a) .or. is_nonfinite(b)) nn = nn + 1
    enddo
    if (fault == 3) nn = nn + 1                             ! negative control (ALF_GPU_FAULT_STAB=nan)
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    r(1) = real(nn, kind(0.d0))
    r(2) = real(D(1))
    r(3) = real(D(n))
    enddo
  end subroutine k_testscale

  ! precision check: r(4) = max |A-B|, r(5) = sum |A-B|, r(6)/r(7) = number of NaN or Inf entries in A / B (not in max/sum)
  Subroutine k_prec(n, A, B, r)
    Implicit none
    Integer :: ser_i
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
    !$omp target teams distribute parallel do reduction(max:xm) reduction(+:na, nb) private(i, d, fa, fb, cs) map(tofrom: xm, na, nb) OMP_TARGET_TL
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
    gpu_precision_map_bytes = gpu_precision_map_bytes + (storage_size(xm)+storage_size(na)+storage_size(nb))/8
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    xs = 0.d0
    do j = 1, n
       xs = xs + st_pw(j)
    enddo
    r(5) = xs
    enddo
    !$omp target teams distribute parallel do num_teams(1) thread_limit(1)
    do ser_i = 1, 1
    r(4) = xm
    r(6) = real(na, kind(0.d0))
    r(7) = real(nb, kind(0.d0))
    enddo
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

  !> @brief Divide a complex entry by a real scale.
  !> @details z / Re(d), the element operation of k_divrows, for the serial regions of ticket #154: both parts divided exactly, as the
  !> kernel does (one paired division).  Without the two volatile copies -ffast-math turns the two divisions by the same
  !> number in serial code into 1/Re(d) and two multiplications (other rounding: measured with gfortran 16 on arm64).
  Complex (Kind=Kind(0.d0)) function div_re(z, d)
    Implicit none
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: z, d
    Real (Kind=Kind(0.d0)), volatile :: x1, x2
    x1 = real(d); x2 = real(d)
    div_re = cmplx(real(z)/x1, aimag(z)/x2, kind(0.d0))
  end function div_re

  !> @brief Test a real value for NaN or infinity.
  !> @details Inspect the exponent so fast math cannot discard the guard.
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
    bits_exponent = int(ibits(transfer(x, 0_int64), 52, 11)) - 1022   ! F90 ibits/ishft: PGI 24.9 has no shiftr/shiftl
  end function bits_exponent

  ! 2^e for -1022 <= e <= 1023 (a normal power of two) from the bit pattern; device-safe
  Real (Kind=Kind(0.d0)) function bits_pow2(e)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: e
    bits_pow2 = transfer(ishft(int(e + 1023, int64), 52), 0.d0)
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
    !$omp target teams distribute parallel do private(i, mx, s, v) OMP_TARGET_TL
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
    do j = 1, n
       do i = 1, n
          if (j > i) U(i,j) = U(i,j) * cmplx(exp(L(j)-L(i)), 0.d0, kind(0.d0))
       enddo
    enddo
    !$omp target teams distribute parallel do OMP_TARGET_TL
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
!> Debug hook of Setup_gpu: arms the fault of ALF_GPU_FAULT_STAB (perm|phase|nan|det|reject) and runs the self-test when
!> ALF_GPU_SELFTEST=3.  The self-test leaves the device slots dirty: afterwards they are reset to the identity states.
!--------------------------------------------------------------------
  Subroutine gpu_stab_hook(device, nsigma)
    Use Fields_mod, only: Fields
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Type(Fields), intent(in) :: nsigma
    Character (len=64) :: f
    Integer :: st, ib
    Type(CGR_workspace) :: solver
    if (.not. gpu_stab_on) return
    if (Debug_get('gpu_fault_stab', f)) then
       select case (trim(f))
       case ('perm');  fault = 1
       case ('phase'); fault = 2
       case ('nan');   fault = 3
       case ('det');   fault = 4
       case ('reject'); bgs_force_reject = .true.   ! the guard of the QR settings rejects every Q: forced Householder retry
       case default
          ! gpu_env_check refuses this at start; a direct caller (self-test) must not run unarmed
          write(error_unit,'(A)') 'GPU fault value invalid: ALF_GPU_FAULT_STAB='//trim(f)
          call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       end select
    endif
    if (Debug_is('gpu_selftest', '3')) then
       Call solver%alloc(s_N)
       if (s_proj) then
          call gpu_stab_selftest_proj(device, solver, nsigma)
       else
          call gpu_stab_selftest(device, solver, nsigma)
       endif
       Call solver%dealloc()
       do st = 1, s_nfe
          call gpu_stab_reset_l(device, st); call gpu_stab_reset_r(device, st)
          do ib = 1, s_nstm
             call gpu_stab_reset_st(device, ib, st)
          enddo
       enddo
    endif
  end subroutine gpu_stab_hook

  ! download / upload the state of a device slot to / from a host UDV_State object (self-test only)
  Subroutine dl_state(device, slot, nfe, ust)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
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
    ust%det_U = udw_det(slot,nfe); ust%det_ok = device%w_det_ok(slot,nfe)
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
  Subroutine gpu_stab_selftest(device, solver, nsigma)
    Use Fields_mod, only: Fields
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Type(CGR_workspace), intent(inout) :: solver
    Type(Fields), intent(in) :: nsigma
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
       call gpu_stab_reset_l(device, nfe); call gpu_stab_reset_r(device, nfe)
       call gpu_stab_reset_st(device, s_nstm, nfe)
    enddo
    ! ---- left chain
    do nst = s_nstm-1, 1, -1
       NT1 = s_nt(nst+1); NT = s_nt(nst)
       do nfe = 1, s_nfe
          call dl_state(device, 1, nfe, hl(nfe))               ! the host oracle starts from the device input
          ! a non-finite device state fails here: the host decomposition would trap on it (-ffpe-trap, CI debug job)
          if (.not. state_finite(hl(nfe))) call selftest_fail('stab: non-finite scales in the device state (WRAPUL + decompose)')
       enddo
       call WRAPUL(nsigma, NT1, NT, hl)
       call gpu_stab_wrapul(device, NT1, NT)
       do nfe = 1, s_nfe
          call dl_state(device, 1, nfe, dl_(nfe))              ! device result for the comparison
          call state_diff(dl_(nfe), hl(nfe), dU, dV, dS, dP)
          call mx(mu(1), dU); call mx(mv(1), dV); call mx(ms(1), dS); call mx(mp(1), dP)
          call gpu_stab_store_l(device, nst, nfe)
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
          call dl_state(device, 2, nfe, hr(nfe))
       enddo
       call WRAPUR(nsigma, NT1, NT, hr)
       call gpu_stab_wrapur(device, NT1, NT)
       do nfe = 1, s_nfe
          call dl_state(device, 2, nfe, dr_(nfe))
          call state_diff(dr_(nfe), hr(nfe), dU, dV, dS, dP)
          call mx(mu(2), dU); call mx(mv(2), dV); call mx(ms(2), dS); call mx(mp(2), dP)
       enddo
       nblk(2) = nblk(2) + 1
       ! CGR as in the sweep: udvl = udvst(NST), udvst(NST) = udvr (device), then compare with the host CGR on the same states
       do nfe = 1, s_nfe
          nf = Calc_Fl_map(nfe)
          call gpu_stab_exchange(device, nst, nfe, .true., hr(nfe))   ! (the host object is only written in the backward direction)
          call dl_state(device, 1, nfe, hl(nfe))
          call dl_state(device, 2, nfe, hr(nfe))
          do nvar = 1, 2
             call CGR(ph_h, nvar, Gh, hr(nfe), hl(nfe), solver)
             call gpu_stab_cgr(device, nfe, nf, nvar, Gd, ph_d, .false., .false.)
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
  Subroutine dev_decompose_p(device, side, np, U)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Character (len=1), intent(in) :: side
    Integer, intent(in) :: np
    Complex (Kind=Kind(0.d0)), intent(inout) :: U(s_N,s_N)
    Integer :: n, sgn, info
    Complex (Kind=Kind(0.d0)) :: ph1

    n = s_N
    call la_zqrpp(n, np, U, n, st_ipvt, st_tau, device%st_work, s_lw, info)
    if (info /= 0) call lapack_fail('decompose (projector): la_zqrpp (-101: NaN or Inf in the matrix to decompose)', info)
    call fault_perm()
    call k_diagabs(np, U, n, st_Dl)
    call k_divrows(np, U, n, st_Dl)                       ! R(i,j) /= |R(i,i)| (QDRP_decompose)
    ph1 = z1
    call Pivot_phase(ph1, st_ipvt, np)
    sgn = nint(real(ph1))
    call k_phase(np, U, n, sgn, .not. (side == 'R' .or. side == 'r'), st_c, st_tau)
    call k_ident(n, sC, n)
    call la_zunmqr('L', 'N', n, np, np, U, n, st_tau, sC, n, device%st_work, s_lw, info)   ! Q (first np columns)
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
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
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
  Subroutine gpu_stab_export_r(device, udvr)
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Class (UDV_State), Dimension(:), intent(inout) :: udvr
    Integer :: nfe
    call gpu_stab_require(device)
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
  Subroutine gpu_stab_selftest_proj(device, solver, nsigma)
    Use Fields_mod, only: Fields
    Implicit none
    Type(Device_workspace), intent(inout) :: device
    Type(CGR_workspace), intent(inout) :: solver
    Type(Fields), intent(in) :: nsigma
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
       call gpu_stab_reset_l(device, nfe); call gpu_stab_reset_r(device, nfe)
       call gpu_stab_reset_st(device, s_nstm, nfe)
    enddo
    do nst = s_nstm-1, 1, -1
       NT1 = s_nt(nst+1); NT = s_nt(nst)
       call WRAPUL(nsigma, NT1, NT, hl)
       call gpu_stab_wrapul(device, NT1, NT)
       do nfe = 1, s_nfe
          hst(nst,nfe) = hl(nfe)
          call gpu_stab_store_l(device, nst, nfe)
       enddo
    enddo
    mg = 0.d0; mph = 0.d0; nblk = 0
    do nst = 1, s_nstm
       NT1 = s_nt(nst-1); NT = s_nt(nst)
       call WRAPUR(nsigma, NT1, NT, hr)
       call gpu_stab_wrapur(device, NT1, NT)
       do nfe = 1, s_nfe
          nf = Calc_Fl_map(nfe)
          call gpu_stab_exchange(device, nst, nfe, .true., hr(nfe))   ! device: udvl = udvst(nst) (host object not written)
          call CGRP(ph_h, Gh, hr(nfe), hst(nst,nfe), solver)
          call gpu_stab_cgr(device, nfe, nf, 1, Gd, ph_d, .false., .false.)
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
