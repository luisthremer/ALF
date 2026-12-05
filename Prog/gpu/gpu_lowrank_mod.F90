!  Copyright (C) 2016 - 2026 The ALF project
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
!> GPU version of the delayed and submatrix local updates (merged into the production GPU path; it began as the test branch
!> gpu-port-delayed-submatrix).
!> The algebra is that of Prog/montecarlo/update/local/lowrank_update_mod.F90 (docs/algorithm-notes.md sections 3, 4, 12) restricted to what the
!> GPU path supports (gpu_supported) on the fast paths: rank-1 vertices (N_non_zero <= 1), diagonal operators.  Selected by the parameters
!> Sequential_scheme = "delayed" | "submatrix" and N_delay, the same keys as on the CPU.
!>
!> Delayed (per flavour nf), G = G0 - X Y^T with X, Y (Ndim x N_delay) device-resident, G0 = G_d:
!>   proposal : G(p,p) = G0(p,p) - X(p,:) Y(p,:)^T          one single-thread region, 2 reals D->H (replaces the 1-element copy)
!>   accept   : c = G0(:,p) - X Y(p,:)^T, r = G0(p,:) - X(p,:) Y^T, X(:,j+1) = (Delta/d) c, Y(:,j+1) = e_p - r: ONE kernel
!>              launch per flavour (the rank-1 update needs 2 launches and touches the whole N x N matrix; here O(N j))
!>   wrap     : G0 <- L G0 R as before, X(r,:) *= za, Y(r,:) *= zb (rows of the wrapped site), one kernel
!>   flush    : G0 <- G0 - X Y^T, one ZGEMM (la_gemm), when j = N_delay, before an N > 1 vertex, and at the end of
!>              WRAPGRUP / WRAPGRDO (the hopping wraps, stabilization, measurements all read a flushed G_d)
!> Submatrix, M-form with the pending sites S (distinct, k <= N_delay), M (k x k) kept on the HOST:
!>   G = G0 - G0(:,S) M (E_S^T - G0(S,:))
!>   proposal : gather G0(p,p), G0(S,p), G0(p,S) (2k+1 complex, one region, one D->H), host O(k^2) -> G(p,p)
!>   accept   : host only: M <- M + (Delta/d) a b^T (padding S with p if needed); NO device work at all
!>   wrap     : G0 as before (one kernel); host M(m,:) *= za, M(:,m) *= zb for a wrapped site in S
!>   flush    : Qt = E_S - G0(S,:)^T (gather), Y = Qt M^T (ZGEMM), G0 <- G0 - G0(:,S) Y^T (ZGEMM), as the delayed flush
!> Delayed, general vertices (P2.6.1: non-diagonal / type-4 operators, rank r = N_non_zero <= N_delay; gpu_lr_gen_*):
!>   wrap     : G0 by the dense-block kernels (Op_Wrapup/Op_Wrapdo N_Type 1 and 2), X(P,:) <- WL X(P,:), Y(P,:) <- WR^T Y(P,:)
!>   proposal : block G(P,P) = G0(P,P) - X(P,:) Y(P,:)^T (one kernel, r*r D->H); ratio and W (r x r) on the host (gpu_update_mod)
!>   accept   : C = G(:,P), R = E_P^T - G(P,:): X(:,j+a) = (C W)(:,a), Y(:,j+a) = R(a,:)^T, a = 1..r: one kernel (flush first if
!>              j + r > N_delay).  Submatrix keeps flushing before such vertices (the CPU flushes non-diagonal blocks at once, K_ND = 1).
!> Neither scheme changes the random-number order: the same ratio code, the same draws.  The CPU schemes are the reference:
!> with the same compiler and seeds the trajectory is the CPU one until round-off first changes a decision, and the observables
!> are compared with the same-compiler CPU run (docs/gpu/DELAYED_SUBMATRIX.md: per-bin agreement to ~1e-13, identical
!> acceptance; docs/gpu/CONSOLIDATION.md for the later backends).  Later additions in this file: the fast path (all flavours
!> in one launch, gpu_lr_step_*), block mode and, with oneMKL, the asynchronous block path (sycl_asyncblk, see below).
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_lowrank_mod

  Use iso_fortran_env, only: output_unit, error_unit, int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Files_mod, only: str_to_upper
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Op_V, nsigma
  Use accel_config_mod, only: Accel_get_str, Accel_declare_flag, Accel_declare_number, Accel_get_int, Accel_get_log, ACCEL_STABLE
  Use debug_config_mod, only: Debug_is
  Use lowrank_update_mod, only: Lowrank_current_N_delay, Lowrank_device_auto_std
  Use linalg_mod, only: la_zgemm
  Use gpu_uprof_mod, only: up_tic, up_toc, UP_SB_BEGIN, UP_SB_END, UP_SB_FLUSH
#if defined(ALF_LA_HIP)
  Use alf_hipk_mod, only: hk_enabled, hk_blk_gather, hk_blk_scale, hk_sub_flush_gather, hk_dly_gpp, hk_dly_wrap
#endif
  Use gpu_state_mod, only: g_d, info_line, nsigma_d, scr_c, upd_cnt, v_exp, v_meta, v_type, v_nmax, v_nd
  Use gpu_wrap_mod, only: gpu_Vop_wrap, k_nd_rows
#if defined(ALF_LA_ONEMKL)
  Use iso_c_binding, only: c_ptr, c_int, c_int64_t, c_intptr_t, c_double, c_loc, c_f_pointer, c_associated, c_null_ptr
  Use linalg_onemkl_mod, only: om_get_queue
#endif

  Implicit none

  Private
  Public :: gpu_lr_mode, gpu_lr_init, gpu_lr_finalize, gpu_lr_site_ok, gpu_lr_pending, gpu_lr_flush_all, gpu_lr_flush
  Public :: gpu_lr_wrap, gpu_lr_gpp, gpu_lr_accept
  Public :: gpu_lr_blockmode, gpu_lr_blk_enter, gpu_lr_blk_leave
  Public :: gpu_lr_fast, gpu_lr_step_up, gpu_lr_step_down, gpu_lr_defer, gpu_lr_commit, gpu_lr_sync
  Public :: gpu_lr_gen_ok, gpu_lr_gen_wrap, gpu_lr_gen_block, gpu_lr_gen_accept, Gpu_lr_declare_settings

  Integer, parameter :: LR_STD = 0, LR_DELAYED = 1, LR_SUBMATRIX = 2
  Complex (Kind=Kind(0.d0)), parameter :: czero_c = (0.d0,0.d0)

  Logical, Save :: inited = .false.
  Integer, Save :: mode = LR_STD, nd = 0, ndim_ = 0, nfl_ = 0
  Integer, Save :: n_flush(3) = 0       ! flushes: capacity, forced (N>1 vertex or slice end), total
  Integer(int64), Save :: n_acc = 0, n_prop = 0

  ! per flavour (index nf of G_d)
  Integer, Allocatable, Save :: jc(:)                          ! pending columns (delayed) / pending sites k (submatrix)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: X_d(:,:,:), Y_d(:,:,:)       ! (Ndim, nd, N_FL) device
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: gbuf(:)      ! (2*nd+1) gather buffer, device + host
  Real    (Kind=Kind(0.d0)), Allocatable, Save :: res2(:)      ! (2) single-thread result
  Integer, Allocatable, Save :: S_h(:,:), slot_h(:,:)          ! (nd, N_FL), (Ndim, N_FL) host
  Integer, Allocatable, Save :: S_d(:)                          ! (nd) device copy of S of one flavour
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: M_h(:,:,:)   ! (nd, nd, N_FL) host
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: M_d(:,:)     ! (nd, nd) device copy of M of one flavour (flush)
  ! ---- fast path (all flavours in one launch, no host->device transfer per accept) ----
  Logical, Save :: fast = .false., stepped = .false.
  Integer, Save :: gs = 0                                      ! gbuf stride per flavour (2 nd + 1)
  Integer, Allocatable, Save :: slot_d(:,:)                    ! (Ndim, N_FL) device: site -> position in S (kept by the kernels)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: M_pk(:)      ! (nd*nd) device/host packed M of one flavour (flush)
  ! deferred work, applied by the next launch (arguments of the kernel, not transfers)
  Logical, Save :: dfr_wrap = .false.
  Integer, Save :: dfr_n = 0, dfr_t = 0, dfr_rw(2) = 0, dfr_pp(2) = 0, dfr_pk(2) = 0
  Real (Kind=Kind(0.d0)), Save :: dfr_vr = 0.d0, dfr_vi = 0.d0
  Complex (Kind=Kind(0.d0)), Save :: dfr_za(2), dfr_zb(2)
  Integer, Save :: dfr_pn(2) = 0                                ! gather site of the step per flavour
  Integer, Save :: acc_p(2) = 0, acc_flag(2) = 0                ! delayed: accepts collected for gpu_lr_commit
  Complex (Kind=Kind(0.d0)), Save :: acc_z(2)
  Integer(int64), Save :: n_fused = 0, n_blocks = 0
  ! block mode (submatrix): host copy of the principal block G0(B,B) per flavour
  Logical, Save :: blk_open = .false.
  Integer, Save :: blk_v1 = 0, blk_dv = 1, blk_b = 0, blk_cnt = 0, blk_a = 0
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: Gb(:,:,:), zab_h(:,:,:), gbd(:,:,:), cbuf(:,:)
  Integer, Allocatable, Save :: bidx(:,:), bs_h(:,:), bsd(:,:), bS_d(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: W_h(:,:), grow_h(:,:)   ! cached proposal data (nd, N_FL) host, per flavour
  Integer, Allocatable, Save :: prop_p(:), prop_k(:)          ! site and pending count of the cached proposal, per flavour
#if defined(ALF_LA_ONEMKL)
  ! Asynchronous block path (setting sycl_asyncblk, read once in ab_setup): the device sequence of a block as SYCL kernels +
  ! oneMKL GEMM on the interop queue (libalfsb, Libraries/Modules/alf_la_sycl_blk.cpp), no wait except the D2H of the block gather
  Logical, Save :: ab_on = .false., ab_pending = .false.
  ! defaults of the settings sycl_asyncblk (0|1), sycl_blkfuse (0..5), sycl_blkpf (0|1)
  ! on by default since feature gpu-intel-speed (owner decision Q4b, after the Max 1550 check; docs/ai/phase2/intel/RESULTS.md)
  Logical, Parameter :: AB_ASYNC_DEFAULT = .true., AB_PF_DEFAULT = .true.
  Integer, Parameter :: AB_FUSE_DEFAULT = 5
  Type (c_ptr), Save :: ab_pG, ab_pX, ab_pS, ab_pBs, ab_pBS2, ab_pCb, ab_pSl, ab_pNs, ab_pGb, ab_ph
  Complex (Kind=Kind(0.d0)), Pointer, Save :: gbh(:,:,:) => null()      ! host-USM landing buffer of the block gather
  ! Fused block steps (setting sycl_blkfuse = 1..5, needs sycl_asyncblk; 0 = the path above, unchanged): fewer host submissions
  ! per block (docs/gpu/platforms/INTEL_BATCHED.md section 6).  1: the three uploads of the block end packed into one copy from pinned
  ! memory + scale and nsigma copy in one kernel + the block gather written straight into host memory; 2: + flush gathers and first
  ! flush GEMM of both flavours in one own kernel; 3: + the two second flush GEMMs as one oneMKL gemm_batch; 4: + the second flush
  ! GEMMs as one own rank-k kernel; 5: level 2 with the flush gathers before the scale kernel (scale factors applied on the fly, scale kernel off the critical path).  Level 1 is bitwise equal to the unfused path, levels 2-4 equal up to rounding (own products).
  ! sycl_blkpf (with sycl_blkfuse >= 2): the principal block of the NEXT block is computed by a small kernel right after the flush gathers (from the
  ! factors of the flush that is still queued) and written to host memory, so that the host waits only for that kernel and does the Metropolis
  ! steps of the next block while the two flush GEMMs run.  Rounding-level differences (own sums), consistent G for the Monte Carlo up to 1e-16.
  Logical, Save :: ab_pf = .false., pf_valid = .false.
  Integer, Save :: pf_v1 = 0, pf_dv = 0, pf_b = 0, blk_nlast = 0
  Integer(int64), Save :: n_pfhit = 0, n_pfmiss = 0
  Integer, Pointer, Save :: bsnp(:,:) => null(), invp(:,:) => null()
  Integer, Save :: ab_fuse = 0, ab_npk = 0
  Type (c_ptr), Save :: ab_pPk, ab_hpk, ab_hbs, ab_pBsB, ab_pBsCur, pf_pbs   ! two device buffers of the block sites: the prefetch writes the other one
  Integer, Allocatable, Save :: bsd2(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: pk_d(:)           ! device packed block-end data: cbuf(ldc,2), nsigma(nd), bS(nd,2) as integers
  Complex (Kind=Kind(0.d0)), Pointer, Save :: cbp(:,:) => null(), nsp(:) => null()   ! host-USM views of the packed upload
  Integer, Pointer, Save :: bsp(:,:) => null(), hbsp(:,:) => null()
  Interface
    Subroutine alfsb_set_count(on) Bind(C, name='alfsb_set_count')
      Import :: c_int
      Integer (c_int), Value :: on
    End Subroutine
    Integer (c_int) Function alfsb_init(q) Bind(C, name='alfsb_init')
      Import :: c_ptr, c_int
      Type (c_ptr), Value :: q
    End Function
    Type (c_ptr) Function alfsb_alloc_host(nbytes) Bind(C, name='alfsb_alloc_host')
      Import :: c_ptr, c_int64_t
      Integer (c_int64_t), Value :: nbytes
    End Function
    Integer (c_int) Function alfsb_wait() Bind(C, name='alfsb_wait')
      Import :: c_int
    End Function
    Integer (c_int) Function alfsb_copy(dst, src, nbytes) Bind(C, name='alfsb_copy')
      Import :: c_ptr, c_int, c_int64_t
      Type (c_ptr), Value :: dst, src
      Integer (c_int64_t), Value :: nbytes
    End Function
    Integer (c_int) Function alfsb_gather(nfl, nfa, nfb, ld, b, nd, gbk, bsk, Gk) Bind(C, name='alfsb_gather')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd
      Type (c_ptr), Value :: gbk, bsk, Gk
    End Function
    Integer (c_int) Function alfsb_scale(nfl, nfa, nfb, ld, b, nd, ldc, Gk, bsk, cbk) Bind(C, name='alfsb_scale')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd, ldc
      Type (c_ptr), Value :: Gk, bsk, cbk
    End Function
    Integer (c_int) Function alfsb_fgather(G, ld, nrow, S, k, nf, C, Qt, slot) Bind(C, name='alfsb_fgather')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: ld, nrow, k, nf
      Type (c_ptr), Value :: G, S, C, Qt, slot
    End Function
    Integer (c_int) Function alfsb_gemm(ta, tb, m, n, k, ar, ai, A, lda, B, ldb, br, bi, C, ldc) Bind(C, name='alfsb_gemm')
      Import :: c_ptr, c_int, c_double
      Integer (c_int), Value :: ta, tb, m, n, k, lda, ldb, ldc
      Real (c_double), Value :: ar, ai, br, bi
      Type (c_ptr), Value :: A, B, C
    End Function
    Integer (c_int) Function alfsb_scale_ns(nfl, nfa, nfb, ld, b, nd, ldc, Gk, bsk, cbk, nsn, nsrc, ndst) Bind(C, name='alfsb_scale_ns')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd, ldc, nsn
      Type (c_ptr), Value :: Gk, bsk, cbk, nsrc, ndst
    End Function
    Integer (c_int) Function alfsb_flush12(nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc, G, sG, X, sX, bS, cbk, S2, sS2, slot) &
         & Bind(C, name='alfsb_flush12')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: G, X, bS, cbk, S2, slot
    End Function
    Integer (c_int) Function alfsb_rank2(nfl, nf1, nf2, kk1, kk2, ld, G, sG, X, sX, S2, sS2) Bind(C, name='alfsb_rank2')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, ld
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: G, X, S2
    End Function
    Integer (c_int) Function alfsb_gather2(nfl, nf1, nf2, kk1, kk2, ld, b, nd, gbk, bsd, bsn, G, sG, X, sX, S2, sS2) &
         & Bind(C, name='alfsb_gather2')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, ld, b, nd
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: gbk, bsd, bsn, G, X, S2
    End Function
    Integer (c_int) Function alfsb_scale_ns2(nfl, nfa, nfb, ld, b, nd, ldc, Gk, bsk, cbk, nsn, nsrc, ndst, inv) Bind(C, name='alfsb_scale_ns2')
      Import :: c_ptr, c_int
      Integer (c_int), Value :: nfl, nfa, nfb, ld, b, nd, ldc, nsn
      Type (c_ptr), Value :: Gk, bsk, cbk, nsrc, ndst, inv
    End Function
    Integer (c_int) Function alfsb_flush12r(nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc, G, sG, X, sX, bS, cbk, S2, sS2, slot, inv) &
         & Bind(C, name='alfsb_flush12r')
      Import :: c_ptr, c_int, c_int64_t
      Integer (c_int), Value :: nfl, nf1, nf2, kk1, kk2, kmax, ld, nrow, nd, ldc
      Integer (c_int64_t), Value :: sG, sX, sS2
      Type (c_ptr), Value :: G, X, bS, cbk, S2, slot, inv
    End Function
    Integer (c_int) Function alfsb_wait_mark() Bind(C, name='alfsb_wait_mark')
      Import :: c_int
    End Function
    ! batched GEMM of the two second flush GEMMs (sycl_blkfuse = 3): walker/flavour w at base + w*stride
    Integer (c_int) Function alfsb_gemm_w(mode, W, ta, tb, m, n, k, ar, ai, A, lda, sA, B, ldb, sB, br, bi, C, ldc, sC) &
         & Bind(C, name='alfsb_gemm_w')
      Import :: c_ptr, c_int, c_int64_t, c_double
      Integer (c_int), Value :: mode, W, ta, tb, m, n, k, lda, ldb, ldc
      Integer (c_int64_t), Value :: sA, sB, sC
      Real (c_double), Value :: ar, ai, br, bi
      Type (c_ptr), Value :: A, B, C
    End Function
  End Interface
#endif
  ! P2.6.1 general vertices (delayed): sites, block and W of one flavour, device + host
  Integer, Save :: gp_d(V_NMAX) = 0
  Complex (Kind=Kind(0.d0)), Save :: gb_d(V_NMAX*V_NMAX), gw_d(V_NMAX*V_NMAX), gt_d(V_NMAX*V_NMAX)
  Logical, Save :: gen_mapped = .false.

Contains

!--------------------------------------------------------------------
!> Declares the settings of the SYCL block path of the submatrix update (oneMKL backend; none with another backend):
!> sycl_asyncblk (asynchronous path), sycl_blkfuse (fusion level 0..5), sycl_blkpf (prefetch of the next block).
!--------------------------------------------------------------------
  Subroutine Gpu_lr_declare_settings()
    Implicit none
#if defined(ALF_LA_ONEMKL)
    Call Accel_declare_flag('sycl_asyncblk', AB_ASYNC_DEFAULT, ACCEL_STABLE)
    Call Accel_declare_number('sycl_blkfuse', AB_FUSE_DEFAULT, 0, 5, ACCEL_STABLE)
    Call Accel_declare_flag('sycl_blkpf', AB_PF_DEFAULT, ACCEL_STABLE)
#endif
  End Subroutine Gpu_lr_declare_settings

!--------------------------------------------------------------------
  Integer function gpu_lr_mode()
    Implicit none
    if (.not. inited) call gpu_lr_init()
    gpu_lr_mode = mode
  end function gpu_lr_mode

!--------------------------------------------------------------------
  Subroutine gpu_lr_init()
    Implicit none
    Character (len=:), Allocatable :: name
    Character (len=200) :: line
    Integer :: nreq
    if (inited) return
    inited = .true.
    name = str_to_upper(trim(adjustl(Accel_get_str('Sequential_scheme'))))
    select case (name)
    case ('STANDARD')
       mode = LR_STD; return
    case ('DELAYED')
       mode = LR_DELAYED
    case ('SUBMATRIX')
       mode = LR_SUBMATRIX
    case ('AUTO')
       ! P2.6.2: resolved by Lowrank_init(..., on_device = .true.) in Setup_gpu: standard (non-diagonal vertices) or submatrix
       if (Lowrank_device_auto_std()) then
          mode = LR_STD; return
       endif
       mode = LR_SUBMATRIX
    case default
       write(error_unit,*) 'gpu_lr_init: unknown Sequential_scheme "', trim(Accel_get_str('Sequential_scheme')), '"'
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    end select
    ndim_ = Ndim; nfl_ = N_FL
    ! the same N_delay as the CPU scheme (lowrank_update_mod: fixed, automatic or tuned value), so both paths agree
    nreq = Lowrank_current_N_delay()
    nd = nreq
    nd = max(1, min(nd, Ndim))
    allocate( jc(N_FL), S_h(nd,N_FL), slot_h(Ndim,N_FL), M_h(nd,nd,N_FL), W_h(nd,N_FL), grow_h(nd,N_FL), prop_p(N_FL), prop_k(N_FL) )
    prop_p = 0; prop_k = -1
    jc = 0; S_h = 0; slot_h = 0; M_h = cmplx(0.d0,0.d0,kind(0.d0))
    gs = 2*nd + 1
    allocate( gbuf(N_FL*gs), res2(2), S_d(nd), M_d(nd,nd), slot_d(Ndim,N_FL), M_pk(nd*nd) )
    slot_d = 0; M_pk = cmplx(0.d0,0.d0,kind(0.d0))
    gbuf = cmplx(0.d0,0.d0,kind(0.d0)); res2 = 0.d0; S_d = 0; M_d = cmplx(0.d0,0.d0,kind(0.d0))
    if (mode == LR_DELAYED) then
       allocate( X_d(Ndim,nd,N_FL), Y_d(Ndim,nd,N_FL) )
       X_d = cmplx(0.d0,0.d0,kind(0.d0)); Y_d = X_d
       !$omp target enter data map(alloc: X_d, Y_d)
    else
       allocate( X_d(Ndim,nd,N_FL), Y_d(1,1,1) )     ! X_d holds G0(:,S) in the flush
       X_d = cmplx(0.d0,0.d0,kind(0.d0)); Y_d = X_d(1,1,1)
       !$omp target enter data map(alloc: X_d)
    endif
    !$omp target enter data map(alloc: gbuf, res2, S_d, M_d, M_pk)
    !$omp target enter data map(to: slot_d)
    call fast_check()
    if (mode == LR_DELAYED) then
       write(line,'(A,I0,A,I0,A)') 'GPU delayed update: N_delay = ', nd, ', Ndim = ', Ndim, &
            & ', G = G0 - X Y^T on the device, one ZGEMM per flush'
    else
       write(line,'(A,I0,A,I0,A)') 'GPU submatrix update: N_delay = ', nd, ', Ndim = ', Ndim, &
            & ', M on the host, G0 untouched between flushes'
    endif
    call info_line(trim(line))
  end subroutine gpu_lr_init

!--------------------------------------------------------------------
  Subroutine gpu_lr_finalize()
    Implicit none
    Character (len=200) :: line
    if (.not. inited) return
#if defined(ALF_LA_ONEMKL)
    call ab_drain()
#endif
#if defined(ALF_LA_ONEMKL)
    if (ab_pf) then
       write(line,'(A,I0,A,I0)') 'GPU block prefetch (sycl_blkpf): hits ', n_pfhit, ', misses ', n_pfmiss
       call info_line(trim(line))
    endif
#endif
    if (mode /= LR_STD) then
       write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') 'GPU low-rank update counts: proposals ', n_prop, ', accepted ', n_acc, &
            & ', fused steps ', n_fused, ', blocks ', n_blocks, ', flushes ', n_flush(3), ' (capacity ', n_flush(1), ', forced ', n_flush(2)
       call info_line(trim(line)//')')
       !$omp target exit data map(delete: gbuf, res2, S_d, M_d, M_pk, slot_d)
       !$omp target exit data map(delete: X_d)
       if (mode == LR_DELAYED) then
          !$omp target exit data map(delete: Y_d)
       endif
       if (allocated(Gb)) then
          !$omp target exit data map(delete: bsd, bS_d, gbd, cbuf)
          deallocate( Gb, bidx, bs_h, zab_h, bsd, bS_d, gbd, cbuf )
       endif
       deallocate( jc, S_h, slot_h, M_h, W_h, grow_h, prop_p, prop_k, gbuf, res2, S_d, M_d, X_d, Y_d, slot_d, M_pk )
       if (gen_mapped) then
          !$omp target exit data map(delete: gp_d, gb_d, gw_d, gt_d)
          gen_mapped = .false.
       endif
    endif
    inited = .false.; mode = LR_STD
  end subroutine gpu_lr_finalize

!> .true. iff vertex n can use the low-rank path: every computed flavour has a single-site table operator (type 1, 2; the
!> rank-1 kernels read V_exp)
  Logical function gpu_lr_site_ok(n)
    Implicit none
    Integer, intent(in) :: n
    Integer :: nf_eff, nf
    gpu_lr_site_ok = .true.
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (V_meta(1,n,nf) /= 1 .or. v_nd(n,nf) /= 0) then
          gpu_lr_site_ok = .false.; return
       endif
    enddo
  end function gpu_lr_site_ok

!> P2.6.1: .true. iff vertex n uses the delayed general-vertex path: delayed scheme, and in every computed flavour a non-table
!> operator (non-diagonal or type 4) whose rank fits into N_delay
  Logical function gpu_lr_gen_ok(n)
    Implicit none
    Integer, intent(in) :: n
    Integer :: nf_eff, nf
    gpu_lr_gen_ok = .false.
    if (.not. inited) call gpu_lr_init()
    if (mode /= LR_DELAYED) return
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (v_nd(n,nf) == 0 .or. V_meta(5,n,nf) > nd) return
    enddo
    gpu_lr_gen_ok = .true.
  end function gpu_lr_gen_ok

!> P2.6.1: Op_Wrapup (dir = +1) / Op_Wrapdo (dir = -1), N_Type ntype, of a general vertex on G = G0 - X Y^T of flavour nf:
!> G0 by gpu_Vop_wrap; X(P,:) by the row matrix WL, Y(P,:) by WR^T (WR = the column matrix), the modes of nd_wrap (gpu_wrap_mod).
  Subroutine gpu_lr_gen_wrap(nf, n, t, dir, ntype)
    Implicit none
    Integer, intent(in) :: nf, n, t, dir, ntype
    Integer :: mr, sr, mc, sc
    call gpu_Vop_wrap(G_d(1,1,nf), Ndim, n, nf, t, dir, ntype)
    upd_cnt(3) = upd_cnt(3) + 2
    if (jc(nf) == 0) return
    if (ntype == 2 .and. V_meta(6,n,nf) == 1) return
    if (ntype == 1) then
       if (dir > 0) then
          mr = 5; sr = 1; mc = 4; sc = -1
       else
          mr = 4; sr = -1; mc = 5; sc = 1
       endif
    else
       if (dir > 0) then
          mr = 6; mc = 7
       else
          mr = 7; mc = 6
       endif
       sr = 1; sc = 1
    endif
    call k_nd_rows(X_d(1,1,nf), Ndim, jc(nf), nf, t, n, n, mr, sr, 0)
    call k_nd_rows(Y_d(1,1,nf), Ndim, jc(nf), nf, t, n, n, mc, sc, 1)
    upd_cnt(3) = upd_cnt(3) + 2
  end subroutine gpu_lr_gen_wrap

  Subroutine gen_map()
    Implicit none
    if (gen_mapped) return
    !$omp target enter data map(to: gp_d, gb_d, gw_d, gt_d)
    gen_mapped = .true.
  end subroutine gen_map

!> P2.6.1: gb(a,b) = G(P(a),P(b)) of G = G0 - X Y^T, a, b = 1..r: one kernel, one D->H of r*r elements
  Subroutine gpu_lr_gen_block(nf, n, r, gb)
    Implicit none
    Integer, intent(in) :: nf, n, r
    Complex (Kind=Kind(0.d0)), intent(out) :: gb(r,r)
    call gen_map()
    gp_d(1:r) = Op_V(n,nf)%P(1:r)
    !$omp target update to(gp_d(1:r))
    call k_gen_block(G_d(1,1,nf), X_d(1,1,nf), Y_d(1,1,nf), Ndim, nd, jc(nf), r, gp_d, gb_d)
    !$omp target update from(gb_d(1:r*r))
    gb = reshape(gb_d(1:r*r), (/r, r/))
    upd_cnt(5) = upd_cnt(5) + 1
    n_prop = n_prop + 1
  end subroutine gpu_lr_gen_block

  Subroutine k_gen_block(G, X, Y, ld, ndl, jcnt, r, P, buf)
    Implicit none
    Integer, intent(in) :: ld, ndl, jcnt, r
    Integer, intent(in) :: P(V_NMAX)
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,ld), X(ld,ndl), Y(ld,ndl)
    Complex (Kind=Kind(0.d0)), intent(inout) :: buf(V_NMAX*V_NMAX)
    Integer :: a, b, k
    Complex (Kind=Kind(0.d0)) :: z
    !$omp target teams distribute parallel do collapse(2) private(k, z)
    do b = 1, r
       do a = 1, r
          z = G(P(a), P(b))
          do k = 1, jcnt
             z = z - X(P(a),k) * Y(P(b),k)
          enddo
          buf(a + (b-1)*r) = z
       enddo
    enddo
  end subroutine k_gen_block

!> P2.6.1: accept of a general vertex of rank r with the host factors xm, tm (r x r, column-major: X and Tri of rk_xtri,
!> Upgrade2's grouping, G11): r new columns of X and Y
  Subroutine gpu_lr_gen_accept(nf, n, r, xm, tm)
    Implicit none
    Integer, intent(in) :: nf, n, r
    Complex (Kind=Kind(0.d0)), intent(in) :: xm(r*r), tm(r*r)
    call gen_map()
    if (jc(nf) + r > nd) call gpu_lr_flush(nf, 1)
    gp_d(1:r) = Op_V(n,nf)%P(1:r)
    gw_d(1:r*r) = xm(1:r*r)
    gt_d(1:r*r) = tm(1:r*r)
    !$omp target update to(gp_d(1:r), gw_d(1:r*r), gt_d(1:r*r))
    call k_gen_accept(G_d(1,1,nf), X_d(1,1,nf), Y_d(1,1,nf), Ndim, nd, jc(nf), r, gp_d, gw_d, gt_d)
    jc(nf) = jc(nf) + r
    n_acc = n_acc + 1
    upd_cnt(4) = upd_cnt(4) + 1
    if (jc(nf) >= nd) call gpu_lr_flush(nf, 1)
  end subroutine gpu_lr_gen_accept

!> c(b) = G(i,P(b)), rr(a) = G(P(a),i) of G = G0 - X Y^T (before the new columns); X(i,j+a) = sum_b c(b) W(b,a),
!> V(i,b) = delta(i,P(b)) - rr(b);  X(i,j+a) = sum_b c(b) Xm(b,a),  Y(i,j+a) = sum_b V(i,b) Tri(b,a)
!> (Upgrade2's grouping G' = G - (G(:,P) Xm) (V Tri)^T, not the Woodbury product c W V^T: G11).  Thread = row i.
  Subroutine k_gen_accept(G, X, Y, ld, ndl, jcnt, r, P, Xm, Tri)
    Implicit none
    Integer, intent(in) :: ld, ndl, jcnt, r
    Integer, intent(in) :: P(V_NMAX)
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,ld), Xm(V_NMAX*V_NMAX), Tri(V_NMAX*V_NMAX)
    Complex (Kind=Kind(0.d0)), intent(inout) :: X(ld,ndl), Y(ld,ndl)
    Integer :: i, a, b, k
    Complex (Kind=Kind(0.d0)) :: c(V_NMAX), rr(V_NMAX), z, zy
    !$omp target teams distribute parallel do private(a, b, k, c, rr, z, zy)
    do i = 1, ld
       do b = 1, r
          c(b)  = G(i, P(b))
          rr(b) = G(P(b), i)
          do k = 1, jcnt
             c(b)  = c(b)  - X(i,k) * Y(P(b),k)
             rr(b) = rr(b) - X(P(b),k) * Y(i,k)
          enddo
       enddo
       do b = 1, r
          rr(b) = - rr(b)
          if (i == P(b)) rr(b) = rr(b) + 1.d0
       enddo
       do a = 1, r
          z = c(1) * Xm(1 + (a-1)*r)
          zy = rr(1) * Tri(1 + (a-1)*r)
          do b = 2, r
             z = z + c(b) * Xm(b + (a-1)*r)
             zy = zy + rr(b) * Tri(b + (a-1)*r)
          enddo
          X(i, jcnt+a) = z
          Y(i, jcnt+a) = zy
       enddo
    enddo
  end subroutine k_gen_accept

  Integer function gpu_lr_pending()
    Implicit none
    gpu_lr_pending = 0
    if (inited .and. mode /= LR_STD) gpu_lr_pending = maxval(jc)
  end function gpu_lr_pending

!====================================================================
!  Device kernels
!====================================================================
!> delayed wrap: G0 as k_site_wrap (row r, column r), plus X(r,1:jc) *= za, Y(r,1:jc) *= zb
  Subroutine k_dly_wrap(G, X, Y, ld, nd_, jcnt, n, t, dir, r, eo, nt)
    Implicit none
    Integer, intent(in) :: ld, nd_, jcnt, n, t, dir, r, eo, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,nd_), X(ld,jcnt), Y(ld,jcnt)
    Integer :: j, sp, nloop
    Complex (Kind=Kind(0.d0)) :: za, zb
#if defined(ALF_LA_HIP)
    ! GPU=amd: no implicit map of X(ld,jcnt), Y(ld,jcnt) (jcnt = 0 stops gfortran-14's libgomp; KNOWN_ISSUES R2)
    if (hk_enabled()) then
       call hk_dly_wrap(G, X, Y, ld, nd_, jcnt, n, t, dir, r, eo, nt, nsigma_d, size(nsigma_d,1), V_exp)
       return
    endif
#endif
    nloop = max(nd_, jcnt)
    !$omp target teams distribute parallel do private(sp, za, zb)
    do j = 1, nloop
       sp = nint(real(nsigma_d(n,t)))
       za = V_exp(eo + 1 + (dir*sp + nt))
       zb = V_exp(eo + 1 + (-dir*sp + nt))
       if (j <= nd_) then
          if (j == r) then
             G(r,r) = zb * ( za * G(r,r) )
          else
             G(r,j) = za * G(r,j)
             G(j,r) = zb * G(j,r)
          endif
       endif
       if (j <= jcnt) then
          X(r,j) = za * X(r,j)
          Y(r,j) = zb * Y(r,j)
       endif
    enddo
  end subroutine k_dly_wrap

!> res2 = G(p,p) - X(p,1:jcnt) . Y(p,1:jcnt)   (one thread, result to the host)
  Subroutine k_dly_gpp(G, X, Y, ld, jcnt, p, res)
    Implicit none
    Integer, intent(in) :: ld, jcnt, p
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,ld), X(ld,jcnt), Y(ld,jcnt)
    Real (Kind=Kind(0.d0)), intent(inout) :: res(2)
    Integer :: k
    Complex (Kind=Kind(0.d0)) :: s
#if defined(ALF_LA_HIP)
    ! GPU=amd: no implicit map of X(ld,jcnt), Y(ld,jcnt) (jcnt = 0 stops gfortran-14's libgomp; KNOWN_ISSUES R2)
    if (hk_enabled()) then
       call hk_dly_gpp(G, X, Y, ld, jcnt, p, res)
       return
    endif
#endif
    !$omp target private(s)
    s = G(p,p)
    do k = 1, jcnt
       s = s - X(p,k) * Y(p,k)
    enddo
    res(1) = real(s, kind(0.d0))
    res(2) = aimag(s)
    !$omp end target
  end subroutine k_dly_gpp

!> delayed accept: column j1 = jcnt+1 of X and Y.  c = G(:,p) - X Y(p,:)^T, r = G(p,:) - X(p,:) Y^T,
!> X(:,j1) = z c, Y(:,j1) = e_p - r.  z = (zr, zi) passed as two reals (nvfortran complex-scalar dummy issue, ticket 205).
  Subroutine k_dly_accept(G, X, Y, ld, nrow, jcnt, p, zr, zi)
    Implicit none
    Integer, intent(in) :: ld, nrow, jcnt, p
    Real (Kind=Kind(0.d0)), intent(in) :: zr, zi
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,nrow)
    Complex (Kind=Kind(0.d0)), intent(inout) :: X(ld,jcnt+1), Y(ld,jcnt+1)
    Integer :: i, k
    Complex (Kind=Kind(0.d0)) :: c, rr, z
    !$omp target teams distribute parallel do private(k, c, rr, z)
    do i = 1, nrow
       z = cmplx(zr, zi, kind(0.d0))
       c  = G(i,p)
       rr = G(p,i)
       do k = 1, jcnt
          c  = c  - X(i,k) * Y(p,k)
          rr = rr - X(p,k) * Y(i,k)
       enddo
       X(i,jcnt+1) = z * c
       Y(i,jcnt+1) = - rr
       if (i == p) Y(i,jcnt+1) = Y(i,jcnt+1) + 1.d0
    enddo
  end subroutine k_dly_accept

!> submatrix gather for a proposal at p: buf(1) = G(p,p), buf(1+m) = G(S(m),p), buf(1+nd+m) = G(p,S(m))
  Subroutine k_sub_gather(G, ld, S, k, nd_, p, buf)
    Implicit none
    Integer, intent(in) :: ld, k, nd_, p
    Integer, intent(in) :: S(nd_)
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,ld)
    Complex (Kind=Kind(0.d0)), intent(inout) :: buf(2*nd_+1)
    Integer :: m
#if defined(ALF_LA_ONEMKL)
    !$omp target teams distribute parallel do map(present,alloc: G, S, buf)
#else
    !$omp target teams distribute parallel do map(alloc: G, S, buf)
#endif
    do m = 0, k
       if (m == 0) then
          buf(1) = G(p,p)
       else
          buf(1+m)     = G(S(m),p)
          buf(1+nd_+m) = G(p,S(m))
       endif
    enddo
  end subroutine k_sub_gather

!> flush gathers: C(:,m) = G(:,S(m)),  Qt(:,m) = e_{S(m)} - G(S(m),:)^T;  slot_d of the flushed sites is cleared
  Subroutine k_sub_flush_gather(G, ld, nrow, S, k, nf, C, Qt, slot, nfg)
    Implicit none
    Integer, intent(in) :: ld, nrow, k, nf, nfg
    Integer, intent(in) :: S(k)
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,ld)
    Complex (Kind=Kind(0.d0)), intent(inout) :: C(ld,k), Qt(ld,k)
    Integer, intent(inout) :: slot(ld,nfg)
    Integer :: i, m
#if defined(ALF_LA_HIP)
    if (hk_enabled()) then
       call hk_sub_flush_gather(G, ld, nrow, S, k, nf, C, Qt, slot, ld)
       return
    endif
#endif
#if defined(ALF_LA_ONEMKL)
    !$omp target teams distribute parallel do collapse(2) map(present,alloc: G, S, C, Qt, slot)
#else
    !$omp target teams distribute parallel do collapse(2) map(alloc: G, S, C, Qt, slot)
#endif
    do m = 1, k
       do i = 1, nrow
          C(i,m)  = G(i,S(m))
          Qt(i,m) = - G(S(m),i)
          if (i == S(m)) then
             Qt(i,m) = Qt(i,m) + 1.d0
             slot(i,nf) = 0
          endif
       enddo
    enddo
  end subroutine k_sub_flush_gather

!====================================================================
!  Host orchestration
!====================================================================
  !> Flush the pending update of flavour nf into G_d(:,:,nf)
  Subroutine gpu_lr_flush(nf, reason)
    Implicit none
    Integer, intent(in) :: nf
    Integer, intent(in) :: reason          ! 1 capacity, 2 forced
    Integer :: k, m, b
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), cmone = (-1.d0,0.d0), czero = (0.d0,0.d0)
    if (.not. inited .or. mode == LR_STD) return
#if defined(ALF_LA_ONEMKL)
    call ab_drain()
#endif
    k = jc(nf)
    if (k == 0) return
    if (fast) call gpu_lr_sync()                    ! deferred wrap / field / slot work first: G0 must be current
    n_flush(reason) = n_flush(reason) + 1
    n_flush(3) = n_flush(3) + 1
    if (mode == LR_DELAYED) then
       call la_zgemm('N', 'T', Ndim, Ndim, k, cmone, X_d(1,1,nf), Ndim, Y_d(1,1,nf), Ndim, cone, G_d(1,1,nf), Ndim)
       upd_cnt(4) = upd_cnt(4) + 1
    else
       ! S, M (packed k x k) to the device, gather C = G0(:,S), Qt = E_S - G0(S,:)^T, Y = Qt M^T, G0 -= C Y^T
       S_d(1:k) = S_h(1:k,nf)
       !$omp target update to(S_d(1:k))
       do m = 1, k
          M_pk((m-1)*k+1:m*k) = M_h(1:k,m,nf)
       enddo
       !$omp target update to(M_pk(1:k*k))
       call k_sub_flush_gather(G_d(1,1,nf), Ndim, Ndim, S_d, k, nf, X_d(1,1,nf), scr_c(1,1,1), slot_d, size(slot_d,2))
       call la_zgemm('N', 'T', Ndim, k, k, cone, scr_c(1,1,1), Ndim, M_pk, k, czero, scr_c(1,1,2), Ndim)
       call la_zgemm('N', 'T', Ndim, Ndim, k, cmone, X_d(1,1,nf), Ndim, scr_c(1,1,2), Ndim, cone, G_d(1,1,nf), Ndim)
       upd_cnt(4) = upd_cnt(4) + 3
       do m = 1, k
          slot_h(S_h(m,nf),nf) = 0
          S_h(m,nf) = 0
       enddo
       M_h(1:k,1:k,nf) = czero
    endif
    jc(nf) = 0
  end subroutine gpu_lr_flush

  Subroutine gpu_lr_flush_all(reason)
    Implicit none
    Integer, intent(in) :: reason
    Integer :: nf_eff
    if (.not. inited .or. mode == LR_STD) return
    call up_tic(UP_SB_FLUSH)
#if defined(ALF_LA_ONEMKL)
    call ab_drain()
#endif
    if (fast) call gpu_lr_sync()
    do nf_eff = 1, N_FL_eff
       call gpu_lr_flush(Calc_Fl_map(nf_eff), reason)
    enddo
    call up_toc(UP_SB_FLUSH)
  end subroutine gpu_lr_flush_all

!--------------------------------------------------------------------
!> Wrap of single-site vertex n on flavour nf (Op_Wrapup, dir = +1 / Op_Wrapdo, dir = -1), pending state included.
  Subroutine gpu_lr_wrap(nf, n, t, dir)
    Implicit none
    Integer, intent(in) :: nf, n, t, dir
    Integer :: r, m, sp, eo, nt
    Complex (Kind=Kind(0.d0)) :: za, zb
    r  = Op_V(n,nf)%P(1)
    eo = V_meta(3,n,nf)
    nt = V_type(n)
    if (mode == LR_DELAYED .and. jc(nf) > 0) then
       call k_dly_wrap(G_d(1,1,nf), X_d(1,1,nf), Y_d(1,1,nf), Ndim, Ndim, jc(nf), n, t, dir, r, eo, nt)
       upd_cnt(3) = upd_cnt(3) + 1
       return
    endif
    call k_wrap_g0(G_d(1,1,nf), Ndim, n, t, dir, r, eo, nt)
    upd_cnt(3) = upd_cnt(3) + 1
    if (mode == LR_SUBMATRIX .and. jc(nf) > 0) then
       m = slot_h(r,nf)
       if (m /= 0) then
          ! host copy of the field (nsigma_d is kept in step with the device copy): same factors as the kernel
          sp = nint(real(nsigma_d(n,t)))
          za = V_exp(eo + 1 + (dir*sp + nt))
          zb = V_exp(eo + 1 + (-dir*sp + nt))
          M_h(m,1:jc(nf),nf) = za * M_h(m,1:jc(nf),nf)
          M_h(1:jc(nf),m,nf) = zb * M_h(1:jc(nf),m,nf)
       endif
    endif
  end subroutine gpu_lr_wrap

!> G0 wrap kernel, same as gpu_update_mod's k_site_wrap
  Subroutine k_wrap_g0(G, ld, n, t, dir, r, eo, nt)
    Implicit none
    Integer, intent(in) :: ld, n, t, dir, r, eo, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,ld)
    Integer :: j, sp
    Complex (Kind=Kind(0.d0)) :: za, zb
    !$omp target teams distribute parallel do private(sp, za, zb)
    do j = 1, ld
       sp = nint(real(nsigma_d(n,t)))
       za = V_exp(eo + 1 + (dir*sp + nt))
       zb = V_exp(eo + 1 + (-dir*sp + nt))
       if (j == r) then
          G(r,r) = zb * ( za * G(r,r) )
       else
          G(r,j) = za * G(r,j)
          G(j,r) = zb * G(j,r)
       endif
    enddo
  end subroutine k_wrap_g0

!--------------------------------------------------------------------
!> G(p,p) of the current (G0 + pending) Green function of flavour nf, for the ratio of a proposal at site p
  Subroutine gpu_lr_gpp(nf, nf_eff, p, gpp)
    Implicit none
    Integer, intent(in) :: nf, nf_eff, p
    Complex (Kind=Kind(0.d0)), intent(out) :: gpp
    Integer :: k, a, m, i, base
    Complex (Kind=Kind(0.d0)) :: s
    n_prop = n_prop + 1
    base = 0
    if (blk_open) then
       call blk_gpp(nf, nf_eff, p, gpp)
       return
    endif
    if (fast .and. stepped) then
       base = (nf_eff-1)*gs
       if (mode == LR_DELAYED) then
          gpp = gbuf(base+1)                 ! G(p,p) of G0 + pending, from the fused step kernel
          return
       endif
    else
       if (mode == LR_DELAYED) then
          call k_dly_gpp(G_d(1,1,nf), X_d(1,1,nf), Y_d(1,1,nf), Ndim, jc(nf), p, res2)
          !$omp target update from(res2)
          upd_cnt(5) = upd_cnt(5) + 1
          gpp = cmplx(res2(1), res2(2), kind(0.d0))
          return
       endif
       k = jc(nf)
       S_d(1:k) = S_h(1:k,nf)
       if (k > 0) then
          !$omp target update to(S_d(1:k))
       endif
       call k_sub_gather(G_d(1,1,nf), Ndim, S_d, k, nd, p, gbuf)
       upd_cnt(5) = upd_cnt(5) + 1
       !$omp target update from(gbuf(1:2*nd+1))
    endif
    ! submatrix: G(p,p) = G0(p,p) - G0(p,S) W,  W = M (J - G0(S,p))   (host, O(k^2))
    k = jc(nf)
    gpp = gbuf(base+1)
    prop_p(nf) = p; prop_k(nf) = k
    if (k == 0) return
    i = slot_h(p,nf)
    do a = 1, k
       s = czero_c
       do m = 1, k
          s = s - M_h(a,m,nf) * gbuf(base+1+m)
       enddo
       if (i /= 0) s = s + M_h(a,i,nf)
       W_h(a,nf) = s
       grow_h(a,nf) = gbuf(base+1+nd+a)
    enddo
    s = czero_c
    do a = 1, k
       s = s + grow_h(a,nf) * W_h(a,nf)
    enddo
    gpp = gpp - s
  end subroutine gpu_lr_gpp

!--------------------------------------------------------------------
!> Accept at site p in flavour nf with z = Delta/d.  Must follow gpu_lr_gpp for the same (nf, p).
  Subroutine gpu_lr_accept(nf, nf_eff, p, z)
    Implicit none
    Integer, intent(in) :: nf, nf_eff, p
    Complex (Kind=Kind(0.d0)), intent(in) :: z
    Integer :: j, k, a, b, i, kp
    Logical :: padded
    Complex (Kind=Kind(0.d0)) :: av(nd+1), bt(nd+1)
    if (nf_eff == 1) n_acc = n_acc + 1
    if (mode == LR_DELAYED) then
       if (fast) then
          acc_p(nf_eff) = p; acc_z(nf_eff) = z; acc_flag(nf_eff) = 1     ! launched together by gpu_lr_commit
          return
       endif
       if (jc(nf) + 1 > nd) call gpu_lr_flush(nf, 1)
       j = jc(nf)
       call k_dly_accept(G_d(1,1,nf), X_d(1,1,nf), Y_d(1,1,nf), Ndim, Ndim, j, p, real(z), aimag(z))
       upd_cnt(4) = upd_cnt(4) + 1
       jc(nf) = j + 1
       if (jc(nf) >= nd) call gpu_lr_flush(nf, 1)
       return
    endif
    ! submatrix, host only
    if (blk_open .and. slot_h(p,nf) == 0 .and. jc(nf) + 1 > nd) then
       write(error_unit,*) 'gpu_lr_accept: pending sites exceed N_delay inside a block'
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
    if (slot_h(p,nf) == 0 .and. jc(nf) + 1 > nd) call gpu_lr_flush(nf, 1)
    k = jc(nf)
    i = slot_h(p,nf)
    kp = k
    padded = .false.
    if (i == 0) then
       kp = k + 1
       S_h(kp,nf) = p
       slot_h(p,nf) = kp
       M_h(1:kp,kp,nf) = czero_c
       M_h(kp,1:kp,nf) = czero_c
       i = kp
       padded = .true.
    endif
    ! a = J - [W; 0],  b^T = J^T + [G0(p,S) M, 0]  (k = 0 after a flush: a = b = e_i; W, G0(p,S) are then not used)
    av(1:kp) = czero_c
    bt(1:kp) = czero_c
    if (k > 0 .and. prop_k(nf) == k .and. prop_p(nf) == p) then
       do a = 1, k
          av(a) = - W_h(a,nf)
       enddo
       do b = 1, k
          do a = 1, k
             bt(b) = bt(b) + grow_h(a,nf) * M_h(a,b,nf)
          enddo
       enddo
    endif
    av(i) = av(i) + 1.d0
    bt(i) = bt(i) + 1.d0
    do b = 1, kp
       do a = 1, kp
          M_h(a,b,nf) = M_h(a,b,nf) + z * av(a) * bt(b)
       enddo
    enddo
    jc(nf) = kp
    if (blk_open) then
       continue                          ! block mode: flushed by blk_end
    elseif (kp >= nd) then
       call gpu_lr_flush(nf, 1)          ! (fast: syncs the deferred work first; this accept's pad is dropped, the flush clears slot_d)
    elseif (fast .and. padded .and. .not. blk_open) then
       dfr_pp(nf_eff) = p; dfr_pk(nf_eff) = kp           ! slot_d(p) := kp, applied by the next launch
    endif
  end subroutine gpu_lr_accept


!====================================================================
!  Fast path: all flavours in ONE launch per site, the gathered data copied back by the same region (one
!  synchronisation per site), no host->device transfer per accept.  Work that does not need a decision is deferred and
!  passed as scalar arguments of the next launch: the field write nsigma_d(n,t), the slot_d entry of a newly pending site,
!  and (WRAPGRDO) the wrap of the site just updated.
!  Conditions (fast_check): N_FL_eff <= 2, every vertex a single-site table operator in every computed flavour, and the site
!  P(1) of different vertices distinct (so a deferred wrap never touches the next gather site).
!====================================================================
  Subroutine fast_check()
    Implicit none
    Logical, Allocatable :: seen(:,:)
    Integer :: n, fl, nf
    fast = (N_FL_eff <= 2)
    if (.not. fast) return
    allocate( seen(Ndim,N_FL) )
    seen = .false.
    do n = 1, size(Op_V,1)
       do fl = 1, N_FL_eff
          nf = Calc_Fl_map(fl)
          if (V_meta(1,n,nf) /= 1 .or. v_nd(n,nf) /= 0) then
             fast = .false.
          else
             if (seen(Op_V(n,nf)%P(1),nf)) fast = .false.
             seen(Op_V(n,nf)%P(1),nf) = .true.
          endif
       enddo
    enddo
    deallocate(seen)
  end subroutine fast_check

  Logical function gpu_lr_fast()
    Implicit none
    if (.not. inited) call gpu_lr_init()
    gpu_lr_fast = (mode /= LR_STD) .and. fast
  end function gpu_lr_fast

!--------------------------------------------------------------------
!> UP, submatrix: wrap of site r (old field), gather of G(r,r), G(S,r), G(r,S) of the wrapped G, deferred field / slot work.
  Subroutine k_sub_up(nfl, nfa, nfb, ld, nd_, gs_, n, t, nt, ra, rb, eoa, eob, dpa, dka, dpb, dkb, dn, dt, dvr, dvi, &
       &              nfg, ngb, nsn1, nsn2, nve, Gk, gb, slot, nsig, vexp)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, nd_, gs_, n, t, nt, ra, rb, eoa, eob, dpa, dka, dpb, dkb, dn, dt
    Integer, intent(in) :: nfg, ngb, nsn1, nsn2, nve
    Real (Kind=Kind(0.d0)), intent(in) :: dvr, dvi
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gk(ld,ld,nfg), gb(ngb), nsig(nsn1,nsn2)
    Complex (Kind=Kind(0.d0)), intent(in) :: vexp(nve)
    Integer, intent(inout) :: slot(ld,nfg)
    Integer :: fl, j, nf, r, eo, sl, base, dp, dk, sp
    Complex (Kind=Kind(0.d0)) :: za, zb, gv
#if defined(ALF_LA_ONEMKL)
    !$omp target teams distribute parallel do collapse(2) private(nf, r, eo, sl, base, dp, dk, sp, za, zb, gv) &
    !$omp&   map(present,alloc: Gk, gb, slot, nsig, vexp)
#else
    !$omp target teams distribute parallel do collapse(2) private(nf, r, eo, sl, base, dp, dk, sp, za, zb, gv) &
    !$omp&   map(alloc: Gk, gb, slot, nsig, vexp)
#endif
    do fl = 1, nfl
       do j = 1, ld
          if (fl == 1) then
             nf = nfa; r = ra; eo = eoa; dp = dpa; dk = dka
          else
             nf = nfb; r = rb; eo = eob; dp = dpb; dk = dkb
          endif
          base = (fl-1)*gs_
          sp = nint(real(nsig(n,t)))
          za = vexp(eo + 1 + (sp + nt))
          zb = vexp(eo + 1 + (-sp + nt))
          sl = slot(j,nf)
          if (dk > 0 .and. j == dp) then
             sl = dk
             slot(j,nf) = dk
          endif
          if (j == r) then
             gv = zb * ( za * Gk(r,r,nf) )
             Gk(r,r,nf) = gv
             gb(base+1) = gv
             if (sl > 0) then
                gb(base+1+sl) = gv
                gb(base+1+nd_+sl) = gv
             endif
          else
             Gk(r,j,nf) = za * Gk(r,j,nf)
             Gk(j,r,nf) = zb * Gk(j,r,nf)
             if (sl > 0) then
                gb(base+1+sl) = Gk(j,r,nf)
                gb(base+1+nd_+sl) = Gk(r,j,nf)
             endif
          endif
          if (fl == 1 .and. j == 1 .and. dn > 0) nsig(dn,dt) = cmplx(dvr, dvi, kind(0.d0))
       enddo
    enddo
    !$omp target update from(gb(1:nfl*gs_))
  end subroutine k_sub_up

!> DOWN, submatrix: deferred wrap of site rw (factors za_w, zb_w), gather at site pn of the wrapped G, deferred field / slot work.
  Subroutine k_sub_down(nfl, nfa, nfb, ld, nd_, gs_, wv, pna, pnb, rwa, rwb, &
       &                zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dpa, dka, dpb, dkb, dn, dt, dvr, dvi, &
       &                nfg, ngb, nsn1, nsn2, Gk, gb, slot, nsig)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, nd_, gs_, wv, pna, pnb, rwa, rwb, dpa, dka, dpb, dkb, dn, dt
    Integer, intent(in) :: nfg, ngb, nsn1, nsn2
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gk(ld,ld,nfg), gb(ngb), nsig(nsn1,nsn2)
    Integer, intent(inout) :: slot(ld,nfg)
    Real (Kind=Kind(0.d0)), intent(in) :: zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dvr, dvi
    Integer :: fl, j, nf, pn, rw, sl, slrw, base, dp, dk
    Complex (Kind=Kind(0.d0)) :: za, zb
#if defined(ALF_LA_ONEMKL)
    !$omp target teams distribute parallel do collapse(2) private(nf, pn, rw, sl, slrw, base, dp, dk, za, zb) &
    !$omp&   map(present,alloc: Gk, gb, slot, nsig)
#else
    !$omp target teams distribute parallel do collapse(2) private(nf, pn, rw, sl, slrw, base, dp, dk, za, zb) &
    !$omp&   map(alloc: Gk, gb, slot, nsig)
#endif
    do fl = 1, nfl
       do j = 1, ld
          if (fl == 1) then
             nf = nfa; pn = pna; rw = rwa; dp = dpa; dk = dka
             za = cmplx(zar, zai, kind(0.d0)); zb = cmplx(zbr, zbi, kind(0.d0))
          else
             nf = nfb; pn = pnb; rw = rwb; dp = dpb; dk = dkb
             za = cmplx(zcr, zci, kind(0.d0)); zb = cmplx(zdr, zdi, kind(0.d0))
          endif
          base = (fl-1)*gs_
          sl = slot(j,nf)
          if (dk > 0 .and. j == dp) then
             sl = dk
             slot(j,nf) = dk
          endif
          if (wv /= 0) then
             if (j == rw) then
                Gk(rw,rw,nf) = zb * ( za * Gk(rw,rw,nf) )
             else
                Gk(rw,j,nf) = za * Gk(rw,j,nf)
                Gk(j,rw,nf) = zb * Gk(j,rw,nf)
             endif
          endif
          if (j == pn) then
             gb(base+1) = Gk(pn,pn,nf)
             if (sl > 0) then
                gb(base+1+sl) = Gk(pn,pn,nf)
                gb(base+1+nd_+sl) = Gk(pn,pn,nf)
             endif
             if (wv /= 0) then
                ! the entries (rw,pn), (pn,rw) are written by this thread: gather them here (no read of data another thread writes)
                if (dk > 0 .and. rw == dp) then
                   slrw = dk
                else
                   slrw = slot(rw,nf)
                endif
                if (slrw > 0) then
                   gb(base+1+slrw) = Gk(rw,pn,nf)
                   gb(base+1+nd_+slrw) = Gk(pn,rw,nf)
                endif
             endif
          else
             if (sl > 0) then
                if (.not. (wv /= 0 .and. j == rw)) then
                   gb(base+1+sl) = Gk(j,pn,nf)
                   gb(base+1+nd_+sl) = Gk(pn,j,nf)
                endif
             endif
          endif
          if (fl == 1 .and. j == 1 .and. dn > 0) nsig(dn,dt) = cmplx(dvr, dvi, kind(0.d0))
       enddo
    enddo
    !$omp target update from(gb(1:nfl*gs_))
  end subroutine k_sub_down

!> apply the deferred work only (sync): wrap of rw, slot pad, field write
  Subroutine k_apply(nfl, nfa, nfb, ld, wv, rwa, rwb, zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dpa, dka, dpb, dkb, dn, dt, dvr, dvi, &
       &               nfg, nsn1, nsn2, Gk, slot, nsig)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, wv, rwa, rwb, dpa, dka, dpb, dkb, dn, dt
    Integer, intent(in) :: nfg, nsn1, nsn2
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gk(ld,ld,nfg), nsig(nsn1,nsn2)
    Integer, intent(inout) :: slot(ld,nfg)
    Real (Kind=Kind(0.d0)), intent(in) :: zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dvr, dvi
    Integer :: fl, j, nf, rw, dp, dk
    Complex (Kind=Kind(0.d0)) :: za, zb
#if defined(ALF_LA_ONEMKL)
    !$omp target teams distribute parallel do collapse(2) private(nf, rw, dp, dk, za, zb) &
    !$omp&   map(present,alloc: Gk, slot, nsig)
#else
    !$omp target teams distribute parallel do collapse(2) private(nf, rw, dp, dk, za, zb) &
    !$omp&   map(alloc: Gk, slot, nsig)
#endif
    do fl = 1, nfl
       do j = 1, ld
          if (fl == 1) then
             nf = nfa; rw = rwa; dp = dpa; dk = dka
             za = cmplx(zar, zai, kind(0.d0)); zb = cmplx(zbr, zbi, kind(0.d0))
          else
             nf = nfb; rw = rwb; dp = dpb; dk = dkb
             za = cmplx(zcr, zci, kind(0.d0)); zb = cmplx(zdr, zdi, kind(0.d0))
          endif
          if (dk > 0 .and. j == dp) slot(j,nf) = dk
          if (wv /= 0) then
             if (j == rw) then
                Gk(rw,rw,nf) = zb * ( za * Gk(rw,rw,nf) )
             else
                Gk(rw,j,nf) = za * Gk(rw,j,nf)
                Gk(j,rw,nf) = zb * Gk(j,rw,nf)
             endif
          endif
          if (fl == 1 .and. j == 1 .and. dn > 0) nsig(dn,dt) = cmplx(dvr, dvi, kind(0.d0))
       enddo
    enddo
  end subroutine k_apply

!> UP, delayed: wrap of site r (G0 row/column, rows r of X and Y), G(r,r) of G0 + pending, deferred field write
  Subroutine k_dly_up(nfl, nfa, nfb, ld, gs_, n, t, nt, ra, rb, eoa, eob, jca, jcb, dn, dt, dvr, dvi)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, gs_, n, t, nt, ra, rb, eoa, eob, jca, jcb, dn, dt
    Real (Kind=Kind(0.d0)), intent(in) :: dvr, dvi
    Integer :: fl, j, nf, r, eo, jcn, base, sp, k
    Complex (Kind=Kind(0.d0)) :: za, zb, gv, s, xk, yk
    !$omp target teams distribute parallel do collapse(2) private(nf, r, eo, jcn, base, sp, k, za, zb, gv, s, xk, yk)
    do fl = 1, nfl
       do j = 1, ld
          if (fl == 1) then
             nf = nfa; r = ra; eo = eoa; jcn = jca
          else
             nf = nfb; r = rb; eo = eob; jcn = jcb
          endif
          base = (fl-1)*gs_
          sp = nint(real(nsigma_d(n,t)))
          za = V_exp(eo + 1 + (sp + nt))
          zb = V_exp(eo + 1 + (-sp + nt))
          if (j == r) then
             gv = zb * ( za * G_d(r,r,nf) )
             G_d(r,r,nf) = gv
             s = gv
             do k = 1, jcn
                xk = za * X_d(r,k,nf)
                yk = zb * Y_d(r,k,nf)
                X_d(r,k,nf) = xk
                Y_d(r,k,nf) = yk
                s = s - xk * yk
             enddo
             gbuf(base+1) = s
          else
             G_d(r,j,nf) = za * G_d(r,j,nf)
             G_d(j,r,nf) = zb * G_d(j,r,nf)
          endif
          if (fl == 1 .and. j == 1 .and. dn > 0) nsigma_d(dn,dt) = cmplx(dvr, dvi, kind(0.d0))
       enddo
    enddo
    !$omp target update from(gbuf(1:(nfl-1)*gs_+1))
  end subroutine k_dly_up

!> DOWN, delayed: deferred wrap of rw, G(pn,pn) of G0 + pending, deferred field write
  Subroutine k_dly_down(nfl, nfa, nfb, ld, gs_, wv, pna, pnb, rwa, rwb, jca, jcb, &
       &                zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dn, dt, dvr, dvi)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, gs_, wv, pna, pnb, rwa, rwb, jca, jcb, dn, dt
    Real (Kind=Kind(0.d0)), intent(in) :: zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dvr, dvi
    Integer :: fl, j, nf, pn, rw, jcn, base, k
    Complex (Kind=Kind(0.d0)) :: za, zb, s
    !$omp target teams distribute parallel do collapse(2) private(nf, pn, rw, jcn, base, k, za, zb, s)
    do fl = 1, nfl
       do j = 1, ld
          if (fl == 1) then
             nf = nfa; pn = pna; rw = rwa; jcn = jca
             za = cmplx(zar, zai, kind(0.d0)); zb = cmplx(zbr, zbi, kind(0.d0))
          else
             nf = nfb; pn = pnb; rw = rwb; jcn = jcb
             za = cmplx(zcr, zci, kind(0.d0)); zb = cmplx(zdr, zdi, kind(0.d0))
          endif
          base = (fl-1)*gs_
          if (wv /= 0) then
             if (j == rw) then
                G_d(rw,rw,nf) = zb * ( za * G_d(rw,rw,nf) )
                do k = 1, jcn
                   X_d(rw,k,nf) = za * X_d(rw,k,nf)
                   Y_d(rw,k,nf) = zb * Y_d(rw,k,nf)
                enddo
             else
                G_d(rw,j,nf) = za * G_d(rw,j,nf)
                G_d(j,rw,nf) = zb * G_d(j,rw,nf)
             endif
          endif
          if (j == pn) then
             s = G_d(pn,pn,nf)
             do k = 1, jcn
                s = s - X_d(pn,k,nf) * Y_d(pn,k,nf)
             enddo
             gbuf(base+1) = s
          endif
          if (fl == 1 .and. j == 1 .and. dn > 0) nsigma_d(dn,dt) = cmplx(dvr, dvi, kind(0.d0))
       enddo
    enddo
    !$omp target update from(gbuf(1:(nfl-1)*gs_+1))
  end subroutine k_dly_down

!> apply deferred work, delayed: wrap of rw (G0, X, Y rows), field write
  Subroutine k_dly_apply(nfl, nfa, nfb, ld, wv, rwa, rwb, jca, jcb, zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dn, dt, dvr, dvi)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, wv, rwa, rwb, jca, jcb, dn, dt
    Real (Kind=Kind(0.d0)), intent(in) :: zar, zai, zbr, zbi, zcr, zci, zdr, zdi, dvr, dvi
    Integer :: fl, j, nf, rw, jcn, k
    Complex (Kind=Kind(0.d0)) :: za, zb
    !$omp target teams distribute parallel do collapse(2) private(nf, rw, jcn, k, za, zb)
    do fl = 1, nfl
       do j = 1, ld
          if (fl == 1) then
             nf = nfa; rw = rwa; jcn = jca
             za = cmplx(zar, zai, kind(0.d0)); zb = cmplx(zbr, zbi, kind(0.d0))
          else
             nf = nfb; rw = rwb; jcn = jcb
             za = cmplx(zcr, zci, kind(0.d0)); zb = cmplx(zdr, zdi, kind(0.d0))
          endif
          if (wv /= 0) then
             if (j == rw) then
                G_d(rw,rw,nf) = zb * ( za * G_d(rw,rw,nf) )
                do k = 1, jcn
                   X_d(rw,k,nf) = za * X_d(rw,k,nf)
                   Y_d(rw,k,nf) = zb * Y_d(rw,k,nf)
                enddo
             else
                G_d(rw,j,nf) = za * G_d(rw,j,nf)
                G_d(j,rw,nf) = zb * G_d(j,rw,nf)
             endif
          endif
          if (fl == 1 .and. j == 1 .and. dn > 0) nsigma_d(dn,dt) = cmplx(dvr, dvi, kind(0.d0))
       enddo
    enddo
  end subroutine k_dly_apply

!> accepts of both flavours in one launch (delayed): column jcn+1 of X and Y, as k_dly_accept
  Subroutine k_dly_accept2(nfl, nfa, nfb, ld, pa, pb, ja, jb, fa, fb, zar, zai, zbr, zbi)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, pa, pb, ja, jb, fa, fb
    Real (Kind=Kind(0.d0)), intent(in) :: zar, zai, zbr, zbi
    Integer :: fl, i, k, nf, p, jn, fg
    Complex (Kind=Kind(0.d0)) :: c, rr, z
    !$omp target teams distribute parallel do collapse(2) private(nf, p, jn, fg, k, c, rr, z)
    do fl = 1, nfl
       do i = 1, ld
          if (fl == 1) then
             nf = nfa; p = pa; jn = ja; fg = fa; z = cmplx(zar, zai, kind(0.d0))
          else
             nf = nfb; p = pb; jn = jb; fg = fb; z = cmplx(zbr, zbi, kind(0.d0))
          endif
          if (fg /= 0) then
             c  = G_d(i,p,nf)
             rr = G_d(p,i,nf)
             do k = 1, jn
                c  = c  - X_d(i,k,nf) * Y_d(p,k,nf)
                rr = rr - X_d(p,k,nf) * Y_d(i,k,nf)
             enddo
             X_d(i,jn+1,nf) = z * c
             Y_d(i,jn+1,nf) = - rr
             if (i == p) Y_d(i,jn+1,nf) = Y_d(i,jn+1,nf) + 1.d0
          endif
       enddo
    enddo
  end subroutine k_dly_accept2

!--------------------------------------------------------------------
!> wrap factors of vertex n, flavour nf, at slice t with the field currently in nsigma_d (host copy)
  Subroutine wrap_factors(nf, n, t, dir, za, zb)
    Implicit none
    Integer, intent(in) :: nf, n, t, dir
    Complex (Kind=Kind(0.d0)), intent(out) :: za, zb
    Integer :: sp, eo, nt
    sp = nint(real(nsigma_d(n,t)))
    eo = V_meta(3,n,nf)
    nt = V_type(n)
    za = V_exp(eo + 1 + (dir*sp + nt))
    zb = V_exp(eo + 1 + (-dir*sp + nt))
  end subroutine wrap_factors

  Subroutine scale_M(nf, r, za, zb)
    Implicit none
    Integer, intent(in) :: nf, r
    Complex (Kind=Kind(0.d0)), intent(in) :: za, zb
    Integer :: m
    if (mode /= LR_SUBMATRIX) return
    if (jc(nf) == 0) return
    m = slot_h(r,nf)
    if (m == 0) return
    M_h(m,1:jc(nf),nf) = za * M_h(m,1:jc(nf),nf)
    M_h(1:jc(nf),m,nf) = zb * M_h(1:jc(nf),m,nf)
  end subroutine scale_M

  Subroutine clear_deferred()
    Implicit none
    dfr_wrap = .false.; dfr_n = 0; dfr_pp = 0; dfr_pk = 0; dfr_rw = 0
  end subroutine clear_deferred

!--------------------------------------------------------------------
!> WRAPGRUP step at vertex n, slice t: one launch for all flavours (wrap, gather / G(p,p)), one synchronisation
  Subroutine gpu_lr_step_up(n, t)
    Implicit none
    Integer, intent(in) :: n, t
    Integer :: fl, nf, nfm(2), r(2), eo(2), jcv(2)
    Complex (Kind=Kind(0.d0)) :: za, zb
    nfm = 0; r = 1; eo = 0; jcv = 0
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       nfm(fl) = nf; r(fl) = Op_V(n,nf)%P(1); eo(fl) = V_meta(3,n,nf); jcv(fl) = jc(nf)
    enddo
    if (N_FL_eff == 1) then
       nfm(2) = nfm(1); r(2) = r(1); eo(2) = eo(1); jcv(2) = jcv(1)
    endif
    if (mode == LR_SUBMATRIX) then
       call k_sub_up(N_FL_eff, nfm(1), nfm(2), Ndim, nd, gs, n, t, V_type(n), r(1), r(2), eo(1), eo(2), &
            & dfr_pp(1), dfr_pk(1), dfr_pp(2), dfr_pk(2), dfr_n, dfr_t, dfr_vr, dfr_vi, &
            & size(G_d,3), size(gbuf), size(nsigma_d,1), size(nsigma_d,2), size(V_exp), G_d, gbuf, slot_d, nsigma_d, V_exp)
    else
       call k_dly_up(N_FL_eff, nfm(1), nfm(2), Ndim, gs, n, t, V_type(n), r(1), r(2), eo(1), eo(2), jcv(1), jcv(2), &
            & dfr_n, dfr_t, dfr_vr, dfr_vi)
    endif
    upd_cnt(3) = upd_cnt(3) + 1
    n_fused = n_fused + 1
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       call wrap_factors(nf, n, t, 1, za, zb)
       call scale_M(nf, r(fl), za, zb)          ! submatrix: M <- L_S M R_S for the wrapped site
    enddo
    call clear_deferred()
    stepped = .true.
  end subroutine gpu_lr_step_up

!> WRAPGRDO step at vertex n, slice t: the deferred wrap of the previous vertex, then gather / G(p,p) at n, one launch
  Subroutine gpu_lr_step_down(n, t)
    Implicit none
    Integer, intent(in) :: n, t
    Integer :: fl, nf, nfm(2), pn(2), rw(2), jcv(2), wv
    Real (Kind=Kind(0.d0)) :: z(8)
    nfm = 0; pn = 1; rw = 1; jcv = 0; z = 0.d0
    wv = 0
    if (dfr_wrap) wv = 1
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       nfm(fl) = nf; pn(fl) = Op_V(n,nf)%P(1); jcv(fl) = jc(nf)
       rw(fl) = max(dfr_rw(fl), 1)
       if (wv /= 0) then
          z(4*fl-3) = real(dfr_za(fl)); z(4*fl-2) = aimag(dfr_za(fl))
          z(4*fl-1) = real(dfr_zb(fl)); z(4*fl)   = aimag(dfr_zb(fl))
       endif
    enddo
    if (N_FL_eff == 1) then
       nfm(2) = nfm(1); pn(2) = pn(1); rw(2) = rw(1); jcv(2) = jcv(1)
    endif
    if (mode == LR_SUBMATRIX) then
       call k_sub_down(N_FL_eff, nfm(1), nfm(2), Ndim, nd, gs, wv, pn(1), pn(2), rw(1), rw(2), &
            & z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), dfr_pp(1), dfr_pk(1), dfr_pp(2), dfr_pk(2), dfr_n, dfr_t, dfr_vr, dfr_vi, &
            & size(G_d,3), size(gbuf), size(nsigma_d,1), size(nsigma_d,2), G_d, gbuf, slot_d, nsigma_d)
    else
       call k_dly_down(N_FL_eff, nfm(1), nfm(2), Ndim, gs, wv, pn(1), pn(2), rw(1), rw(2), jcv(1), jcv(2), &
            & z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), dfr_n, dfr_t, dfr_vr, dfr_vi)
    endif
    upd_cnt(3) = upd_cnt(3) + 1
    n_fused = n_fused + 1
    call clear_deferred()
    stepped = .true.
  end subroutine gpu_lr_step_down

!> End of the site: record the deferred work.  accepted: the field of (n,t) changed (nsigma_d host copy is current);
!> down: WRAPGRDO, the wrap of vertex n (final field) follows and is deferred to the next launch.
  Subroutine gpu_lr_defer(n, t, accepted, down)
    Implicit none
    Integer, intent(in) :: n, t
    Logical, intent(in) :: accepted, down
    Integer :: fl, nf
    Complex (Kind=Kind(0.d0)) :: za, zb
    stepped = .false.
    if (accepted) then
       dfr_n = n; dfr_t = t
       dfr_vr = real(nsigma_d(n,t)); dfr_vi = aimag(nsigma_d(n,t))
    endif
    if (down) then
       dfr_wrap = .true.
       do fl = 1, N_FL_eff
          nf = Calc_Fl_map(fl)
          dfr_rw(fl) = Op_V(n,nf)%P(1)
          call wrap_factors(nf, n, t, -1, za, zb)
          dfr_za(fl) = za; dfr_zb(fl) = zb
          call scale_M(nf, dfr_rw(fl), za, zb)
       enddo
       if (N_FL_eff == 1) then
          dfr_rw(2) = dfr_rw(1); dfr_za(2) = dfr_za(1); dfr_zb(2) = dfr_zb(1)
       endif
    endif
  end subroutine gpu_lr_defer

!> delayed: launch the accepts collected by gpu_lr_accept (both flavours in one kernel), flush at capacity
  Subroutine gpu_lr_commit()
    Implicit none
    Integer :: fl, nf, nfm(2), pv(2), jv(2), fg(2)
    Complex (Kind=Kind(0.d0)) :: zz(2)
    if (.not. (fast .and. mode == LR_DELAYED)) return
    if (acc_flag(1) == 0 .and. acc_flag(2) == 0) return
    nfm = 1; pv = 1; jv = 0; fg = 0; zz = (0.d0,0.d0)
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       if (acc_flag(fl) /= 0 .and. jc(nf) + 1 > nd) call gpu_lr_flush(nf, 1)     ! capacity
    enddo
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       nfm(fl) = nf; pv(fl) = acc_p(fl); jv(fl) = jc(nf); fg(fl) = acc_flag(fl); zz(fl) = acc_z(fl)
    enddo
    if (N_FL_eff == 1) then
       nfm(2) = nfm(1); pv(2) = pv(1); jv(2) = jv(1); fg(2) = 0
    endif
    call k_dly_accept2(N_FL_eff, nfm(1), nfm(2), Ndim, pv(1), pv(2), jv(1), jv(2), fg(1), fg(2), &
         & real(zz(1)), aimag(zz(1)), real(zz(2)), aimag(zz(2)))
    upd_cnt(4) = upd_cnt(4) + 1
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       if (acc_flag(fl) /= 0) jc(nf) = jc(nf) + 1
    enddo
    acc_flag = 0
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       if (jc(nf) >= nd) call gpu_lr_flush(nf, 1)
    enddo
  end subroutine gpu_lr_commit

!> apply the deferred work now (before a flush, an end-of-slice hop, or any host reader of G_d)
  Subroutine gpu_lr_sync()
    Implicit none
    Integer :: fl, nf, nfm(2), rw(2), jcv(2), wv
    Real (Kind=Kind(0.d0)) :: z(8)
    if (.not. (dfr_wrap .or. dfr_n > 0 .or. any(dfr_pk > 0))) return
    nfm = 0; rw = 1; jcv = 0; z = 0.d0
    wv = 0
    if (dfr_wrap) wv = 1
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       nfm(fl) = nf; jcv(fl) = jc(nf); rw(fl) = max(dfr_rw(fl), 1)
       if (wv /= 0) then
          z(4*fl-3) = real(dfr_za(fl)); z(4*fl-2) = aimag(dfr_za(fl))
          z(4*fl-1) = real(dfr_zb(fl)); z(4*fl)   = aimag(dfr_zb(fl))
       endif
    enddo
    if (N_FL_eff == 1) then
       nfm(2) = nfm(1); rw(2) = rw(1); jcv(2) = jcv(1)
    endif
    if (mode == LR_SUBMATRIX) then
       call k_apply(N_FL_eff, nfm(1), nfm(2), Ndim, wv, rw(1), rw(2), z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), &
            & dfr_pp(1), dfr_pk(1), dfr_pp(2), dfr_pk(2), dfr_n, dfr_t, dfr_vr, dfr_vi, &
            & size(G_d,3), size(nsigma_d,1), size(nsigma_d,2), G_d, slot_d, nsigma_d)
    else
       call k_dly_apply(N_FL_eff, nfm(1), nfm(2), Ndim, wv, rw(1), rw(2), jcv(1), jcv(2), z(1), z(2), z(3), z(4), z(5), z(6), z(7), z(8), &
            & dfr_n, dfr_t, dfr_vr, dfr_vi)
    endif
    upd_cnt(4) = upd_cnt(4) + 1
    call clear_deferred()
    stepped = .false.
  end subroutine gpu_lr_sync


!====================================================================
!  Block mode (submatrix, fast): a block of b <= N_delay consecutive vertices is handled entirely on the host.
!  Between flushes G0 changes only by the diagonal wrap scalings, and a proposal at p needs G0(p,p), G0(p,S), G0(S,p) with
!  S inside the block: the principal block Gb = G0(B,B) is copied ONCE (b x b per flavour), scaled on the host by every wrap,
!  and used for all b proposals.  At the end of the block the device applies the scalings to G0 (rows, then columns of the
!  block sites) and flushes M (S, M uploaded once).  Device round trips: ~12 per block instead of ~2 per site; k <= b <= N_delay,
!  so no capacity flush can happen inside a block.
!====================================================================
  Logical function gpu_lr_blockmode()
    Implicit none
    if (.not. inited) call gpu_lr_init()
    gpu_lr_blockmode = (mode == LR_SUBMATRIX) .and. fast
  end function gpu_lr_blockmode


#if defined(ALF_LA_ONEMKL)
  Subroutine ab_check(rc, what)
    Integer (c_int), intent(in) :: rc
    Character(len=*), intent(in) :: what
    if (rc /= 0) then
       write(error_unit,*) 'gpu_lowrank: asynchronous block path (sycl_asyncblk) failed: ', what
       call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    endif
  end subroutine ab_check

  Function devz(A) result(p)
    Complex (Kind=Kind(0.d0)), Target :: A(*)
    Type (c_ptr) :: p
    !$omp target data use_device_addr(A)
    p = c_loc(A(1))
    !$omp end target data
  end function devz

  Function devi(A) result(p)
    Integer, Target :: A(*)
    Type (c_ptr) :: p
    !$omp target data use_device_addr(A)
    p = c_loc(A(1))
    !$omp end target data
  end function devi

  Function offp(p, nbytes) result(q)
    Type (c_ptr), intent(in) :: p
    Integer (int64), intent(in) :: nbytes
    Type (c_ptr) :: q
    q = transfer(transfer(p, 0_c_intptr_t) + int(nbytes, c_intptr_t), q)
  end function offp

  Subroutine ab_up_z(dev, h, n)       ! host -> device copy, queued
    Type (c_ptr), intent(in) :: dev
    Complex (Kind=Kind(0.d0)), Target :: h(*)
    Integer, intent(in) :: n
    call ab_check(alfsb_copy(dev, c_loc(h(1)), 16_c_int64_t*n), 'copy z')
  end subroutine ab_up_z

  Subroutine ab_up_i(dev, h, n)
    Type (c_ptr), intent(in) :: dev
    Integer, Target :: h(*)
    Integer, intent(in) :: n
    call ab_check(alfsb_copy(dev, c_loc(h(1)), 4_c_int64_t*n), 'copy i')
  end subroutine ab_up_i

  Subroutine ab_drain()               ! every queued block operation done (before any other device work / host read of G_d)
    if (.not. ab_pending) return
    call ab_check(alfsb_wait(), 'wait')
    ab_pending = .false.
  end subroutine ab_drain

  Subroutine ab_setup()
    Character(len=64) :: fuse_note
    Character(len=200) :: line
    Integer :: st
    Type (c_ptr) :: qh
    ab_on = Accel_get_log('sycl_asyncblk')
    if (.not. ab_on) then
       call info_line('GPU Intel block path (submatrix): sycl_asyncblk = .false. (synchronous OpenMP block path)')
       return
    endif
    qh = om_get_queue()
    if (.not. c_associated(qh)) call ab_check(-1_c_int, 'no SYCL queue from the oneMKL backend')
    if (Debug_is('sycl_count', '.true.')) call alfsb_set_count(1_c_int)     ! debug namelist: SYCL submission counters at exit
    st = alfsb_init(qh)
    if (st /= 0) call ab_check(-1_c_int, 'the interop queue is not in-order')
    ab_pG = devz(G_d); ab_pX = devz(X_d); ab_pS = devz(scr_c); ab_pSl = devi(slot_d); ab_pNs = devz(nsigma_d)
    ab_pBs = devi(bsd); ab_pBS2 = devi(bS_d); ab_pCb = devz(cbuf); ab_pGb = devz(gbd)
    ab_ph = alfsb_alloc_host(16_c_int64_t*nd*nd*2)
    if (.not. c_associated(ab_ph)) call ab_check(-1_c_int, 'host USM allocation')
    call c_f_pointer(ab_ph, gbh, [nd, nd, 2])
    ab_fuse = Accel_get_int('sycl_blkfuse')
    fuse_note = ''
    if (ab_fuse >= 2 .and. nd > 64) then
       write(fuse_note,'(A,I0,A)') ' (level ', ab_fuse, ' needs N_delay <= 64: level 1 used)'
       ab_fuse = 1
    endif
    if (ab_fuse > 0) then
       ab_npk = 2*size(cbuf,1) + 3*nd + Ndim/2 + 1
       allocate(pk_d(ab_npk))
       !$omp target enter data map(alloc: pk_d)
       ab_pPk = devz(pk_d)
       allocate(bsd2(nd,2)); bsd2 = 0
       !$omp target enter data map(alloc: bsd2)
       ab_pBsB = devi(bsd2); ab_pBsCur = ab_pBs; pf_pbs = ab_pBs
       ab_hpk = alfsb_alloc_host(16_c_int64_t*ab_npk)
       ab_hbs = alfsb_alloc_host(16_c_int64_t*nd)
       if (.not. c_associated(ab_hpk) .or. .not. c_associated(ab_hbs)) call ab_check(-1_c_int, 'host USM allocation (fuse)')
       call c_f_pointer(ab_hpk, cbp, [size(cbuf,1), 2])
       call c_f_pointer(offp(ab_hpk, 16_int64*2*size(cbuf,1)), nsp, [nd])
       call c_f_pointer(offp(ab_hpk, 16_int64*(2*size(cbuf,1) + nd)), bsp, [nd, 2])
       call c_f_pointer(ab_hbs, hbsp, [nd, 2])
       call c_f_pointer(offp(ab_hpk, 16_int64*(2*size(cbuf,1) + 2*nd)), bsnp, [nd, 2])
       call c_f_pointer(offp(ab_hpk, 16_int64*(2*size(cbuf,1) + 3*nd)), invp, [Ndim, 2])
       invp = 0
       cbp = czero_c; nsp = czero_c; bsp = 0; hbsp = 0; bsnp = 0
       ab_pf = Accel_get_log('sycl_blkpf')
       if (ab_fuse < 2) ab_pf = .false.
    endif
    ! active values of the Intel switches (owner decision Q4b: written to the info file)
    write(line,'(A,I0,A,A,I0,A)') 'GPU Intel block path (submatrix): sycl_asyncblk = .true., sycl_blkfuse = ', ab_fuse, trim(fuse_note), &
         & ', sycl_blkpf = ', merge(1, 0, ab_pf), ' (asynchronous SYCL block path)'
    call info_line(trim(line))
  end subroutine ab_setup
#endif

  Subroutine blk_alloc()
    Implicit none
    if (allocated(Gb)) return
    allocate( Gb(nd,nd,2), bidx(Ndim,N_FL), bs_h(nd,2), zab_h(nd,2,2) )
    allocate( bsd(nd,2), bS_d(nd,2), gbd(nd,nd,2), cbuf(2*nd+nd*nd,2) )
    bidx = 0; bs_h = 0; Gb = czero_c; zab_h = czero_c
    bsd = 0; bS_d = 0; gbd = czero_c; cbuf = czero_c
    !$omp target enter data map(alloc: bsd, bS_d, gbd, cbuf)
#if defined(ALF_LA_ONEMKL)
    call ab_setup()
#endif
  end subroutine blk_alloc

!> k_blk_gather: gbd(a,c,fl) = G(s(a),s(c)) for the block sites.
!> All device arrays are explicit-shape dummy arguments (map(present,alloc:); nvfortran 26.9 rejects the OpenMP 5.1 present
!> modifier, so the CUDA path uses map(alloc:), which moves no data for arrays already mapped by enter data): referencing module allocatables inside the target
!> region makes ifx allocate and copy their descriptors as first-private data at every launch (measured 16.0 vs 10.7 us/launch).
  Subroutine k_blk_gather(nfl, nfa, nfb, ld, b, nd_, nfg, gbk, bsk, Gk)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, b, nd_, nfg
    Complex (Kind=Kind(0.d0)), intent(inout) :: gbk(nd_,nd_,2), Gk(ld,ld,nfg)
    Integer, intent(in) :: bsk(nd_,2)
    Integer :: fl, a, c, nf
#if defined(ALF_LA_HIP)
    if (hk_enabled()) then
       call hk_blk_gather(nfl, nfa, nfb, ld, b, nd_, Gk, bsk, gbk)
       return
    endif
#endif
#if defined(ALF_LA_ONEMKL)
    !$omp target teams distribute parallel do collapse(3) private(nf) map(present,alloc: gbk, bsk, Gk)
#else
    !$omp target teams distribute parallel do collapse(3) private(nf) map(alloc: gbk, bsk, Gk)
#endif
    do fl = 1, nfl
       do c = 1, b
          do a = 1, b
             nf = nfa
             if (fl == 2) nf = nfb
             gbk(a,c,fl) = Gk(bsk(a,fl),bsk(c,fl),nf)
          enddo
       enddo
    enddo
  end subroutine k_blk_gather

!> End of a block: rows, then columns of G(:,:,nf) scaled by the block's wrap factors (cbuf: za(1:b), zb(1:b) of each flavour),
!> both flavours in ONE launch.  Every element is written by exactly one iteration and gets exactly the factors, in exactly the
!> order, of the two-kernel version (rows kernel, then columns kernel): an element (s(a),j) gets cbuf(a)*G, and if j = s(c) is
!> itself a block site then cbuf(nd+c)*(cbuf(a)*G); an element (j,s(a)) with j not a block site gets cbuf(nd+a)*G.  The block
!> sites of one flavour are distinct (gpu_lr fast_check), so "j is a block site" is found by a search over bsk(1:b,fl).
  Subroutine k_blk_scale(nfl, nfa, nfb, ld, b, nd_, nfg, ldc, Gk, bsk, cbk)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, b, nd_, nfg, ldc
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gk(ld,ld,nfg)
    Integer, intent(in) :: bsk(nd_,2)
    Complex (Kind=Kind(0.d0)), intent(in) :: cbk(ldc,2)
    Integer :: fl, a, j, c, cj, nf, sa
    Complex (Kind=Kind(0.d0)) :: v
#if defined(ALF_LA_HIP)
    if (hk_enabled()) then
       call hk_blk_scale(nfl, nfa, nfb, ld, b, nd_, ldc, Gk, bsk, cbk)
       return
    endif
#endif
#if defined(ALF_LA_ONEMKL)
    !$omp target teams distribute parallel do collapse(3) private(nf, sa, c, cj, v) map(present,alloc: Gk, bsk, cbk)
#else
    !$omp target teams distribute parallel do collapse(3) private(nf, sa, c, cj, v) map(alloc: Gk, bsk, cbk)
#endif
    do fl = 1, nfl
       do a = 1, b
          do j = 1, ld
             nf = nfa
             if (fl == 2) nf = nfb
             sa = bsk(a,fl)
             cj = 0
             do c = 1, b
                if (bsk(c,fl) == j) cj = c
             enddo
             v = cbk(a,fl) * Gk(sa,j,nf)                  ! row factor
             if (cj > 0) v = cbk(nd_+cj,fl) * v           ! column factor of the same element (j is a block site)
             Gk(sa,j,nf) = v
             if (cj == 0) Gk(j,sa,nf) = cbk(nd_+a,fl) * Gk(j,sa,nf)
          enddo
       enddo
    enddo
  end subroutine k_blk_scale

!> open a block at vertex v1 (v1, v1 + dv, ...), b vertices
  Subroutine blk_begin(v1, dv, b)
    Implicit none
    Integer, intent(in) :: v1, dv, b
    Integer :: fl, nf, a, v, nfm(2)
#if defined(ALF_LA_ONEMKL)
    Logical :: pfhit
#endif
    call blk_alloc()
    blk_open = .true.; blk_v1 = v1; blk_dv = dv; blk_b = b; blk_cnt = 0
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl); nfm(fl) = nf
       bsd(1:nd,fl) = 0
       do a = 1, b
          v = v1 + dv*(a-1)
          bs_h(a,fl) = Op_V(v,nf)%P(1)
          bsd(a,fl) = bs_h(a,fl)
          bidx(bs_h(a,fl),nf) = a
       enddo
       zab_h(1:nd,1:2,fl) = (1.d0,0.d0)
    enddo
    if (N_FL_eff == 1) nfm(2) = nfm(1)
#if defined(ALF_LA_ONEMKL)
    if (ab_on .and. ab_fuse > 0) then
       pfhit = .false.
       if (pf_valid) then
          ! prefetched by blk_end_fuse of the previous block: same vertices and sites?
          pfhit = (pf_v1 == v1 .and. pf_dv == dv .and. pf_b == b)
          if (pfhit) pfhit = all(bsnp == bsd)
          pf_valid = .false.
          if (pfhit) then
             call ab_check(alfsb_wait_mark(), 'wait mark')
             n_pfhit = n_pfhit + 1
             ab_pBsCur = pf_pbs
          else
             n_pfmiss = n_pfmiss + 1
          endif
       endif
       if (.not. pfhit) then
          ! fused: pinned staging of the block sites, the gather kernel writes G0(B,B) straight into host memory (no D2H copy)
          hbsp = bsd
          ab_pBsCur = ab_pBs
          call ab_check(alfsb_copy(ab_pBs, ab_hbs, 4_c_int64_t*nd*2), 'copy bs')
          call ab_check(alfsb_gather(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, ab_ph, ab_pBs, ab_pG), 'gather')
          ab_pending = .true.
          call ab_drain()
       endif
    elseif (ab_on) then
       call ab_up_i(ab_pBs, bsd, size(bsd))
       call ab_check(alfsb_gather(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, ab_pGb, ab_pBs, ab_pG), 'gather')
       call ab_check(alfsb_copy(ab_ph, ab_pGb, 16_c_int64_t*nd*nd*2), 'copy gbd')
       ab_pending = .true.
       call ab_drain()      ! the one unavoidable wait of a block: the host needs G0(B,B)
    else
#endif
    !$omp target update to(bsd)
    call k_blk_gather(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, size(G_d,3), gbd, bsd, G_d)
    !$omp target update from(gbd)
#if defined(ALF_LA_ONEMKL)
    endif
#endif
    do fl = 1, N_FL_eff
#if defined(ALF_LA_ONEMKL)
       if (ab_on) then
          Gb(1:b,1:b,fl) = gbh(1:b,1:b,fl)
       else
#endif
       Gb(1:b,1:b,fl) = gbd(1:b,1:b,fl)
#if defined(ALF_LA_ONEMKL)
       endif
#endif
    enddo
    n_blocks = n_blocks + 1
    upd_cnt(3) = upd_cnt(3) + 1
  end subroutine blk_begin

!> block end: scalings of G0, flush of M, field values to the device
!> NOTE: nvfortran 26.9 at -O2/-O3 mis-compiles this routine (wrong G after the first stabilisation; -O1 and -O0 are correct,
!> found by bisecting the optimisation level per routine).  Kept at -O1 until the cause is understood.
!pgi$r opt=1
  Subroutine blk_end(t)
    Implicit none
    Integer, intent(in) :: t
    Integer :: fl, nf, a, k, b, m, v, vmin, vmax, nfm(2), kk
    b = blk_b
#if defined(ALF_LA_ONEMKL)
    if (ab_on .and. ab_fuse > 0) then
       call blk_end_fuse(t)
       return
    endif
#endif
    ! cbuf: za, zb of every block site (1 if not wrapped), M packed after them; bS_d: pending sites
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       k = jc(nf)
       cbuf(1:b,fl) = zab_h(1:b,1,fl)
       cbuf(nd+1:nd+b,fl) = zab_h(1:b,2,fl)
       bS_d(1:nd,fl) = 0
       if (k > 0) then
          bS_d(1:k,fl) = S_h(1:k,nf)
          do m = 1, k
             cbuf(2*nd+(m-1)*k+1:2*nd+m*k,fl) = M_h(1:k,m,nf)
          enddo
          if (k == 1 .and. nd >= 2) then          ! k = 1: flush as k = 2 with a zero row / column (see blk_flush)
             bS_d(2,fl) = S_h(1,nf)
             cbuf(2*nd+1:2*nd+4,fl) = czero_c
             cbuf(2*nd+1,fl) = M_h(1,1,nf)
          endif
       endif
    enddo
#if defined(ALF_LA_ONEMKL)
    if (ab_on) then
       call ab_up_z(ab_pCb, cbuf, size(cbuf)); call ab_up_i(ab_pBS2, bS_d, size(bS_d))
    else
#endif
    !$omp target update to(cbuf, bS_d)
#if defined(ALF_LA_ONEMKL)
    endif
#endif
    do fl = 1, N_FL_eff
       nfm(fl) = Calc_Fl_map(fl)
    enddo
    if (N_FL_eff == 1) nfm(2) = nfm(1)
#if defined(ALF_LA_ONEMKL)
    if (ab_on) then
       call ab_check(alfsb_scale(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, size(cbuf,1), ab_pG, ab_pBs, ab_pCb), 'scale')
    else
#endif
    ! HIP scales inside the fused hk_blk_end kernel below
    call k_blk_scale(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, size(G_d,3), size(cbuf,1), G_d, bsd, cbuf)
#if defined(ALF_LA_ONEMKL)
    endif
#endif
    upd_cnt(4) = upd_cnt(4) + 1
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       if (jc(nf) > 0) then
          call blk_flush(nf, fl, .false.)
       endif
       do a = 1, b
          bidx(bs_h(a,fl),nf) = 0
       enddo
    enddo
    vmin = min(blk_v1, blk_v1 + blk_dv*(b-1)); vmax = max(blk_v1, blk_v1 + blk_dv*(b-1))
#if defined(ALF_LA_ONEMKL)
    if (ab_on) then
       call ab_up_z(offp(ab_pNs, 16_int64*((vmin-1) + int(size(nsigma_d,1),int64)*(t-1))), nsigma_d(vmin,t), vmax-vmin+1)
       ab_pending = .true.          ! drained by the next blk_begin, or by the flush / sync entry points at the end of the slice
    else
#endif
    !$omp target update to(nsigma_d(vmin:vmax,t))
#if defined(ALF_LA_ONEMKL)
    endif
#endif
    upd_cnt(6) = upd_cnt(6) + 1
    blk_open = .false.; blk_cnt = 0
  end subroutine blk_end

#if defined(ALF_LA_ONEMKL)
!> block end of the fused path (sycl_blkfuse >= 1): same operations as blk_end + ab_flush_dev, packed into 5-6 submissions
  Subroutine blk_end_fuse(t)
    Implicit none
    Integer, intent(in) :: t
    Integer :: fl, nf, k, b, m, vmin, vmax, nfm(2), kk(2), kmax, nsn, ldc, vn, b2, a, v, nfx
    Logical :: pfnow
    Integer (int64) :: sG, sX, sS2
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), cmone = (-1.d0,0.d0)
    Type (c_ptr) :: pbS, pcb, pinv, pf_other
    Logical :: both
    b = blk_b
    ldc = size(cbuf,1)
    kk = 0; nfm = 1
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl); nfm(fl) = nf
       k = jc(nf)
       cbp(1:b,fl) = zab_h(1:b,1,fl)
       cbp(nd+1:nd+b,fl) = zab_h(1:b,2,fl)
       bsp(1:nd,fl) = 0
       if (k > 0) then
          bsp(1:k,fl) = S_h(1:k,nf)
          do m = 1, k
             cbp(2*nd+(m-1)*k+1:2*nd+m*k,fl) = M_h(1:k,m,nf)
          enddo
          kk(fl) = k
          if (k == 1 .and. nd >= 2) then          ! k = 1: flush as k = 2 with a zero row / column (see blk_flush)
             bsp(2,fl) = S_h(1,nf)
             cbp(2*nd+1:2*nd+4,fl) = czero_c
             cbp(2*nd+1,fl) = M_h(1,1,nf)
             kk(fl) = 2
          endif
       endif
    enddo
    if (N_FL_eff == 1) nfm(2) = nfm(1)
    vmin = min(blk_v1, blk_v1 + blk_dv*(b-1)); vmax = max(blk_v1, blk_v1 + blk_dv*(b-1))
    nsn = vmax - vmin + 1
    nsp(1:nsn) = nsigma_d(vmin:vmax,t)
    pbS = offp(ab_pPk, 16_int64*(2*ldc + nd))
    ! prefetch of the next block: vertices vn, vn + dv, ... (same slice) with sites disjoint from this block's
    pfnow = .false.
    pf_other = ab_pBsB
    if (c_associated(ab_pBsCur, ab_pBsB)) pf_other = ab_pBs
    if (ab_pf) then
       vn = blk_v1 + blk_dv*b
       if ((blk_dv > 0 .and. vn <= blk_nlast) .or. (blk_dv < 0 .and. vn >= blk_nlast)) then
          b2 = min(nd, abs(blk_nlast - vn) + 1)
          bsnp = 0
          pfnow = .true.
          do fl = 1, N_FL_eff
             nfx = Calc_Fl_map(fl)
             do a = 1, b2
                v = vn + blk_dv*(a-1)
                bsnp(a,fl) = Op_V(v,nfx)%P(1)
                if (bidx(bsnp(a,fl),nfx) /= 0) pfnow = .false.   ! site of the current block: no prefetch
             enddo
          enddo
       endif
    endif
    if (ab_fuse == 5) then
       do fl = 1, N_FL_eff
          invp(1:Ndim,fl) = bidx(1:Ndim,nfm(fl))
       enddo
       if (N_FL_eff == 1) invp(1:Ndim,2) = 0
    endif
    call ab_check(alfsb_copy(ab_pPk, ab_hpk, 16_c_int64_t*ab_npk), 'copy pack')
    kmax = maxval(kk)
    sG = int(Ndim,int64)*Ndim; sX = int(size(X_d,1),int64)*size(X_d,2); sS2 = int(Ndim,int64)*Ndim
    if (ab_fuse == 5) then
       pinv = offp(ab_pPk, 16_int64*(2*ldc + 3*nd))
       if (kmax > 0) then
          call ab_check(alfsb_flush12r(N_FL_eff, nfm(1), nfm(2), kk(1), kk(2), kmax, Ndim, Ndim, nd, ldc, ab_pG, sG, ab_pX, sX, pbS, &
               ab_pPk, ab_pS, sS2, ab_pSl, pinv), 'flush12r')
       endif
       if (pfnow) then
          call ab_check(alfsb_gather2(N_FL_eff, nfm(1), nfm(2), kk(1), kk(2), Ndim, b2, nd, ab_ph, pf_other, offp(ab_pPk, 16_int64*(2*ldc + 2*nd)), &
               ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'gather2')
          pf_valid = .true.; pf_v1 = vn; pf_dv = blk_dv; pf_b = b2; pf_pbs = pf_other
          pfnow = .false.
       endif
       call ab_check(alfsb_scale_ns2(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, ldc, ab_pG, ab_pBsCur, ab_pPk, nsn, offp(ab_pPk, 16_int64*2*ldc), &
            offp(ab_pNs, 16_int64*((vmin-1) + int(size(nsigma_d,1),int64)*(t-1))), pinv), 'scale_ns2')
       do fl = 1, N_FL_eff
          if (kk(fl) == 0) cycle
          call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk(fl), -1.d0, 0.d0, offp(ab_pX, 16_int64*sX*(nfm(fl)-1)), Ndim, &
               offp(ab_pS, 16_int64*sS2*(fl-1)), Ndim, 1.d0, 0.d0, offp(ab_pG, 16_int64*sG*(nfm(fl)-1)), Ndim), 'gemm2')
       enddo
    else
    call ab_check(alfsb_scale_ns(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, ldc, ab_pG, ab_pBsCur, ab_pPk, nsn, offp(ab_pPk, 16_int64*2*ldc), &
         offp(ab_pNs, 16_int64*((vmin-1) + int(size(nsigma_d,1),int64)*(t-1)))), 'scale_ns')
    if (kmax == 0 .and. pfnow) then
       call ab_check(alfsb_gather2(N_FL_eff, nfm(1), nfm(2), 0, 0, Ndim, b2, nd, ab_ph, pf_other, offp(ab_pPk, 16_int64*(2*ldc + 2*nd)), &
            ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'gather2')
       pf_valid = .true.; pf_v1 = vn; pf_dv = blk_dv; pf_b = b2; pf_pbs = pf_other
    endif
    if (kmax > 0) then
       if (ab_fuse >= 2) then
          ! flush gathers + first GEMM (own kernel) of both flavours; S2 of flavour fl in scr_c(:,:,fl), X in X_d(:,:,nf)
          call ab_check(alfsb_flush12(N_FL_eff, nfm(1), nfm(2), kk(1), kk(2), kmax, Ndim, Ndim, nd, ldc, ab_pG, sG, ab_pX, sX, pbS, &
               ab_pPk, ab_pS, sS2, ab_pSl), 'flush12')
          if (pfnow) then
             call ab_check(alfsb_gather2(N_FL_eff, nfm(1), nfm(2), kk(1), kk(2), Ndim, b2, nd, ab_ph, pf_other, offp(ab_pPk, 16_int64*(2*ldc + 2*nd)), &
                  ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'gather2')
             pf_valid = .true.; pf_v1 = vn; pf_dv = blk_dv; pf_b = b2; pf_pbs = pf_other
             pfnow = .false.
          endif
          both = (N_FL_eff == 2 .and. kk(1) > 0 .and. kk(2) > 0 .and. nfm(1) == 1 .and. nfm(2) == 2)
          if (ab_fuse == 4) then
             call ab_check(alfsb_rank2(N_FL_eff, nfm(1), nfm(2), kk(1), kk(2), Ndim, ab_pG, sG, ab_pX, sX, ab_pS, sS2), 'rank2')
          elseif (ab_fuse == 3 .and. both) then
             call ab_check(alfsb_gemm_w(1, 2, 0, 1, Ndim, Ndim, kmax, -1.d0, 0.d0, ab_pX, Ndim, sX, ab_pS, Ndim, sS2, 1.d0, 0.d0, &
                  ab_pG, Ndim, sG), 'gemm2 batch')
          else
             do fl = 1, N_FL_eff
                if (kk(fl) == 0) cycle
                call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk(fl), -1.d0, 0.d0, offp(ab_pX, 16_int64*sX*(nfm(fl)-1)), Ndim, &
                     offp(ab_pS, 16_int64*sS2*(fl-1)), Ndim, 1.d0, 0.d0, offp(ab_pG, 16_int64*sG*(nfm(fl)-1)), Ndim), 'gemm2')
             enddo
          endif
       else
          do fl = 1, N_FL_eff
             if (kk(fl) == 0) cycle
             call ab_flush_dev_pk(nfm(fl), fl, kk(fl), ldc)
          enddo
       endif
    endif
    endif
    do fl = 1, N_FL_eff
       nf = nfm(fl)
       if (jc(nf) > 0) then
          k = jc(nf)
          n_flush(3) = n_flush(3) + 1; n_flush(2) = n_flush(2) + 1
          upd_cnt(4) = upd_cnt(4) + 3
          do m = 1, k
             slot_h(S_h(m,nf),nf) = 0
             S_h(m,nf) = 0
          enddo
          M_h(1:k,1:k,nf) = czero_c
          jc(nf) = 0
       endif
       do m = 1, b
          bidx(bs_h(m,fl),nf) = 0
       enddo
    enddo
    upd_cnt(4) = upd_cnt(4) + 1
    ab_pending = .true.
    upd_cnt(6) = upd_cnt(6) + 1
    blk_open = .false.; blk_cnt = 0
  end subroutine blk_end_fuse

!> level 1: the unfused flush sequence of one flavour (fgather, GEMM 1, GEMM 2 of oneMKL) on the packed block-end data
  Subroutine ab_flush_dev_pk(nf, fl, kk, ldc)
    Integer, intent(in) :: nf, fl, kk, ldc
    Integer (int64) :: oG, oX, oS2, oC, oB
    oG  = 16_int64*size(G_d,1)*size(G_d,2)*(nf-1)
    oX  = 16_int64*size(X_d,1)*size(X_d,2)*(nf-1)
    oS2 = 16_int64*size(scr_c,1)*size(scr_c,2)
    oC  = 16_int64*(2*nd + int(ldc,int64)*(fl-1))
    oB  = 16_int64*(2*ldc + nd) + 4_int64*nd*(fl-1)
    call ab_check(alfsb_fgather(offp(ab_pG,oG), Ndim, Ndim, offp(ab_pPk,oB), kk, nf, offp(ab_pX,oX), ab_pS, ab_pSl), 'fgather')
    call ab_check(alfsb_gemm(0, 1, Ndim, kk, kk, 1.d0, 0.d0, ab_pS, Ndim, offp(ab_pPk,oC), kk, 0.d0, 0.d0, offp(ab_pS,oS2), Ndim), 'gemm1')
    call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk, -1.d0, 0.d0, offp(ab_pX,oX), Ndim, offp(ab_pS,oS2), Ndim, 1.d0, 0.d0, &
         offp(ab_pG,oG), Ndim), 'gemm2')
  end subroutine ab_flush_dev_pk
#endif

#if defined(ALF_LA_ONEMKL)
!> the device sequence of blk_flush on the SYCL queue: same kernel, same two GEMMs (shapes, ops, scalars, leading dimensions)
  Subroutine ab_flush_dev(nf, fl, kk)
    Integer, intent(in) :: nf, fl, kk
    Integer (int64) :: oG, oX, oS2, oC, oB
    oG  = 16_int64*size(G_d,1)*size(G_d,2)*(nf-1)
    oX  = 16_int64*size(X_d,1)*size(X_d,2)*(nf-1)
    oS2 = 16_int64*size(scr_c,1)*size(scr_c,2)
    oC  = 16_int64*(2*nd + int(size(cbuf,1),int64)*(fl-1))
    oB  = 4_int64*size(bS_d,1)*(fl-1)
    call ab_check(alfsb_fgather(offp(ab_pG,oG), Ndim, Ndim, offp(ab_pBS2,oB), kk, nf, offp(ab_pX,oX), ab_pS, ab_pSl), 'fgather')
    call ab_check(alfsb_gemm(0, 1, Ndim, kk, kk, 1.d0, 0.d0, ab_pS, Ndim, offp(ab_pCb,oC), kk, 0.d0, 0.d0, offp(ab_pS,oS2), Ndim), 'gemm1')
    call ab_check(alfsb_gemm(0, 1, Ndim, Ndim, kk, -1.d0, 0.d0, offp(ab_pX,oX), Ndim, offp(ab_pS,oS2), Ndim, 1.d0, 0.d0, &
         offp(ab_pG,oG), Ndim), 'gemm2')
  end subroutine ab_flush_dev
#endif

!> flush from the already uploaded S and packed M (bS_d, cbuf): same device sequence as gpu_lr_flush, no further uploads
  Subroutine blk_flush(nf, fl, gathered)
    Implicit none
    Integer, intent(in) :: nf, fl
    Logical, intent(in) :: gathered       ! gathers (X, scr 1) already done by hk_blk_end
    Integer :: k, m, kk
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), cmone = (-1.d0,0.d0), czero = (0.d0,0.d0)
    k = jc(nf)
    kk = k
    if (k == 1 .and. nd >= 2) kk = 2
    n_flush(3) = n_flush(3) + 1; n_flush(2) = n_flush(2) + 1
#if defined(ALF_LA_ONEMKL)
    if (ab_on) then
       call ab_flush_dev(nf, fl, kk)
    else
#endif
    if (.not. gathered) call k_sub_flush_gather(G_d(1,1,nf), Ndim, Ndim, bS_d(1,fl), kk, nf, X_d(1,1,nf), scr_c(1,1,1), slot_d, size(slot_d,2))
    call la_zgemm('N', 'T', Ndim, kk, kk, cone, scr_c(1,1,1), Ndim, cbuf(2*nd+1,fl), kk, czero, scr_c(1,1,2), Ndim)
    call la_zgemm('N', 'T', Ndim, Ndim, kk, cmone, X_d(1,1,nf), Ndim, scr_c(1,1,2), Ndim, cone, G_d(1,1,nf), Ndim)
#if defined(ALF_LA_ONEMKL)
    endif
#endif
    upd_cnt(4) = upd_cnt(4) + 3
    do m = 1, k
       slot_h(S_h(m,nf),nf) = 0
       S_h(m,nf) = 0
    enddo
    M_h(1:k,1:k,nf) = czero
    jc(nf) = 0
  end subroutine blk_flush

!> vertex n of the sequence n, n + dv, ... up to nlast, slice t: opens a block if none is open; dv = +1 (WRAPGRUP):
!> the wrap of vertex n (old field) is applied to the host copy before the proposal
  Subroutine gpu_lr_blk_enter(n, nlast, dv, t, wrap_first)
    Implicit none
    Integer, intent(in) :: n, nlast, dv, t
    Logical, intent(in) :: wrap_first
    Integer :: b, fl, nf
#if defined(ALF_LA_ONEMKL)
    blk_nlast = nlast                     ! last vertex of the sequence: the prefetch (sycl_blkpf) needs the next block's extent
#endif
    if (.not. blk_open) then
       b = min(nd, abs(nlast - n) + 1)
       call up_tic(UP_SB_BEGIN)
       call blk_begin(n, dv, b)
       call up_toc(UP_SB_BEGIN)
    endif
    blk_a = abs(n - blk_v1) + 1
    if (wrap_first) call blk_wrap_vertex(n, t, 1)
  end subroutine gpu_lr_blk_enter

!> end of the vertex: WRAPGRDO applies the wrap after the update (final field); closes the block when it is complete
  Subroutine gpu_lr_blk_leave(n, t, wrap_after)
    Implicit none
    Integer, intent(in) :: n, t
    Logical, intent(in) :: wrap_after
    if (wrap_after) call blk_wrap_vertex(n, t, -1)
    blk_cnt = blk_cnt + 1
    if (blk_cnt >= blk_b) then
       call up_tic(UP_SB_END)
       call blk_end(t)
       call up_toc(UP_SB_END)
    endif
  end subroutine gpu_lr_blk_leave

  Subroutine blk_wrap_vertex(n, t, dir)
    Implicit none
    Integer, intent(in) :: n, t, dir
    Integer :: fl, nf, a
    Complex (Kind=Kind(0.d0)) :: za, zb
    a = blk_a
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       call wrap_factors(nf, n, t, dir, za, zb)
       Gb(a,1:blk_b,fl) = za * Gb(a,1:blk_b,fl)
       Gb(1:blk_b,a,fl) = zb * Gb(1:blk_b,a,fl)
       zab_h(a,1,fl) = za; zab_h(a,2,fl) = zb
       call scale_M(nf, bs_h(a,fl), za, zb)
    enddo
  end subroutine blk_wrap_vertex

!> G(p,p) of the current G from the host block (submatrix, block mode): p = bs_h(blk_a, fl)
  Subroutine blk_gpp(nf, nf_eff, p, gpp)
    Implicit none
    Integer, intent(in) :: nf, nf_eff, p
    Complex (Kind=Kind(0.d0)), intent(out) :: gpp
    Integer :: k, a, m, i, ap, bm
    Complex (Kind=Kind(0.d0)) :: s
    k = jc(nf)
    ap = blk_a
    gpp = Gb(ap,ap,nf_eff)
    prop_p(nf) = p; prop_k(nf) = k
    if (k == 0) return
    i = slot_h(p,nf)
    do a = 1, k
       s = czero_c
       do m = 1, k
          bm = bidx(S_h(m,nf),nf)
          s = s - M_h(a,m,nf) * Gb(bm,ap,nf_eff)
       enddo
       if (i /= 0) s = s + M_h(a,i,nf)
       W_h(a,nf) = s
       grow_h(a,nf) = Gb(ap,bidx(S_h(a,nf),nf),nf_eff)
    enddo
    s = czero_c
    do a = 1, k
       s = s + grow_h(a,nf) * W_h(a,nf)
    enddo
    gpp = gpp - s
  end subroutine blk_gpp

end Module gpu_lowrank_mod
#endif
