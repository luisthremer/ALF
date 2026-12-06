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
!> in one launch, gpu_lr_step_*), block mode and, if the backend fills the blk_* entries of the kernel table
!> (accel_kernels_mod; provisional, moved as is by ticket #35), the backend's own sequence of a block.
!--------------------------------------------------------------------
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module gpu_lowrank_mod

  Use iso_fortran_env, only: output_unit, error_unit, int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Files_mod, only: str_to_upper
  Use Hamiltonian_main, only: Ndim, N_FL, N_FL_eff, Calc_Fl_map, Op_V, nsigma
  Use accel_config_mod, only: Accel_get_str, Accel_declare_flag, Accel_declare_number, Accel_get_int, Accel_get_log, ACCEL_STABLE, &
       &                       ACCEL_EXPERIMENTAL
  Use debug_config_mod, only: Debug_is
  Use lowrank_update_mod, only: Lowrank_current_N_delay, Lowrank_device_auto_std
  Use accel_kernels_mod, only: kn_blk_setup, kn_blk_begin, kn_blk_end, kn_blk_drain, kn_blk_report, kn_blk_gather, &
       &                       kn_blk_scale, kn_dly_gpp, kn_dly_wrap, kn_sub_flush_gather
  Use linalg_mod, only: la_zgemm
  Use gpu_uprof_mod, only: up_tic, up_toc, UP_SB_BEGIN, UP_SB_END, UP_SB_FLUSH
  Use device_memory_mod, only: Dev_map_lowrank, Dev_map_lowrank_fuse, Dev_map_lowrank_blk, Dev_map_lowrank_gen, &
       &                       Dev_unmap_lowrank, Dev_unmap_lowrank_blk, Dev_unmap_lowrank_gen, Dev_map_lowrank_vs, &
       &                       Dev_unmap_lowrank_vs, bvs, g_d, nsigma_d, scr_c, v_exp, &
       &                       v_meta, v_type, v_nmax, X_d, Y_d, gbuf, res2, S_d, M_d, slot_d, M_pk, gbd, cbuf, bsd, bS_d, &
       &                       bsd2, pk_d, gp_d, gb_d, gw_d, gt_d, Sync_to_device, Sync_to_host, Sync_to_host_r, &
       &                       Sync_to_device_i, Sync_to_device_zic
  Use gpu_state_mod, only: info_line, upd_cnt, v_nd
  Use gpu_wrap_mod, only: gpu_Vop_wrap, k_nd_rows

  Implicit none

  Private
  Public :: gpu_lr_mode, gpu_lr_init, gpu_lr_finalize, gpu_lr_site_ok, gpu_lr_pending, gpu_lr_flush_all, gpu_lr_flush
  Public :: gpu_lr_wrap, gpu_lr_gpp, gpu_lr_accept
  Public :: gpu_lr_blockmode, gpu_lr_blk_enter, gpu_lr_blk_leave
  Public :: gpu_lr_fast, gpu_lr_step_up, gpu_lr_step_down, gpu_lr_defer, gpu_lr_commit, gpu_lr_sync
  Public :: gpu_lr_gen_ok, gpu_lr_gen_wrap, gpu_lr_gen_block, gpu_lr_gen_accept
  Public :: Lr_declare_settings

  Integer, parameter :: LR_STD = 0, LR_DELAYED = 1, LR_SUBMATRIX = 2
  Complex (Kind=Kind(0.d0)), parameter :: czero_c = (0.d0,0.d0)

  Logical, Save :: inited = .false.
  Integer, Save :: mode = LR_STD, nd = 0, ndim_ = 0, nfl_ = 0
  Integer, Save :: n_flush(3) = 0       ! flushes: capacity, forced (N>1 vertex or slice end), total
  Integer(int64), Save :: n_acc = 0, n_prop = 0

  ! per flavour (index nf of G_d)
  Integer, Allocatable, Save :: jc(:)                          ! pending columns (delayed) / pending sites k (submatrix)
  Integer, Allocatable, Save :: S_h(:,:), slot_h(:,:)          ! (nd, N_FL), (Ndim, N_FL) host
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: M_h(:,:,:)   ! (nd, nd, N_FL) host
  ! ---- fast path (all flavours in one launch, no host->device transfer per accept) ----
  Logical, Save :: fast = .false., stepped = .false.
  Integer, Save :: gs = 0                                      ! gbuf stride per flavour (2 nd + 1)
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
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: Gb(:,:,:), zab_h(:,:,:)
  Integer, Allocatable, Save :: bidx(:,:), bs_h(:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: W_h(:,:), grow_h(:,:)   ! cached proposal data (nd, N_FL) host, per flavour
  Integer, Allocatable, Save :: prop_p(:), prop_k(:)          ! site and pending count of the cached proposal, per flavour
  ! the backend's own block sequence (kernel table blk_*, set at the first block): on, last vertex of the sequence,
  ! site of every vertex (vsite(v,nf) = Op_V(v,nf)%P(1), 0 for an operator without sites)
  Logical, Save :: blk_ext = .false.
  Integer, Save :: blk_nlast = 0
  Integer, Allocatable, Save :: vsite(:,:)
  ! gpu_blk_fuse (experimental, default off; read at the first block): the generic block path with fewer host waits per block
  ! (one upload at the block end), same device arithmetic. Not used by a backend's own block sequence (blk_ext).
  Logical, Save :: bfuse = .false.
  ! P2.6.1 general vertices (delayed): sites, block and W of one flavour, device + host
  Logical, Save :: gen_mapped = .false.

Contains

!--------------------------------------------------------------------
!> @brief Declares the settings of this module: gpu_blk_fuse (experimental, default off), the generic block path
!> (submatrix block mode without a backend block sequence) with regrouped uploads and launches; results unchanged.
  Subroutine Lr_declare_settings()
    Implicit none
    Call Accel_declare_flag('gpu_blk_fuse', .false., ACCEL_EXPERIMENTAL)
  end Subroutine Lr_declare_settings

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
    else
       allocate( X_d(Ndim,nd,N_FL), Y_d(1,1,1) )     ! X_d holds G0(:,S) in the flush
       X_d = cmplx(0.d0,0.d0,kind(0.d0)); Y_d = X_d(1,1,1)
    endif
    call Dev_map_lowrank(mode == LR_DELAYED)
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
    if (blk_ext) then
       call kn_blk_report(line)             ! every queued block operation done; the backend's line
       if (len_trim(line) > 0) call info_line(trim(line))
    endif
    if (mode /= LR_STD) then
       write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') 'GPU low-rank update counts: proposals ', n_prop, ', accepted ', n_acc, &
            & ', fused steps ', n_fused, ', blocks ', n_blocks, ', flushes ', n_flush(3), ' (capacity ', n_flush(1), ', forced ', n_flush(2)
       call info_line(trim(line)//')')
       call Dev_unmap_lowrank(mode == LR_DELAYED)
       if (allocated(Gb)) then
          if (allocated(bvs)) then
             call Dev_unmap_lowrank_vs()
             deallocate(bvs)
          endif
          call Dev_unmap_lowrank_blk()
          deallocate( Gb, bidx, bs_h, zab_h, bsd, bS_d, gbd, cbuf )
       endif
       deallocate( jc, S_h, slot_h, M_h, W_h, grow_h, prop_p, prop_k, gbuf, res2, S_d, M_d, X_d, Y_d, slot_d, M_pk )
       if (gen_mapped) then
          call Dev_unmap_lowrank_gen()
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
    call Dev_map_lowrank_gen()
    gen_mapped = .true.
  end subroutine gen_map

!> P2.6.1: gb(a,b) = G(P(a),P(b)) of G = G0 - X Y^T, a, b = 1..r: one kernel, one D->H of r*r elements
  Subroutine gpu_lr_gen_block(nf, n, r, gb)
    Implicit none
    Integer, intent(in) :: nf, n, r
    Complex (Kind=Kind(0.d0)), intent(out) :: gb(r,r)
    call gen_map()
    gp_d(1:r) = Op_V(n,nf)%P(1:r)
    call Sync_to_device_i('vertex sites (delayed)', r, gp_d(1))
    call k_gen_block(G_d(1,1,nf), X_d(1,1,nf), Y_d(1,1,nf), Ndim, nd, jc(nf), r, gp_d, gb_d)
    call Sync_to_host('vertex block of G (delayed)', (r*r), gb_d(1))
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
    call Sync_to_device_i('vertex accept factors (delayed)', r, gp_d(1))
    call Sync_to_device('vertex accept factors (delayed)', (r*r), gw_d(1))
    call Sync_to_device('vertex accept factors (delayed)', (r*r), gt_d(1))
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
    if (associated(kn_dly_wrap)) then
       call kn_dly_wrap(G, X, Y, ld, nd_, jcnt, n, t, dir, r, eo, nt, nsigma_d, size(nsigma_d,1), V_exp)
       return
    endif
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
    if (associated(kn_dly_gpp)) then
       call kn_dly_gpp(G, X, Y, ld, jcnt, p, res)
       return
    endif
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
    !$omp target teams distribute parallel do map(OMP_DEV_ALLOC: G, S, buf)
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
    if (associated(kn_sub_flush_gather)) then
       call kn_sub_flush_gather(G, ld, nrow, S, k, nf, C, Qt, slot, ld)
       return
    endif
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: G, S, C, Qt, slot)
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
    if (blk_ext) call kn_blk_drain()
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
       call Sync_to_device_i('low-rank sites S', k, S_d(1))
       do m = 1, k
          M_pk((m-1)*k+1:m*k) = M_h(1:k,m,nf)
       enddo
       call Sync_to_device('low-rank matrix M', (k*k), M_pk(1))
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
    if (blk_ext) call kn_blk_drain()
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
          call Sync_to_host_r('low-rank ratio', size(res2), res2)
          upd_cnt(5) = upd_cnt(5) + 1
          gpp = cmplx(res2(1), res2(2), kind(0.d0))
          return
       endif
       k = jc(nf)
       S_d(1:k) = S_h(1:k,nf)
       if (k > 0) then
          call Sync_to_device_i('low-rank sites S', k, S_d(1))
       endif
       call k_sub_gather(G_d(1,1,nf), Ndim, S_d, k, nd, p, gbuf)
       upd_cnt(5) = upd_cnt(5) + 1
       call Sync_to_host('low-rank gather of G', (2*nd+1), gbuf(1))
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
    !$omp target teams distribute parallel do collapse(2) private(nf, r, eo, sl, base, dp, dk, sp, za, zb, gv) &
    !$omp&   map(OMP_DEV_ALLOC: Gk, gb, slot, nsig, vexp)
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
    call Sync_to_host('low-rank gather of G', (nfl*gs_), gb(1))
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
    !$omp target teams distribute parallel do collapse(2) private(nf, pn, rw, sl, slrw, base, dp, dk, za, zb) &
    !$omp&   map(OMP_DEV_ALLOC: Gk, gb, slot, nsig)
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
    call Sync_to_host('low-rank gather of G', (nfl*gs_), gb(1))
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
    !$omp target teams distribute parallel do collapse(2) private(nf, rw, dp, dk, za, zb) &
    !$omp&   map(OMP_DEV_ALLOC: Gk, slot, nsig)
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
    call Sync_to_host('low-rank gather of G', ((nfl-1)*gs_+1), gbuf(1))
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
    call Sync_to_host('low-rank gather of G', ((nfl-1)*gs_+1), gbuf(1))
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



  Subroutine blk_alloc()
    Implicit none
    Character (len=256) :: line
    Integer :: nf, v
    if (allocated(Gb)) return
    allocate( Gb(nd,nd,2), bidx(Ndim,N_FL), bs_h(nd,2), zab_h(nd,2,2) )
    allocate( bsd(nd,2), bS_d(nd,2), gbd(nd,nd,2), cbuf(2*nd+nd*nd,2) )
    bidx = 0; bs_h = 0; Gb = czero_c; zab_h = czero_c
    bsd = 0; bS_d = 0; gbd = czero_c; cbuf = czero_c
    call Dev_map_lowrank_blk()
    bfuse = Accel_get_log('gpu_blk_fuse')
    if (associated(kn_blk_setup)) then         ! the backend's own block sequence (kernel table)
       blk_ext = kn_blk_setup(nd, Ndim, line)
       call info_line(trim(line))
       if (blk_ext) then
          allocate(vsite(size(Op_V,1), N_FL))
          vsite = 0
          do nf = 1, N_FL
             do v = 1, size(Op_V,1)
                if (Op_V(v,nf)%N > 0) vsite(v,nf) = Op_V(v,nf)%P(1)
             enddo
          enddo
       endif
    endif
    if (bfuse .and. .not. blk_ext) then
       call info_line('GPU block path: gpu_blk_fuse on (regrouped uploads and launches)')
       if (.not. associated(kn_blk_gather)) then     ! site table on the device once: blk_begin uploads no sites
          allocate(bvs(size(Op_V,1), N_FL))
          bvs = 0
          do nf = 1, N_FL
             do v = 1, size(Op_V,1)
                if (Op_V(v,nf)%N > 0) bvs(v,nf) = Op_V(v,nf)%P(1)
             enddo
          enddo
          call Dev_map_lowrank_vs()
       endif
    endif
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
    if (associated(kn_blk_gather)) then
       call kn_blk_gather(nfl, nfa, nfb, ld, b, nd_, Gk, bsk, gbk)
       return
    endif
    !$omp target teams distribute parallel do collapse(3) private(nf) map(OMP_DEV_ALLOC: gbk, bsk, Gk)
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

!> k_blk_gather_vs (gpu_blk_fuse): k_blk_gather with the sites read from the device table vsk (site of vertex v, flavour nf),
!> v = v1 + dv*(a-1); writes the block sites bsk(1:b,fl) (0 for b < a <= nd_) as the host upload of blk_begin would, so no
!> host -> device copy is needed at the block begin.
  Subroutine k_blk_gather_vs(nfl, nfa, nfb, ld, b, nd_, nfg, nv, nfv, v1, dv, gbk, bsk, vsk, Gk)
    Implicit none
    Integer, intent(in) :: nfl, nfa, nfb, ld, b, nd_, nfg, nv, nfv, v1, dv
    Complex (Kind=Kind(0.d0)), intent(inout) :: gbk(nd_,nd_,2), Gk(ld,ld,nfg)
    Integer, intent(inout) :: bsk(nd_,2)
    Integer, intent(in) :: vsk(nv,nfv)
    Integer :: fl, a, c, nf, sa, sc
    !$omp target teams distribute parallel do collapse(3) private(nf, sa, sc) map(OMP_DEV_ALLOC: gbk, bsk, vsk, Gk)
    do fl = 1, nfl
       do c = 1, b
          do a = 1, nd_
             nf = nfa
             if (fl == 2) nf = nfb
             if (a <= b) then
                sa = vsk(v1 + dv*(a-1), nf)
                sc = vsk(v1 + dv*(c-1), nf)
                gbk(a,c,fl) = Gk(sa,sc,nf)
                if (c == 1) bsk(a,fl) = sa
             elseif (c == 1) then
                bsk(a,fl) = 0
             endif
          enddo
       enddo
    enddo
  end subroutine k_blk_gather_vs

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
    if (associated(kn_blk_scale)) then
       call kn_blk_scale(nfl, nfa, nfb, ld, b, nd_, ldc, Gk, bsk, cbk)
       return
    endif
    !$omp target teams distribute parallel do collapse(3) private(nf, sa, c, cj, v) map(OMP_DEV_ALLOC: Gk, bsk, cbk)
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

!> k_blk_flush_gather (gpu_blk_fuse): the flush gathers of k_sub_flush_gather for both flavours of a block in ONE launch,
!> C = X(:,1:kk,nf) = G(:,S), Qt = e_S - G(S,:)^T, slot(S,nf) = 0, with S = bsk(1:kk(fl),fl), nf = nfa (fl = 1), nfb (fl = 2);
!> Qt of flavour fl goes to columns (fl-1)*nd_+1 .. of Qk(:,:,1) (2*nd_ <= ld). Every element gets the same expression as in
!> k_sub_flush_gather; kkb = 0 (one flavour or nothing pending) skips flavour 2.
  Subroutine k_blk_flush_gather(nfa, nfb, ld, nd_, nfg, nfx, nfs, kka, kkb, Gk, bsk, Xk, Qk, slot)
    Implicit none
    Integer, intent(in) :: nfa, nfb, ld, nd_, nfg, nfx, nfs, kka, kkb
    Complex (Kind=Kind(0.d0)), intent(in) :: Gk(ld,ld,nfg)
    Integer, intent(in) :: bsk(nd_,2)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Xk(ld,nd_,nfx), Qk(ld,ld,2)
    Integer, intent(inout) :: slot(ld,nfs)
    Integer :: fl, m, i, nf, kk, s, mq
    !$omp target teams distribute parallel do collapse(3) private(nf, kk, s, mq) map(OMP_DEV_ALLOC: Gk, bsk, Xk, Qk, slot)
    do fl = 1, 2
       do m = 1, max(kka, kkb)
          do i = 1, ld
             nf = nfa; kk = kka
             if (fl == 2) then
                nf = nfb; kk = kkb
             endif
             if (m <= kk) then
                s = bsk(m,fl)
                mq = (fl-1)*nd_ + m
                Xk(i,m,nf) = Gk(i,s,nf)
                Qk(i,mq,1) = - Gk(s,i,nf)
                if (i == s) then
                   Qk(i,mq,1) = Qk(i,mq,1) + 1.d0
                   slot(i,nf) = 0
                endif
             endif
          enddo
       enddo
    enddo
  end subroutine k_blk_flush_gather

!> open a block at vertex v1 (v1, v1 + dv, ...), b vertices
  Subroutine blk_begin(v1, dv, b)
    Implicit none
    Integer, intent(in) :: v1, dv, b
    Integer :: fl, nf, a, v, nfm(2)
    call blk_alloc()
    blk_open = .true.; blk_v1 = v1; blk_dv = dv; blk_b = b; blk_cnt = 0
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl); nfm(fl) = nf
       if (.not. allocated(bvs)) bsd(1:nd,fl) = 0       ! gpu_blk_fuse: bsd is written by k_blk_gather_vs on the device
       do a = 1, b
          v = v1 + dv*(a-1)
          bs_h(a,fl) = Op_V(v,nf)%P(1)
          if (.not. allocated(bvs)) bsd(a,fl) = bs_h(a,fl)
          bidx(bs_h(a,fl),nf) = a
       enddo
       zab_h(1:nd,1:2,fl) = (1.d0,0.d0)
    enddo
    if (N_FL_eff == 1) nfm(2) = nfm(1)
    if (blk_ext) then
       call kn_blk_begin(N_FL_eff, nfm, b, nd, v1, dv, Gb)      ! the backend's own block sequence fills Gb
    else
    if (allocated(bvs)) then                ! gpu_blk_fuse: sites from the device table, bsd written by the gather
       call k_blk_gather_vs(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, size(G_d,3), size(bvs,1), size(bvs,2), v1, dv, &
            &               gbd, bsd, bvs, G_d)
    else
       call Sync_to_device_i('block sites', size(bsd), bsd)
       call k_blk_gather(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, size(G_d,3), gbd, bsd, G_d)
    endif
    call Sync_to_host('block of G', size(gbd), gbd)
    do fl = 1, N_FL_eff
       Gb(1:b,1:b,fl) = gbd(1:b,1:b,fl)
    enddo
    endif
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
    Integer :: fl, nf, a, k, b, m, v, vmin, vmax, nfm(2), kk, kkf(2)
    Logical :: gathered
    b = blk_b
    if (blk_ext) then
       call blk_end_ext(t)
       return
    endif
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
    vmin = min(blk_v1, blk_v1 + blk_dv*(b-1)); vmax = max(blk_v1, blk_v1 + blk_dv*(b-1))
    if (bfuse) then
       ! one update instead of three: the fields of the block go up with cbuf, bS_d (no device work of the block end reads them)
       call Sync_to_device_zic('block end data', size(cbuf), cbuf, size(bS_d), bS_d, &
            &                  'fields, after the block', (vmax)-(vmin)+1, nsigma_d(vmin,t))
    else
       call Sync_to_device('block end data', size(cbuf), cbuf)
       call Sync_to_device_i('block end data', size(bS_d), bS_d)
    endif
    do fl = 1, N_FL_eff
       nfm(fl) = Calc_Fl_map(fl)
    enddo
    if (N_FL_eff == 1) nfm(2) = nfm(1)
    call k_blk_scale(N_FL_eff, nfm(1), nfm(2), Ndim, b, nd, size(G_d,3), size(cbuf,1), G_d, bsd, cbuf)
    upd_cnt(4) = upd_cnt(4) + 1
    gathered = bfuse .and. .not. associated(kn_sub_flush_gather) .and. 2*nd <= Ndim
    if (gathered) then
       ! flush gathers of both flavours in one launch; Qt of flavour fl in columns (fl-1)*nd+1.. of scr_c(:,:,1)
       kkf = 0
       do fl = 1, N_FL_eff
          kkf(fl) = jc(nfm(fl))
          if (kkf(fl) == 1 .and. nd >= 2) kkf(fl) = 2
       enddo
       if (maxval(kkf) > 0) call k_blk_flush_gather(nfm(1), nfm(2), Ndim, nd, size(G_d,3), size(X_d,3), size(slot_d,2), &
            &                                       kkf(1), kkf(2), G_d, bS_d, X_d, scr_c, slot_d)
    endif
    do fl = 1, N_FL_eff
       nf = Calc_Fl_map(fl)
       if (jc(nf) > 0) then
          call blk_flush(nf, fl, gathered)
       endif
       do a = 1, b
          bidx(bs_h(a,fl),nf) = 0
       enddo
    enddo
    if (.not. bfuse) call Sync_to_device('fields, after the block', (vmax)-(vmin)+1, nsigma_d(vmin,t))
    upd_cnt(6) = upd_cnt(6) + 1
    blk_open = .false.; blk_cnt = 0
  end subroutine blk_end

!> block end by the backend's own sequence (kernel table blk_end: scale, flush of every flavour, fields to the device),
!> then the host bookkeeping of the flush, as blk_flush does it
  Subroutine blk_end_ext(t)
    Implicit none
    Integer, intent(in) :: t
    Integer :: fl, nf, k, m, b, nfm(2)
    b = blk_b
    do fl = 1, N_FL_eff
       nfm(fl) = Calc_Fl_map(fl)
    enddo
    if (N_FL_eff == 1) nfm(2) = nfm(1)
    call kn_blk_end(t, N_FL_eff, nfm, b, nd, Ndim, blk_v1, blk_dv, blk_nlast, zab_h, jc, S_h, M_h, bidx, vsite, &
         &          size(vsite,1), N_FL)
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
    upd_cnt(6) = upd_cnt(6) + 1
    blk_open = .false.; blk_cnt = 0
  end subroutine blk_end_ext


!> flush from the already uploaded S and packed M (bS_d, cbuf): same device sequence as gpu_lr_flush, no further uploads
  Subroutine blk_flush(nf, fl, gathered)
    Implicit none
    Integer, intent(in) :: nf, fl
    Logical, intent(in) :: gathered       ! gathers (X, scr 1) already done by the caller (k_blk_flush_gather: Qt of flavour fl at column (fl-1)*nd+1)
    Integer :: k, m, kk, q
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), cmone = (-1.d0,0.d0), czero = (0.d0,0.d0)
    k = jc(nf)
    kk = k
    if (k == 1 .and. nd >= 2) kk = 2
    n_flush(3) = n_flush(3) + 1; n_flush(2) = n_flush(2) + 1
    q = 1
    if (gathered) q = (fl-1)*nd + 1
    if (.not. gathered) call k_sub_flush_gather(G_d(1,1,nf), Ndim, Ndim, bS_d(1,fl), kk, nf, X_d(1,1,nf), scr_c(1,1,1), slot_d, size(slot_d,2))
    call la_zgemm('N', 'T', Ndim, kk, kk, cone, scr_c(1,q,1), Ndim, cbuf(2*nd+1,fl), kk, czero, scr_c(1,1,2), Ndim)
    call la_zgemm('N', 'T', Ndim, Ndim, kk, cmone, X_d(1,1,nf), Ndim, scr_c(1,1,2), Ndim, cone, G_d(1,1,nf), Ndim)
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
    blk_nlast = nlast                     ! last vertex of the sequence: a backend's block sequence may prefetch the next block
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
