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
!> Device variants of the slot local_update (acceleration key Sequential_scheme; ticket #23), the default of a GPU build:
!> standard, delayed, submatrix and auto on a device-resident Green function. The host variants of the same slot are offered
!> as standard_host, delayed_host, ... (Lowrank_declare_settings with host_suffix). Compiled only with -DALF_GPU.
!>
!> The slot ops (Local_wrap, Local_ratio, Local_accept, Local_flush and the optional Local_pass) are called by the one control
!> flow of Wrapgr_mod / Upgrade2; there is no second copy of the wrap with updates. When G is host data (the variant was
!> chosen but the device path is inactive, or the host sweep of a MALA step) each op hands over to the host code
!> (Upgrade_*_host, Lowrank_*_slot). The legacy generator stays on the host. For in-memory Philox groups the first
!> wrap prepares the uniforms on the device. Fields_flip and the decision still consume them in the same order.
!>
!> Per site and flavour (nf), as before the merge:
!>   Local_wrap   the per-site wrap (Op_Wrapup/Op_Wrapdo, N_Type 1 and 2, fused kernel for N = 1, dense-block kernels for
!>                non-diagonal and type-4 operators), the low-rank modes standard / delayed / submatrix of gpu_lowrank_mod.
!>   Local_ratio  the small ratio block (Upgrade2's code, one complex element or the r x r block D->H); stores the data
!>                Local_accept needs (l_gb, l_Dl, l_Delta, l_gpp, ...).
!>   Local_accept the update of G_d (rank 1 fast path; rank r > 1 or N > 1 in Upgrade2's grouping, rk_xtri), the field value
!>                on host and device (nsigma_d, Sync_to_device); explicit_g (global tau moves, PlaceGR, MALA vertices) flushes
!>                the pending low-rank state and does the standard update.
!>   Local_flush  LOCAL_SLICE_ENTER validates a device operand supplied by walker_sync. The slice end flushes the
!>                delayed / submatrix state; LOCAL_G_SAVE / _RESTORE keep and put back G_d for Wrapgr_Random_update.
!>   Local_pass   the device vertex blocks (gpu_vxblock_mod) do a whole slice with their own proposals and decisions.
!>
!> G is device-authoritative while the sweep runs; the stabilisation (gpu_stab_mod) keeps G on the device; the sweep
!> (qmc_sweep_mod) fetches it (gpu_g_host) before each host reader of GR, and host code that writes GR calls gpu_g_host_wrote.
!>
!> Environment (debug runs): ALF_GPU_NOUPDATE=1 keeps the host variants in a GPU build; ALF_GPU_FAULT=upd|nsig injects a
!> fault into the device update, ALF_GPU_FAULT=gtau skips the G restore of a rejected multi-flip global tau move (negative controls).
!--------------------------------------------------------------------
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module gpu_update_mod
  Use accel_kernels_mod, only: kn_rk_gpp, kn_rk_accept

  Use iso_fortran_env, only: output_unit, error_unit, int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Fields_mod, only: Field_Phi, Field_Gama
  Use field_state_mod, only: local_update_t, update_counts_t
  Use Hamiltonian_main, only: calc_fl_map, ham, n_fl, n_fl_eff, n_sun, ndim, op_v, reconstruction_needed
  Use Natural_Constants, only: Eps_small
  Use device_memory_mod, only: Dev_map_gstore, Dev_map_rank, Dev_unmap_gstore, Dev_unmap_rank, g_d, nsigma_d, scr_vec, v_exp, &
       &                       v_meta, v_type, v_nmax, rk_g, rk_w, rk_c, rk_t, rk_p, G_st_d, Sync_to_device, Sync_to_host, &
       &                       Sync_to_device_i
  Use device_memory_mod, only: G_mirror_t, Dev_check_updates, Sync_skipped, residence, Dev_resident_origin, Dev_resident_proposal, &
       & local_fl_d, local_xy_d, local_factor_d, local_ratio_d, local_command_d, V_P, phase_d
  Use resident_layout_mod, only: resident_shape_t, Resident_error
  Use gpu_lowrank_mod, only: gpu_lr_pending
  Use gpu_state_mod, only: gpu_active, gpu_is_g_d, info_line, upd_cnt, v_nd
  Use debug_config_mod, only: Debug_is
  Use MyMats, only: Det
  Use gpu_wrap_mod, only: gpu_Vop_wrap
  Use accelerate_mod, only: Local_update_add, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_SWEEP_END, LOCAL_SLICE_ENTER, &
       &                    LOCAL_G_SAVE, LOCAL_G_RESTORE, LOCAL_G_COMMIT
  Use accel_config_mod, only: Accel_get_str, ACCEL_STABLE
  Use accel_coverage_mod, only: Coverage_add, COV_ASSISTED, COV_HOST, COV_DEVICE
  Use upgrade_mod, only: Upgrade_wrap_host, Upgrade_ratio_host, Upgrade_accept_host, Upgrade_flush_host
  Use lowrank_update_mod, only: Lowrank_wrap_slot, Lowrank_ratio_slot, Lowrank_accept_slot, Lowrank_flush_slot, Lowrank_scheme_name
  Use QMC_runtime_var, only: get_Nt_sequential_start, get_Nt_sequential_end
  Use gpu_lowrank_mod, only: gpu_lr_accept, gpu_lr_blk_enter, gpu_lr_blk_leave, gpu_lr_blockmode, gpu_lr_commit, &
       & gpu_lr_defer, gpu_lr_fast, gpu_lr_flush, gpu_lr_flush_all, gpu_lr_gpp, gpu_lr_mode, gpu_lr_site_ok, &
       & gpu_lr_step_down, gpu_lr_step_up, gpu_lr_wrap, gpu_lr_gen_ok, gpu_lr_gen_wrap, gpu_lr_gen_block, gpu_lr_gen_accept
  Use gpu_uprof_mod, only: up_on, up_tic, up_toc, up_sync_toc, up_report, UP_HOP, UP_SEQ
  Use gpu_update_block_mod, only: block_on, Block_slice
  Use gpu_vxb_mod, only: gpu_vxb_on, gpu_vxb_pass, gpu_vxb_finalize, gpu_vxb_coverage

  Implicit none

  Private
  Public :: gpu_g_wrap, gpu_upd_enabled, gpu_upd_coverage, gpu_g_host, gpu_g_host_wrote, gpu_upd_finalize, Gpu_local_declare_settings

  Public :: gpu_local_group_plan, gpu_group_uniforms, gpu_vertex_uniforms
  Integer(int64), public, protected :: gpu_group_uniform_count=0
  Integer(int64), public, protected :: gpu_individual_ratios=0
  Integer(int64), public, protected :: gpu_group_ratios=0, gpu_group_updates=0, gpu_group_wraps=0

  Logical, Save :: checked = .false., enabled = .false.
  Logical, Save :: fault_upd = .false., fault_nsig = .false.     ! negative controls ALF_GPU_FAULT=upd|nsig (debug runs only)
  Logical, Save :: host_known = .false., host_std = .false.   ! the scheme that takes over on host data is standard
  Logical, Save :: fault_gtau = .false.     ! negative control ALF_GPU_FAULT=gtau: a rejected multi-flip move keeps the trial G

Contains

!--------------------------------------------------------------------
!> .true. iff the device update path replaces WRAPGRUP/WRAPGRDO: GPU path active and ALF_GPU_NOUPDATE /= 1.
  Logical function gpu_upd_enabled()
    Implicit none
    if (.not. checked) then
       enabled = gpu_active
       if (enabled) then
          if (Debug_is('gpu_noupdate', '1')) then
             enabled = .false.
             call info_line('GPU update path: DISABLED by ALF_GPU_NOUPDATE=1, host WRAPGRUP/DO')
          else
             call info_line('GPU update path: ACTIVE (device wraps and local updates, host decision; G stays on the device)')
             fault_upd  = Debug_is('gpu_fault', 'upd')
             fault_nsig = Debug_is('gpu_fault', 'nsig')
             fault_gtau = Debug_is('gpu_fault', 'gtau')
          endif
       endif
       checked = .true.
    endif
    gpu_upd_enabled = enabled
  end function gpu_upd_enabled

!> Registers the device coverage of the local update (accel_coverage_mod): its form, vertex blocks (the whole vertex update,
!> decision included, on the device) or per-vertex (the accept decision is drawn on the host: a host-assisted step, listed,
!> not a host variant), or the update is the host one. Decides the vertex blocks here (gpu_vxb_on decides once).
  Subroutine gpu_upd_coverage()
    Implicit none
    if (.not. gpu_active) return
    if (gpu_upd_enabled()) then
       if (gpu_vxb_on(.true., gpu_lr_mode())) then
          call Coverage_add('Sequential_scheme', 'local update: vertex blocks', COV_DEVICE)
       else
          call Coverage_add('Sequential_scheme', 'local update: per-vertex', COV_DEVICE)
          call Coverage_add('Sequential_scheme', 'accept decision', COV_ASSISTED, &
               & 'drawn on the host, one scalar ratio per proposal from the device')
       endif
       call gpu_vxb_coverage(.true., gpu_lr_mode())     ! gpu_vxb_host: the host vertex chain (host-assisted)
    else
       call Coverage_add('Sequential_scheme', 'local update', COV_HOST, 'device update path disabled (host WRAPGRUP / WRAPGRDO)')
    endif
  end subroutine gpu_upd_coverage

!====================================================================
!  Interim copies of G (host GR <-> G_d)
!====================================================================
  !> @brief Upload only stale computed flavours before a device wrap.
  !> @details The next slot call receives G_d directly. Until the sweep has
  !> flushed its updates, no host reader may use or replace this walker.
  Subroutine gpu_g_wrap(mirror,GR,work)
    Type(local_update_t), optional, intent(inout) :: work
    Type(G_mirror_t), intent(inout) :: mirror
    Complex(Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
    Integer :: nf_eff,nf,id
    Logical :: copied
    if (gpu_lr_pending() /= 0) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    id=mirror%owner()
    do nf_eff=1,N_FL_eff
       nf=Calc_Fl_map(nf_eff)
       call mirror%to_device(id,nf,GR,'G, before the device update',copied)
       if (copied) then
          upd_cnt(7)=upd_cnt(7)+1
          upd_cnt(9)=upd_cnt(9)+16_int64*Ndim*Ndim
       endif
       call mirror%device_wrote(id,nf)
    enddo
    if (present(work)) call mirror%bind_updates(work)
  End Subroutine gpu_g_wrap

  !> @brief Fetch stale computed flavours after the real end-of-slice flush.
  Subroutine gpu_g_host(mirror,GR)
    Type(G_mirror_t), intent(inout) :: mirror
    Complex(Kind=Kind(0.d0)), intent(inout) :: GR(:,:,:)
    Integer :: id,copies
    id=mirror%owner()
    call mirror%fetch(id,gpu_lr_pending(),Calc_Fl_map,GR,'G, after the device update',copies)
    upd_cnt(8)=upd_cnt(8)+copies
    upd_cnt(9)=upd_cnt(9)+16_int64*Ndim*Ndim*copies
  End Subroutine gpu_g_host

  !> @brief Host code replaced all flavours after a host handoff.
  Subroutine gpu_g_host_wrote(mirror)
    Type(G_mirror_t), intent(inout) :: mirror
    Integer :: nf,id
    id=mirror%owner()
    do nf=1,N_FL
       call mirror%host_wrote(id,nf)
    enddo
  End Subroutine gpu_g_host_wrote

!====================================================================
!  Device kernels
!====================================================================
!> Op_Wrapup (dir = +1) / Op_Wrapdo (dir = -1), N_Type 1, of the single-site operator n at slice t on G, one launch: the
!> row r and the column r of G; element (r,r) gets the row factor, then the column factor (ALF's ZSCAL order).
  Subroutine k_site_wrap(G, ld, nd, n, t, dir, r, eo, nt, nw, gap, lt)
    Implicit none
    Integer, intent(in) :: ld, nd, n, t, dir, r, eo, nt, nw, gap, lt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,nd,1+(nw-1)*gap)
    Integer :: j, sp, lane, iw
    Complex (Kind=Kind(0.d0)) :: za, zb
    !$omp target teams distribute parallel do private(sp, za, zb, j, iw) OMP_TARGET_TL
    do lane = 0, nd*nw-1
       j = 1+mod(lane,nd)
       iw = 1+(lane/nd)*gap
       sp = nint(real(nsigma_d(n,t+(lane/nd)*lt)))
       za = V_exp(eo + 1 + (dir*sp + nt))
       zb = V_exp(eo + 1 + (-dir*sp + nt))
       if (j == r) then
          G(r,r,iw) = zb * ( za * G(r,r,iw) )
       else
          G(r,j,iw) = za * G(r,j,iw)
          G(j,r,iw) = zb * G(j,r,iw)
       endif
    enddo
  end subroutine k_site_wrap

!> B = A (device to device)
  Subroutine k_gcopy(A, B, ld, nd)
    Implicit none
    Integer, intent(in) :: ld, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: A(ld,nd)
    Complex (Kind=Kind(0.d0)), intent(inout) :: B(ld,nd)
    Integer :: i, j
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
    do j = 1, nd
       do i = 1, ld
          B(i,j) = A(i,j)
       enddo
    enddo
  end subroutine k_gcopy

!> x = G(:,p), y = -G(p,:) with y(p) = 1 - G(p,p)  (u, v, x_v, y_v of Upgrade2 for op_dim 1)
  Subroutine k_upd_prep(G, ld, nd, p, x, y)
    Implicit none
    Integer, intent(in) :: ld, nd, p
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,nd)
    Complex (Kind=Kind(0.d0)), intent(inout) :: x(nd), y(nd)
    Integer :: i
    !$omp target teams distribute parallel do OMP_TARGET_TL
    do i = 1, nd
       x(i) = G(i,p)
       y(i) = - G(p,i)
       if (i == p) y(i) = 1.d0 - G(p,p)
    enddo
  end subroutine k_upd_prep

!> G := G + Zg * x y^T (ZGERU: temp = alpha*y(j); G(i,j) = G(i,j) + x(i)*temp), Zg = (zr, zi).
!> The complex scalar is passed as two reals: with nvfortran 26.9 a complex scalar dummy (intent(in)) used in the target
!> region lost its imaginary part (measured: complex G, real-G models were not affected).
  Subroutine k_upd_geru(G, ld, nd, zr, zi, x, y)
    Implicit none
    Integer, intent(in) :: ld, nd
    Real (Kind=Kind(0.d0)), intent(in) :: zr, zi
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,nd)
    Complex (Kind=Kind(0.d0)), intent(in) :: x(nd), y(nd)
    Integer :: i, j
    Complex (Kind=Kind(0.d0)) :: tmp, Zg
    !$omp target teams distribute parallel do collapse(2) private(tmp, Zg) OMP_TARGET_TL
    do j = 1, nd
       do i = 1, nd
          Zg = cmplx(zr, zi, kind(0.d0))
          tmp = Zg * y(j)
          G(i,j) = G(i,j) + x(i) * tmp
       enddo
    enddo
  end subroutine k_upd_geru

!> P2.6.1: buf(a + (b-1)*r) = G(P(a), P(b)), a, b = 1..r
  Subroutine k_rk_gpp(G, ld, P, r, buf)
    Implicit none
    Integer, intent(in) :: ld, r
    Integer, intent(in) :: P(V_NMAX)
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,Ndim)
    Complex (Kind=Kind(0.d0)), intent(inout) :: buf(V_NMAX*V_NMAX)
    Integer :: a, b
    if (associated(kn_rk_gpp)) then
       call kn_rk_gpp(G, ld, P, r, buf)
       return
    endif
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
    do b = 1, r
       do a = 1, r
          buf(a + (b-1)*r) = G(P(a), P(b))
       enddo
    enddo
  end subroutine k_rk_gpp

!> P2.6.1: C(i,a) = sum_c G(i,P(c)) X(c,a) (Upgrade2's xp_v) and T(a,i) = sum_b Tri(b,a) R(b,i) (y_v(i,a)), R(b,i) =
!> delta(i,P(b)) - G(P(b),i), i = 1..nd (before G changes).  XT(1:r*r) = X, XT(r*r+1:2*r*r) = Tri, column-major r x r.
  Subroutine k_rk_prep(G, ld, nd, P, r, XT, C, T)
    Implicit none
    Integer, intent(in) :: ld, nd, r
    Integer, intent(in) :: P(V_NMAX)
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,nd), XT(2*V_NMAX*V_NMAX)
    Complex (Kind=Kind(0.d0)), intent(inout) :: C(nd*V_NMAX), T(V_NMAX*nd)
    Integer :: i, a, b
    Complex (Kind=Kind(0.d0)) :: acc, rb
    !$omp target teams distribute parallel do private(a, b, acc, rb) OMP_TARGET_TL
    do i = 1, nd
       do a = 1, r
          acc = G(i, P(1)) * XT(1 + (a-1)*r)
          do b = 2, r
             acc = acc + G(i, P(b)) * XT(b + (a-1)*r)
          enddo
          C(i + (a-1)*nd) = acc
       enddo
       do a = 1, r
          acc = (0.d0, 0.d0)
          do b = 1, r
             rb = - G(P(b), i)
             if (i == P(b)) rb = 1.d0 - G(P(b), i)
             acc = acc + XT(r*r + b + (a-1)*r) * rb
          enddo
          T(a + (i-1)*r) = acc
       enddo
    enddo
  end subroutine k_rk_prep

!> P2.6.1: G(i,j) <- G(i,j) - sum_a C(i,a) T(a,j)
  Subroutine k_rk_upd(G, ld, nd, r, C, T)
    Implicit none
    Integer, intent(in) :: ld, nd, r
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,nd)
    Complex (Kind=Kind(0.d0)), intent(in) :: C(nd*V_NMAX), T(V_NMAX*nd)
    Integer :: i, j, a
    Complex (Kind=Kind(0.d0)) :: acc
    !$omp target teams distribute parallel do collapse(2) private(a, acc) OMP_TARGET_TL
    do j = 1, nd
       do i = 1, nd
          acc = C(i) * T(1 + (j-1)*r)
          do a = 2, r
             acc = acc + C(i + (a-1)*nd) * T(a + (j-1)*r)
          enddo
          G(i,j) = G(i,j) - acc
       enddo
    enddo
  end subroutine k_rk_upd

!====================================================================
!  Host-side orchestration
!====================================================================
!> Frees the device arrays of this module (GSD): the copy G_st_d of the global tau moves and the scratch of the rank-r update.
!> Called by Finalize_gpu before gpu_state_finalize; no-op if they were never allocated.
  Subroutine gpu_upd_finalize()
    Implicit none
    call up_report()
    call gpu_vxb_finalize()
    if (allocated(G_st_d)) then
       call Dev_unmap_gstore()
       deallocate(G_st_d)
    endif
    if (allocated(rk_g)) then
       call Dev_unmap_rank()
       deallocate(rk_g, rk_w, rk_c, rk_t, rk_p)
    endif
  end subroutine gpu_upd_finalize

!> P2.6.1: device scratch of the rank-r update, allocated once (no transfer)
  Subroutine rk_alloc()
    Implicit none
    if (allocated(rk_g)) return
    allocate(rk_g(V_NMAX*V_NMAX), rk_w(2*V_NMAX*V_NMAX), rk_c(Ndim*V_NMAX), rk_t(V_NMAX*Ndim), rk_p(V_NMAX))
    rk_g = (0.d0,0.d0); rk_w = (0.d0,0.d0); rk_c = (0.d0,0.d0); rk_t = (0.d0,0.d0); rk_p = 1
    call Dev_map_rank()
  end subroutine rk_alloc

!> P2.6.1: G(P(a),P(b)) of flavour nf, a, b = 1..r, to the host (gb, column-major r x r): one kernel, one D->H of r*r elements
  Subroutine rk_block(nf, n_op, r, gb)
    Implicit none
    Integer, intent(in) :: nf, n_op, r
    Complex (Kind=Kind(0.d0)), intent(out) :: gb(r,r)
    call rk_alloc()
    rk_p(1:r) = Op_V(n_op,nf)%P(1:r)
    call Sync_to_device_i('vertex sites (rank r)', r, rk_p(1))
    call k_rk_gpp(G_d(1,1,nf), Ndim, rk_p, r, rk_g)
    call Sync_to_host('vertex block of G (rank r)', (r*r), rk_g(1))
    gb = reshape(rk_g(1:r*r), (/r, r/))
    upd_cnt(5) = upd_cnt(5) + 1
  end subroutine rk_block

!> P2.6.1: the r x r factors of the accept G <- G - (G(:,P) X) (Tri^T R) (R(k,j) = delta(j,P(k)) - G(P(k),j)): Upgrade2's
!> recursion for x_v, y_v with y_v = V Tri (V(:,k) = v(:,k) = R(k,:)^T) restricted to the rows P (x_v vanishes outside P),
!> X = x_v(P,:).  The delayed general path uses W = X Tri^T.  Inputs: gb(a,b) = G(P(a),P(b)), Delta(1:r).
  Subroutine rk_xtri(r, gb, Delta, X, Tri)
    Implicit none
    Integer, intent(in) :: r
    Complex (Kind=Kind(0.d0)), intent(in) :: gb(r,r), Delta(r)
    Complex (Kind=Kind(0.d0)), intent(out) :: X(r,r), Tri(r,r)
    Complex (Kind=Kind(0.d0)) :: Vp(r,r), syu(r), sxv(r), Z
    Integer :: n, m, k
    ! Vp(a,k) = v(P(a),k) = delta(a,k) - G(P(k),P(a))
    do k = 1, r
       do n = 1, r
          Vp(n,k) = - gb(k,n)
       enddo
       Vp(k,k) = 1.d0 - gb(k,k)
    enddo
    X = (0.d0,0.d0); Tri = (0.d0,0.d0)
    X(1,1) = Delta(1)/(1.d0 + Vp(1,1)*Delta(1))
    Tri(1,1) = 1.d0
    do n = 2, r
       X(n,n) = Delta(n)
       Tri(n,n) = 1.d0
       Z = 1.d0 + Delta(n)*Vp(n,n)
       do m = 1, n-1
          ! syu(m) = - y_v(P(n),m) u(P(n),n),  y_v(P(n),m) = sum_k Vp(n,k) Tri(k,m);  sxv(m) = - sum_k x_v(P(k),m) v(P(k),n)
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
  end subroutine rk_xtri

!> P2.6.1: Op_Wrapup (dir = +1, after the update) / Op_Wrapdo (dir = -1, before it) with N_Type 2 of operator n: nothing for a
!> diagonal operator; otherwise G must be flushed (delayed / submatrix state) first.
  Subroutine site_wrap2(counts, nf, n, t, dir, explicit_g)
    Implicit none
    Type(update_counts_t), intent(inout) :: counts
    Logical, intent(in) :: explicit_g
    Integer, intent(in) :: nf, n, t, dir
    if (V_meta(6,n,nf) == 1) return
    if (gpu_lr_gen_ok(n) .and. .not. explicit_g) then
       call gpu_lr_gen_wrap(nf, n, t, dir, 2)    ! delayed general vertex: pending X, Y follow the wrap
       return
    endif
    if (gpu_lr_mode() /= 0) call gpu_lr_flush(counts, nf, 2)
    call gpu_Vop_wrap(G_d(1,1,nf), Ndim, n, nf, t, dir, 2)
    upd_cnt(3) = upd_cnt(3) + 2
  end subroutine site_wrap2

  Subroutine site_wrap(counts, nf, n, t, dir, explicit_g)
    Implicit none
    Type(update_counts_t), intent(inout) :: counts
    Logical, intent(in) :: explicit_g
    Integer, intent(in) :: nf, n, t, dir
    if (gpu_lr_mode() /= 0 .and. .not. explicit_g) then
       if (V_meta(1,n,nf) == 1 .and. v_nd(n,nf) == 0) then
          call gpu_lr_wrap(nf, n, t, dir)       ! pending delayed / submatrix state follows the wrap
          return
       endif
       if (gpu_lr_gen_ok(n)) then
          call gpu_lr_gen_wrap(nf, n, t, dir, 1)   ! P2.6.1: delayed general vertex
          return
       endif
       call gpu_lr_flush(counts, nf, 2)                 ! N > 1 vertex: the general wrap needs a flushed G
    endif
    if (V_meta(1,n,nf) == 1 .and. v_nd(n,nf) == 0) then      ! single-site table operator (type 1, 2)
       call k_site_wrap(G_d(1,1,nf), Ndim, Ndim, n, t, dir, Op_V(n,nf)%P(1), V_meta(3,n,nf), V_type(n), 1, 1, 0)
       upd_cnt(3) = upd_cnt(3) + 1
    else
       call gpu_Vop_wrap(G_d(1,1,nf), Ndim, n, nf, t, dir, 1)
       upd_cnt(3) = upd_cnt(3) + 2
    endif
  end subroutine site_wrap

!====================================================================
!  The device variants of the slot local_update (Sequential_scheme = standard | delayed | submatrix | auto of a GPU build)
!====================================================================
!> @brief Offers the device variants standard, delayed, submatrix and auto of the slot local_update (before the host
!> variants of Lowrank_declare_settings, so the first device variant is the default). The scheme runs on the device
!> (gpu_lowrank_mod: gpu_lr_mode); on host data (GPU path off, host sweeps of MALA, tests) every operation hands over to the
!> host variant of the same scheme.
  Subroutine Gpu_local_declare_settings()
    Implicit none
    call Local_update_add('standard', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, ACCEL_STABLE, &
         & .true., Gpu_local_pass, takes_group=.true., block=Gpu_local_block, ready=gpu_blocks_ready)
    call Local_update_add('delayed', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, ACCEL_STABLE, &
         & .true., Gpu_local_pass)
    call Local_update_add('submatrix', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, ACCEL_STABLE, &
         & .true., Gpu_local_pass)
    call Local_update_add('auto', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, ACCEL_STABLE, &
         & .true., Gpu_local_pass)
  end Subroutine Gpu_local_declare_settings

!> .true. iff the chosen scheme is standard (decided once): the host variant that takes over on host data
  Logical function host_scheme_is_std()
    Implicit none
    if (.not. host_known) then
       host_std = (Lowrank_scheme_name(Accel_get_str('Sequential_scheme')) == 'standard')
       host_known = .true.
    endif
    host_scheme_is_std = host_std
  end function host_scheme_is_std

  !> @brief Check the standard per-vertex device variant before mapping.
  !> @details No slice is prefetched. S0 and the legacy T0 draw stay at their
  !> original positions in Update_slice, after all preceding updates.
  Subroutine gpu_local_group_plan(s)
    Use QMC_runtime_var, only: get_Langevin, get_HMC, get_Propose_S0, get_Sequential_MALA, get_Global_moves, &
         & get_Global_tau_moves, get_Global_MALA_moves, get_Global_tau_MALA_moves, get_N_Global_tau, get_N_Global_tau_MALA
    Use Hamiltonian_main, only: Projector
    Type(resident_shape_t), intent(inout) :: s
    Integer :: op,fe,nf
    If (Accel_get_str('Sequential_scheme')/='standard') Call Resident_error('local scheme requires standard')
    If (Projector.or.get_Langevin().or.get_HMC().or.get_Propose_S0().or.get_Sequential_MALA().or.get_Global_moves().or. &
         & get_Global_tau_moves().or.get_Global_MALA_moves().or.get_Global_tau_MALA_moves().or.get_N_Global_tau()>0.or. &
         & get_N_Global_tau_MALA()>0) Call Resident_error('local action requires finite temperature and plain proposals')
    If (get_Nt_sequential_start()/=1.or.get_Nt_sequential_end()/=size(Op_V,1)) Call Resident_error('local action range')
    If (s%width<1.or.s%nfe/=N_FL_eff.or.s%nfl/=N_FL.or.s%nop/=size(Op_V,1)) Call Resident_error('local scheme dimensions')
    Do fe=1,N_FL_eff
       nf=Calc_Fl_map(fe)
       If (nf<1.or.nf>N_FL) Call Resident_error('local operator flavour')
       If (any(Calc_Fl_map(1:fe-1)==nf)) Call Resident_error('local operator flavour')
       Do op=1,s%nop
          If (V_type(op)<1.or.V_type(op)>2.or.Op_V(op,nf)%Type/=V_type(op).or.V_meta(1,op,nf)/=1.or. &
               & V_meta(5,op,nf)/=1.or.v_nd(op,nf)/=0.or.Op_V(op,nf)%get_g_t_alloc()) Call Resident_error('local operator')
          If (Op_V(op,nf)%P(1)<1.or.Op_V(op,nf)%P(1)>s%n) Call Resident_error('local operator site')
       Enddo
    Enddo
    s%with_local=.true.
    gpu_group_ratios=0
    gpu_group_updates=0
    gpu_group_wraps=0
    gpu_group_uniform_count=0
  End Subroutine

  Integer Function local_origin(lanes,G,n,nfl,nw,op,nt,explicit_g,accepting) Result(first)
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n,nfl,nw,nt
    Integer, intent(in), optional :: op
    Complex(Kind=Kind(0.d0)), intent(in) :: G(n,n,nfl,nw)
    Logical, intent(in) :: explicit_g
    Logical, intent(in), optional :: accepting
    Integer :: w,id
    If (.not.residence%shape%with_local.or.explicit_g) Call Resident_error('local scheme')
    first=Dev_resident_origin(G,n,nfl,nw,accepting)
    If (.not.Fields_views_valid(lanes,nw,.true.)) Call Resident_error('wrong local owner')
    ! Flush and pass validate the owner and slice even without a vertex.
    If (nt<1.or.nt>residence%shape%ltrot) Call Resident_error('local operator range')
    If (present(op)) Then
       If (op<1.or.op>residence%shape%nop) Call Resident_error('local operator range')
    Endif
    Do w=1,nw
       id=residence%shape%first_id+((first-1)+(w-1))
       If (lanes(w)%logical_id/=id.or.lanes(w)%parameter_group/=residence%shape%parameter_group.or. &
            & .not.associated(lanes(w)%updates)) Call Resident_error('wrong local owner')
       Associate(work=>lanes(w)%updates)
          If (work%device_owner/=-1.and.work%device_owner/=id) Call Resident_error('wrong local owner')
          If (work%gsave_on.or.work%pending%n_pend/=0) Call Resident_error('unfinished proposal')
          work%device_owner=id
       End Associate
    Enddo
  End Function

  ! Only diagonal, discrete, rank-one operators reach this point. A full
  ! determinant is returned for each computed flavour and owner. No element
  ! of G is read on the host. The next vertex may depend on this decision.
  Subroutine group_ratio(lanes,nfl,nw,first,op,nt,hs_new,prev,ratio)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: nfl,nw,first,op,nt
    Complex(Kind=Kind(0.d0)), intent(in) :: hs_new(nw),prev(nw)
    Complex(Kind=Kind(0.d0)), intent(out) :: ratio(nw)
    Complex(Kind=Kind(0.d0)) :: z1,fl(nfl),total,ex
    Integer :: w,fe,nf,nfe,k,p,plane
    Call Dev_resident_proposal(first,nw,.true.)
    nfe=N_FL_eff
    Do w=1,nw
       If (lanes(w)%updates%valid) Call Resident_error('unfinished proposal')
       Do fe=1,nfe
          nf=Calc_Fl_map(fe)
          z1=Op_V(op,nf)%g*(Field_Phi(V_type(op),hs_new(w))-lanes(w)%sigma%Phi(op,nt))
          local_factor_d(1,fe,w)=exp(z1*Op_V(op,nf)%E(1))
          local_factor_d(2,fe,w)=exp(z1*Op_V(op,nf)%alpha)
       Enddo
    Enddo
    Call Sync_to_device('resident local factors',size(local_factor_d),local_factor_d)
    If (Sync_skipped()/=0) Call Resident_error('missing transfer')
    !$omp target teams distribute parallel do private(w,fe,nf,p,plane,ex) OMP_TARGET_TL
    Do k=0,nfe*nw-1
       w=1+k/nfe
       fe=1+mod(k,nfe)
       nf=local_fl_d(fe)
       p=V_P(1+V_meta(2,op,nf))
       plane=nf+((first-1)+(w-1))*nfl
       ex=local_factor_d(1,fe,w)
       local_ratio_d(fe,w)=(ex-(ex-1.d0)*G_d(p,p,plane))*local_factor_d(2,fe,w)
    Enddo
    Call Sync_to_host('resident local determinants',size(local_ratio_d),local_ratio_d)
    If (Sync_skipped()/=0) Call Resident_error('missing transfer')
    Do w=1,nw
       Do fe=1,nfe
          fl(Calc_Fl_map(fe))=local_ratio_d(fe,w)
       Enddo
       If (reconstruction_needed) Call ham%weight_reconstruction(lanes(w)%sigma,fl)
       total=product(fl)
       total=(total**dble(N_SUN))*Field_Gama(V_type(op),hs_new(w))/lanes(w)%sigma%Gama(op,nt)
       ratio(w)=total*prev(w)
       Associate(work=>lanes(w)%updates)
          work%vertex=op
          work%slice=nt
          work%proposed=hs_new(w)
          work%valid=.true.
          work%decision_phase=phase_d(nfl+1,first+(w-1))
          work%gpu_counts%site_proposals=work%gpu_counts%site_proposals+1
       End Associate
    Enddo
    gpu_group_ratios=gpu_group_ratios+1
  End Subroutine

  ! The field command is zero on rejection. Types 1 and 2 have no zero
  ! spin. Read every accepted row and column before updating any G element.
  ! The two synchronous regions also order this vertex before its successor.
  Subroutine group_accept(lanes,n,nfl,nw,first,op,nt,hs_new,acc)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n,nfl,nw,first,op,nt
    Complex(Kind=Kind(0.d0)), intent(in) :: hs_new(nw)
    Logical, intent(in) :: acc(nw)
    Complex(Kind=Kind(0.d0)) :: delta,temp
    Integer :: lt,nfe,w,k,fe,nf,i,j,p,plane,owner,b
    Logical :: skip_field,perturb
    nfe=N_FL_eff
    lt=residence%shape%ltrot
    skip_field=fault_nsig
    perturb=fault_upd
    Do w=1,nw
       Associate(work=>lanes(w)%updates)
          If (.not.work%valid.or.work%vertex/=op.or.work%slice/=nt.or.work%proposed/=hs_new(w)) &
               & Call Resident_error('mismatched proposal')
          If (.not.lanes(w)%rng%idle()) Call Resident_error('pending decision')
          local_command_d(1,w)=merge(hs_new(w),cmplx(0.d0,0.d0,kind(0.d0)),acc(w))
          local_command_d(2,w)=work%decision_phase
       End Associate
    Enddo
    Call Sync_to_device('resident local decisions',size(local_command_d),local_command_d)
    If (Sync_skipped()/=0) Call Resident_error('missing transfer')
    !$omp target teams distribute parallel do private(w,fe,nf,p,i,b,owner,plane,delta) OMP_TARGET_TL
    Do k=0,n*nfe*nw-1
       b=k/n
       i=1+mod(k,n)
       w=1+b/nfe
       fe=1+mod(b,nfe)
       If (real(local_command_d(1,w),kind(0.d0))==0.d0) cycle
       nf=local_fl_d(fe)
       p=V_P(1+V_meta(2,op,nf))
       owner=first+(w-1)
       plane=nf+(owner-1)*nfl
       local_xy_d(i,1,fe,w)=G_d(i,p,plane)
       local_xy_d(i,2,fe,w)=-G_d(p,i,plane)
       If (i==p) Then
          local_xy_d(i,2,fe,w)=1.d0-G_d(p,p,plane)
          delta=local_factor_d(1,fe,w)-1.d0
          local_ratio_d(fe,w)=-delta/(1.d0+(1.d0-G_d(p,p,plane))*delta)
          If (perturb) local_ratio_d(fe,w)=local_ratio_d(fe,w)*(1.d0+1.d-6)
          If (fe==1) Then
             If (.not.skip_field) nsigma_d(op,nt+(owner-1)*lt)=local_command_d(1,w)
             phase_d(nfl+1,owner)=local_command_d(2,w)
          Endif
       Endif
    Enddo
    !$omp target teams distribute parallel do collapse(2) private(w,fe,j,b,plane,temp) OMP_TARGET_TL
    Do k=0,n*nfe*nw-1
       Do i=1,n
          b=k/n
          j=1+mod(k,n)
          w=1+b/nfe
          fe=1+mod(b,nfe)
          If (real(local_command_d(1,w),kind(0.d0))==0.d0) cycle
          plane=local_fl_d(fe)+((first-1)+(w-1))*nfl
          temp=local_ratio_d(fe,w)*local_xy_d(j,2,fe,w)
          G_d(i,j,plane)=G_d(i,j,plane)+local_xy_d(i,1,fe,w)*temp
       Enddo
    Enddo
    Call Dev_resident_proposal(first,nw,.false.)
    Do w=1,nw
       lanes(w)%updates%valid=.false.
       If (.not.acc(w)) cycle
       Associate(work=>lanes(w)%updates)
          work%gpu_counts%site_accepted=work%gpu_counts%site_accepted+1
          lanes(w)%sigma%f(op,nt)=hs_new(w)
          phase_d(nfl+1,first+(w-1))=work%decision_phase
       End Associate
    Enddo
    gpu_group_updates=gpu_group_updates+1
  End Subroutine

  Subroutine check_owner(lanes, nw)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: nw
    if (nw /= 1 .or. size(lanes) /= 1) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (.not.associated(lanes(1)%updates)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    call Dev_check_updates(lanes(1)%updates, lanes(1)%logical_id)
  End Subroutine check_owner

  !> @brief Reserve the uniforms for one plain discrete proposal per owner.
  !> @details The grouped plan excludes conditional gates. Each owner draws
  !> T0 and the decision, plus a proposal choice for four-valued fields.
  Subroutine gpu_vertex_uniforms(lanes,first,vertex_type)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: first,vertex_type
    Integer :: demand(size(lanes))
    Logical :: ok
    If (vertex_type/=1.and.vertex_type/=2) Call Resident_error('invalid Philox vertex type')
    demand=merge(2,3,vertex_type==1)
    Call gpu_group_uniforms(lanes,first,demand,ok)
    If (.not.ok) Call Resident_error('invalid or exhausted Philox group')
  End Subroutine gpu_vertex_uniforms

  !> @brief Generate the requested uniforms together for a complete resident group.
  !> @details Validate every range before issuing work. The synchronous target
  !> and counted downloads finish before any stream reserves a window. A zero
  !> count consumes nothing. The optional raw output is for stream verification.
  Subroutine gpu_group_uniforms(lanes,first,demand,ok,raw)
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Use Random_Wrap, only: Philox_uniform
    Use omp_lib, only: omp_is_initial_device
    Use philox_mod, only: Philox_window
    Use device_memory_mod, only: Dev_resident_active, philox_request_d, philox_words_d, philox_draws_d, &
         & Sync_to_device_i64, Sync_to_host_i64, Sync_to_host_r
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: first,demand(:)
    Logical, intent(out) :: ok
    Integer(int64), optional, intent(out) :: raw(:,:)
    Integer :: nw,w,j
    Integer(int64) :: words(8),generated
    Logical :: valid,initial
    ok=.false.
    If (.not.residence%shape%with_philox) return
    nw=residence%shape%width
    Call Dev_resident_active(first,nw)
    If (size(demand)/=nw.or..not.Fields_views_valid(lanes,nw,.true.)) return
    If (present(raw)) Then
       If (any(shape(raw)/=[8,nw])) return
    Endif
    Do w=1,nw
       If (lanes(w)%logical_id/=residence%shape%first_id+((first-1)+(w-1)).or. &
            & lanes(w)%parameter_group/=residence%shape%parameter_group) return
       Call lanes(w)%rng%request(demand(w),philox_request_d(:,w),valid)
       If (.not.valid) return
    Enddo
    Call Sync_to_device_i64('resident Philox requests',size(philox_request_d),philox_request_d)
    If (Sync_skipped()/=0) Call Resident_error('missing Philox request transfer')
    initial=residence%initial
    !$omp target teams distribute parallel do private(j,words,valid) firstprivate(initial) OMP_TARGET_TL
    Do w=1,nw
       Call Philox_window(philox_request_d(:,w),words,valid)
       philox_words_d(:,w)=words
       philox_draws_d(:,w)=0.d0
       If (valid.and.(omp_is_initial_device().eqv.initial)) Then
          Do j=1,int(philox_request_d(8,w))
             philox_draws_d(j,w)=Philox_uniform(words(2*j-1:2*j))
          Enddo
       Else
          philox_draws_d(1,w)=-1.d0
       Endif
    Enddo
    Call Sync_to_host_r('resident Philox draws',size(philox_draws_d),philox_draws_d)
    If (present(raw)) Call Sync_to_host_i64('resident Philox words',size(philox_words_d),philox_words_d)
    If (Sync_skipped()/=0) Call Resident_error('missing Philox result transfer')
    If (any(philox_draws_d(1,:)<0.d0)) Call Resident_error('invalid Philox request or execution target')
    ! The target zeroes unused elements. Count positive results, since
    ! fixed-size transfers alone cannot prove a single draw was generated.
    generated=count(philox_draws_d>0.d0,kind=int64)
    If (generated/=sum(int(demand,int64))) Call Resident_error('incorrect Philox uniform count')
    If (gpu_group_uniform_count>huge(generated)-generated) Call Resident_error('Philox uniform count overflow')
    gpu_group_uniform_count=gpu_group_uniform_count+generated
    If (present(raw)) raw=philox_words_d
    Do w=1,nw
       Call lanes(w)%rng%stage(philox_request_d(:,w),philox_draws_d(:demand(w),w),valid)
       If (.not.valid) Call Resident_error('invalid Philox result')
    Enddo
    ok=.true.
  End Subroutine gpu_group_uniforms

!> Operation wrap. Device: Op_Wrapup / Op_Wrapdo of vertex n_op on G_d (wkind 1 = N_Type 1, 2 = N_Type 2) with the delayed /
!> submatrix state following, or the fused step / block of the scheme (the same launches as before, one slot call per
!> wrap of the host vertex loop of WRAPGRUP / WRAPGRDO). explicit_g: pending state flushed, standard wrap.
  Subroutine Gpu_local_wrap(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
      Use field_state_mod, only: field_view_t
    Implicit none
      Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt, wkind, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: field(nw)
    Logical, intent(in) :: explicit_g
    Integer :: nf, nf_eff
    Logical :: fast_lr, bm
    Integer :: first
    If (residence%shape%owners>0) Then
       first=local_origin(lanes,G,n,nfl,nw,n_op,nt,explicit_g)
       If (abs(dir)/=1.or.(wkind/=1.and.wkind/=2)) Call Resident_error('local operator direction')
       ! Only the first wrap precedes a proposal. The grouped plan
       ! permits types 1 and 2, plain proposals and unconditional T0.
       ! Type 1 needs only T0 and the decision. Type 2 first chooses
       ! a new field. Rejections and forced replay retire the same ticket.
       If (wkind==merge(1,2,dir>0).and.residence%shape%with_philox) Then
          Call gpu_vertex_uniforms(lanes,first,V_type(n_op))
       Endif
       If (wkind==2) return
       Do nf_eff=1,N_FL_eff
          nf=Calc_Fl_map(nf_eff)
          Call k_site_wrap(G_d(1,1,nf+(first-1)*nfl),n,n,n_op,nt+(first-1)*residence%shape%ltrot,dir, &
               & Op_V(n_op,nf)%P(1),V_meta(3,n_op,nf),V_type(n_op),nw,nfl,residence%shape%ltrot)
          gpu_group_wraps=gpu_group_wraps+1
       Enddo
       Return
    Endif
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_wrap_host(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
       else
          call Lowrank_wrap_slot(lanes, G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
       endif
       return
    endif
    call check_owner(lanes, nw)
    associate (work => lanes(1)%updates)
       if (explicit_g) then
          call gpu_lr_flush_all(work%gpu_counts, 2)            ! the placement and the global tau moves see the explicit G
          fast_lr = .false.; bm = .false.
       else
          fast_lr = gpu_lr_fast()
          bm = gpu_lr_blockmode()
       endif
       if (wkind == 1) then
          if (dir > 0) then
             work%vtx_acc = .false.
             if (bm) then
                call gpu_lr_blk_enter(work%gpu_counts, n_op, get_Nt_sequential_end(), 1, nt, .true.)   ! submatrix block mode: host block, wrap on the host copy
             elseif (fast_lr) then
                call gpu_lr_step_up(work%gpu_counts, n_op, nt)         ! wrap + gather / G(p,p) of all flavours, one launch (old field)
             else
                do nf_eff = 1, N_FL_eff
                   nf = Calc_Fl_map(nf_eff)
                   call site_wrap(work%gpu_counts, nf, n_op, nt, 1, explicit_g)      ! Op_Wrapup, N_Type 1 (reads nsigma_d(n,nt), the old field)
                enddo
             endif
          else
             ! the field has changed after the update: Op_Wrapdo N_Type 1 reads the new nsigma_d(n,nt)
             if (bm) then
                call gpu_lr_blk_leave(work%gpu_counts, n_op, nt, .true.)    ! host wrap (final field); the block closes after its last vertex
             elseif (fast_lr) then
                call gpu_lr_defer(n_op, nt, work%vtx_acc, .true.)   ! the wrap follows in the next launch (or the end-of-slice sync)
             else
                do nf_eff = 1, N_FL_eff
                   nf = Calc_Fl_map(nf_eff)
                   call site_wrap(work%gpu_counts, nf, n_op, nt, -1, explicit_g)
                enddo
             endif
          endif
       else
          if (dir > 0) then
             if (bm) then
                call gpu_lr_blk_leave(work%gpu_counts, n_op, nt, .false.)
             elseif (fast_lr) then
                call gpu_lr_defer(n_op, nt, work%vtx_acc, .false.)
             else
                do nf_eff = 1, N_FL_eff
                   nf = Calc_Fl_map(nf_eff)
                   call site_wrap2(work%gpu_counts, nf, n_op, nt, 1, explicit_g)     ! Op_Wrapup N_Type 2 (nothing for a diagonal vertex)
                enddo
             endif
          else
             work%vtx_acc = .false.
             if (.not. (bm .or. fast_lr)) then
                do nf_eff = 1, N_FL_eff
                   nf = Calc_Fl_map(nf_eff)
                   call site_wrap2(work%gpu_counts, nf, n_op, nt, -1, explicit_g)    ! Op_Wrapdo N_Type 2 (nothing for a diagonal vertex)
                enddo
             endif
             if (bm) then
                call gpu_lr_blk_enter(work%gpu_counts, n_op, get_Nt_sequential_start(), -1, nt, .false.)
             elseif (fast_lr) then
                call gpu_lr_step_down(work%gpu_counts, n_op, nt)   ! deferred wrap of the previous vertex + gather / G(p,p), one launch
             endif
          endif
       endif
    end associate
  end Subroutine Gpu_local_wrap

!> Operation ratio. Device: the ratio of Upgrade2 for the device-resident G (the code of the former site_update up to the
!> decision): G(P,P) from the device (one element for rank 1, N = 1, else the r x r block), Op_V%alpha and exp(Z1 E) on the
!> host. Keeps what Gpu_local_accept needs (Delta, gpp, the block, the path of the vertex).
  Subroutine Gpu_local_ratio(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Implicit none
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw), prev(nw)
    Complex (Kind=Kind(0.d0)), intent(out) :: ratio(nw)
    Logical, intent(in) :: explicit_g

    Complex (Kind=Kind(0.d0)) :: Ratio_fl(N_FL), Ratiotot, Z1
    Complex (Kind=Kind(0.d0)) :: Z, D_Mat, myexp, g_loc, Mat11, s1, s2, Mat(V_NMAX,V_NMAX)
    Integer :: nf, nf_eff, op_dim_nf, p1, m, k, t_new
    Integer :: first
    If (residence%shape%owners>0) Then
       first=local_origin(lanes,G,n,nfl,nw,n_op,nt,explicit_g)
       Call group_ratio(lanes,nfl,nw,first,n_op,nt,hs_new,prev,ratio)
       Return
    Endif
    If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_ratio_host(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
       else
          call Lowrank_ratio_slot(lanes, G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
       endif
       return
    endif
    call check_owner(lanes, nw)
    associate (work => lanes(1)%updates)
       work%lr = ( gpu_lr_mode() /= 0 .and. .not. explicit_g )
       if (work%lr) work%lr = gpu_lr_site_ok(n_op)
       work%lrf = work%lr .and. gpu_lr_fast()
       work%lrg = (.not. work%lr) .and. (.not. explicit_g) .and. gpu_lr_gen_ok(n_op)    ! P2.6.1: delayed general vertex (G = G0 - X Y^T kept)
       if (work%lrg) then
          ! the delayed general decision needs every computed flavour general (rank > 1 or N > 1); a rank-1 N = 1 vertex
          ! (e.g. continuous HS, type > 2) reads / writes raw G_d, which must be current: flush (issue #224)
          do nf_eff = 1, N_FL_eff
             nf = Calc_Fl_map(nf_eff)
             if (.not. (Op_V(n_op,nf)%N_non_zero > 1 .or. (Op_V(n_op,nf)%N_non_zero == 1 .and. Op_V(n_op,nf)%N > 1))) work%lrg = .false.
          enddo
       endif
       if (.not. (work%lr .or. work%lrg)) call gpu_lr_flush_all(work%gpu_counts, 2)   ! standard update of this site: G_d must be current
       ! Not through work: amdflang 23.0.0git refuses it (KNOWN_ISSUES AF2).
      if (.not. allocated(work%l_gb)) then
         allocate(lanes(1)%updates%l_gb(V_NMAX,V_NMAX,N_FL), lanes(1)%updates%l_Dl(V_NMAX,N_FL), &
              & lanes(1)%updates%l_Delta(N_FL), lanes(1)%updates%l_gpp(N_FL), lanes(1)%updates%l_gen(N_FL))
      endif
       Ratio_fl = cmplx(1.d0,0.d0,kind(0.d0)); work%l_Delta = cmplx(0.d0,0.d0,kind(0.d0)); work%l_gpp = work%l_Delta

       ! Compute the ratio (Upgrade2)
       nf = 1
       t_new = Op_V(n_op,nf)%Type
       Do nf_eff = 1,N_FL_eff
          nf=Calc_Fl_map(nf_eff)
          g_loc = Op_V(n_op,nf)%g
          if (op_v(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
          Z1 = g_loc * ( Field_Phi(t_new,hs_new(1)) -  lanes(1)%sigma%Phi(n_op,nt) )
          op_dim_nf = Op_V(n_op,nf)%N_non_zero
          ! P2.6.1: general vertex (rank > 1 or N > 1): the r x r block, Upgrade2's Mat and determinant branches
          work%l_gen(nf) = (op_dim_nf > 1 .or. (op_dim_nf == 1 .and. Op_V(n_op,nf)%N > 1))
          if (work%l_gen(nf)) then
             if (work%lrg) then
                call gpu_lr_gen_block(work%gpu_counts, nf, n_op, op_dim_nf, work%l_gb(1:op_dim_nf,1:op_dim_nf,nf))
             else
                call rk_block(nf, n_op, op_dim_nf, work%l_gb(1:op_dim_nf,1:op_dim_nf,nf))
             endif
             do m = 1, op_dim_nf
                myexp = exp( Z1* Op_V(n_op,nf)%E(m) )
                Z = myexp - 1.d0
                work%l_Dl(m,nf) = Z
                do k = 1, op_dim_nf
                   Mat(k,m) = - Z * work%l_gb(k,m,nf)
                enddo
                Mat(m,m) = myexp + Mat(m,m)
             enddo
             if (op_dim_nf == 1) then
                D_mat = Mat(1,1)
             elseif (op_dim_nf == 2) then
                s1 = Mat(1,1)*Mat(2,2)
                s2 = Mat(2,1)*Mat(1,2)
                If (Abs(s1) > Abs(s2)) then
                   D_mat = s1*(1.D0 - s2/s1)
                else
                   D_mat = s2*(s1/s2 - 1.D0)
                Endif
             else
                D_mat = Det(Mat(1:op_dim_nf,1:op_dim_nf), op_dim_nf)
             endif
          elseif (op_dim_nf == 0) then
             D_mat = 1.0d0
          else
             p1 = Op_V(n_op,nf)%P(1)
             ! The ratio needs one element of G on the host, G(P(1),P(1),nf): 16 bytes D->H per flavour and site (unavoidable
             ! while the decision is on the host, ADR-001 section 5).
             if (work%lr) then
                ! delayed / submatrix (gpu_lowrank_mod): G(p,p) of G0 + pending update, one device region, one D->H
                call gpu_lr_gpp(work%gpu_counts, nf, nf_eff, p1, work%l_gpp(nf_eff))
             else
                call Sync_to_host('G diagonal element', 1, G_d(p1,p1,nf))
                upd_cnt(5) = upd_cnt(5) + 1
                work%l_gpp(nf_eff) = G_d(p1,p1,nf)
             endif
             myexp = exp( Z1* Op_V(n_op,nf)%E(1) )
             Z = myexp - 1.d0
             work%l_Delta(nf_eff) = Z
             Mat11 = - Z * work%l_gpp(nf_eff)
             Mat11 = myexp + Mat11
             D_mat = Mat11
          endif
          Ratio_fl(nf) =  D_Mat * exp( Z1*Op_V(n_op,nf)%alpha )
       Enddo

       ! Fill the non-calculated flavours, as Upgrade2
       if (reconstruction_needed) call ham%weight_reconstruction(lanes(1)%sigma, Ratio_fl)

       Ratiotot = Product(Ratio_fl)
       nf = 1
       Ratiotot = (Ratiotot**dble(N_SUN)) * Field_Gama(t_new,hs_new(1))/lanes(1)%sigma%Gama(n_op,nt)
       ratio(1) = Ratiotot * prev(1)
       work%gpu_counts%site_proposals = work%gpu_counts%site_proposals + 1
       gpu_individual_ratios=gpu_individual_ratios+1
       work%valid = .true.
       work%vertex = n_op
       work%slice = nt
       work%proposed = hs_new(1)
    end associate
  end Subroutine Gpu_local_ratio

!> Operation accept (the accepted branch of the former site_update): the update of G_d of the proposal of the last
!> Gpu_local_ratio, then the field on the host and the device copy nsigma_d (one scalar H->D).
  Subroutine Gpu_local_accept(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Implicit none
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw)
    Logical, intent(in) :: acc(nw), explicit_g

    Complex (Kind=Kind(0.d0)) :: vii, xv, Zg
    Complex (Kind=Kind(0.d0)) :: Xm(V_NMAX,V_NMAX), Tm(V_NMAX,V_NMAX)
    Integer :: nf, nf_eff, op_dim_nf, p1, r2
    Integer :: first
    If (residence%shape%owners>0) Then
       first=local_origin(lanes,G,n,nfl,nw,n_op,nt,explicit_g,accepting=.true.)
       Call group_accept(lanes,n,nfl,nw,first,n_op,nt,hs_new,acc)
       Return
    Endif
    If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_accept_host(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
       else
          call Lowrank_accept_slot(lanes, G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
       endif
       return
    endif
    call check_owner(lanes, nw)
    associate (work => lanes(1)%updates)
       if (.not.work%valid .or. work%vertex /= n_op .or. work%slice /= nt .or. work%proposed /= hs_new(1)) &
               & call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       work%valid = .false.
       if (.not. acc(1)) return
       work%vtx_acc = .true.
       work%gpu_counts%site_accepted = work%gpu_counts%site_accepted + 1
       Do nf_eff = 1,N_FL_eff
          nf=Calc_Fl_map(nf_eff)
          if (work%l_gen(nf)) then
             op_dim_nf = Op_V(n_op,nf)%N_non_zero
             r2 = op_dim_nf**2
             call rk_xtri(op_dim_nf, work%l_gb(1:op_dim_nf,1:op_dim_nf,nf), work%l_Dl(1:op_dim_nf,nf), Xm(1:op_dim_nf,1:op_dim_nf), &
                  & Tm(1:op_dim_nf,1:op_dim_nf))
             if (work%lrg) then
                if (fault_upd) Xm(1:op_dim_nf,1:op_dim_nf) = Xm(1:op_dim_nf,1:op_dim_nf) * (1.d0 + 1.d-6)   ! negative control (G6)
                call gpu_lr_gen_accept(work%gpu_counts, nf, n_op, op_dim_nf, reshape(Xm(1:op_dim_nf,1:op_dim_nf), (/r2/)), &
                     & reshape(Tm(1:op_dim_nf,1:op_dim_nf), (/r2/)))
                cycle
             endif
             if (fault_upd) Xm(1:op_dim_nf,1:op_dim_nf) = Xm(1:op_dim_nf,1:op_dim_nf) * (1.d0 + 1.d-6)   ! negative control (G6)
             rk_p(1:op_dim_nf) = Op_V(n_op,nf)%P(1:op_dim_nf)
             rk_w(1:r2) = reshape(Xm(1:op_dim_nf,1:op_dim_nf), (/r2/))
             rk_w(r2+1:2*r2) = reshape(Tm(1:op_dim_nf,1:op_dim_nf), (/r2/))
             call Sync_to_device('vertex accept factors (rank r)', (2*r2), rk_w(1))
             call Sync_to_device_i('vertex accept factors (rank r)', op_dim_nf, rk_p(1))
             if (associated(kn_rk_accept)) then
                call kn_rk_accept(G_d(1,1,nf), Ndim, Ndim, rk_p, op_dim_nf, rk_w, rk_c, rk_t)
             else
             call k_rk_prep(G_d(1,1,nf), Ndim, Ndim, rk_p, op_dim_nf, rk_w, rk_c, rk_t)
             call k_rk_upd(G_d(1,1,nf), Ndim, Ndim, op_dim_nf, rk_c, rk_t)
             endif
             upd_cnt(4) = upd_cnt(4) + 2
          elseif (Op_V(n_op,nf)%N_non_zero > 0) then
             p1 = Op_V(n_op,nf)%P(1)
             ! u = Delta, v(P) = 1 - G(P,P): x_v = u/(1 + v u), ZGERU alpha = -x_v(P)
             vii = 1.d0 - work%l_gpp(nf_eff)
             xv  = work%l_Delta(nf_eff)/(1.d0 + vii*work%l_Delta(nf_eff))
             Zg  = - xv
             if (work%lr) then
                if (fault_upd) xv = xv * (1.d0 + 1.d-6)        ! negative control (ALF_GPU_FAULT=upd, G6)
                call gpu_lr_accept(work%gpu_counts, nf, nf_eff, p1, xv)
             else
                if (fault_upd) Zg = Zg * (1.d0 + 1.d-6)        ! negative control (ALF_GPU_FAULT=upd)
                call k_upd_prep(G_d(1,1,nf), Ndim, Ndim, p1, scr_vec(1,1), scr_vec(1,2))
                call k_upd_geru(G_d(1,1,nf), Ndim, Ndim, real(Zg), aimag(Zg), scr_vec(1,1), scr_vec(1,2))
                upd_cnt(4) = upd_cnt(4) + 2
             endif
          endif
       enddo
       if (work%lrf) call gpu_lr_commit(work%gpu_counts)           ! delayed fast path: both flavours' accepts in one launch
       ! Flip the spin: host field, and the device copy that the wrap kernels read
       lanes(1)%sigma%f(n_op,nt) = hs_new(1)
       nsigma_d(n_op,nt) = lanes(1)%sigma%f(n_op,nt)
       if (work%lrf) then
          continue                              ! the device copy is written by the next launch (gpu_lr_defer)
       elseif (.not. fault_nsig) then
          ! one scalar H->D: the device copy of the field must follow the accepted flip (no stale nsigma_d reads)
          call Sync_to_device('field, after an accepted update', 1, nsigma_d(n_op,nt))
          upd_cnt(6) = upd_cnt(6) + 1
       endif
       if (explicit_g .and. work%gsave_on) call log_field(work, n_op, nt)
    end associate
  end Subroutine Gpu_local_accept

!> Records a field flipped by an explicit update since LOCAL_G_SAVE (the restore re-sends it to the device)
  Subroutine log_field(work, n_op, nt)
    Implicit none
    Type(local_update_t), intent(inout) :: work
    Integer, intent(in) :: n_op, nt
    Integer, allocatable :: tmp(:,:)
    if (.not. allocated(work%flog)) allocate(work%flog(2,16))
    if (work%nflog == size(work%flog,2)) then
       allocate(tmp(2, 2*work%nflog)); tmp(:,1:work%nflog) = work%flog; call move_alloc(tmp, work%flog)
    endif
    work%nflog = work%nflog + 1
    work%flog(1,work%nflog) = n_op; work%flog(2,work%nflog) = nt
  end Subroutine log_field

!> Operation flush. LOCAL_SLICE_ENTER receives the G_d selected by walker_sync. The slice end flushes the delayed
!> or submatrix state. LOCAL_G_SAVE / _RESTORE keep and put back G_d (device
!> to device), the restore also re-sends the fields flipped since the save.
  Subroutine Gpu_local_flush(lanes, G, n, nfl, nw, point)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Implicit none
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, point
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Integer :: i
    Integer :: first
    If (residence%shape%owners>0) Then
       first=local_origin(lanes,G,n,nfl,nw,nt=1,explicit_g=.false.)
       If (.not.gpu_upd_enabled()) Call Resident_error('local scheme disabled')
       If (all(point/=[LOCAL_SLICE_ENTER,LOCAL_SLICE_BEGIN,LOCAL_SLICE_END,LOCAL_SWEEP_END])) &
            & Call Resident_error('local scheme flush')
       Do i=1,nw
          If (lanes(i)%updates%valid) Call Resident_error('unfinished proposal')
          If (.not.lanes(i)%rng%idle()) Call Resident_error('pending decision')
       Enddo
       Return
    Endif
    If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_flush_host(lanes, G, n, nfl, nw, point)
       else
          call Lowrank_flush_slot(lanes, G, n, nfl, nw, point)
       endif
       return
    endif
    call check_owner(lanes, nw)
    associate (work => lanes(1)%updates)
       select case (point)
       case (LOCAL_SLICE_ENTER)
          upd_cnt(10) = upd_cnt(10) + 1
          if (.not.gpu_upd_enabled()) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          if (gpu_lr_pending() /= 0 .or. work%gsave_on) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       case (LOCAL_SLICE_BEGIN)
          call up_tic(UP_SEQ)
       case (LOCAL_SLICE_END, LOCAL_SWEEP_END)
          call gpu_lr_flush_all(work%gpu_counts, 2)         ! delayed / submatrix: G_d must be current at the end of the slice
          if (gpu_lr_pending() /= 0) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          call up_sync_toc(UP_SEQ)
       case (LOCAL_G_SAVE)
          if (work%gsave_on) then
             write(error_unit,*) 'nested device rollback'
             call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          endif
          call gpu_lr_flush_all(work%gpu_counts, 2)
          call g_backup(.true.)
          work%nflog = 0; work%gsave_on = .true.
       case (LOCAL_G_RESTORE)
          if (.not.work%gsave_on) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          if (.not. fault_gtau) call g_backup(.false.)
          do i = 1, work%nflog
             nsigma_d(work%flog(1,i), work%flog(2,i)) = lanes(1)%sigma%f(work%flog(1,i), work%flog(2,i))
             call Sync_to_device('field, global tau move', 1, nsigma_d(work%flog(1,i), work%flog(2,i)))
             upd_cnt(6) = upd_cnt(6) + 1
          enddo
          work%nflog = 0; work%gsave_on = .false.
       case (LOCAL_G_COMMIT)
          if (.not.work%gsave_on) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          work%nflog = 0; work%gsave_on = .false.
       case default                        ! LOCAL_FLUSH_NOW
          call gpu_lr_flush_all(work%gpu_counts, 2)
       end select
    end associate
  end Subroutine Gpu_local_flush

!> Optional operation pass: the device vertex blocks (gpu_vxblock_mod) do the whole vertex loop of the slice, with their own
!> proposals, decisions (Replay_force) and accounting, in the random-number order of the host loop. done = .false. when
!> the blocks are not active (or G is host data): the caller runs the per-vertex loop.
  Subroutine Gpu_local_pass(lanes, G, n, nfl, nw, nt, n1, n2, dir, phase, propose_s0, done)
    Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
    Use field_state_mod, only: field_view_t, Fields_views_valid
    Implicit none
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, n1, n2, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(inout) :: phase(nw)
    Logical, intent(in) :: propose_s0
    Logical, intent(out) :: done
    Integer :: first,w
    If (residence%shape%owners>0) Then
       first=local_origin(lanes,G,n,nfl,nw,nt=nt,explicit_g=.false.)
       If (propose_s0.or.n1/=1.or.n2/=residence%shape%nop.or.abs(dir)/=1) Call Resident_error('local action')
       Do w=1,nw
          If (lanes(w)%rng%uses_philox().neqv.residence%shape%with_philox) Call Resident_error('wrong generator mapping')
       Enddo
       done=.false.
       Return
    Endif
    If (.not. Fields_views_valid(lanes, nw)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    done = .false.
    if (.not. gpu_is_g_d(G)) return
    call check_owner(lanes, nw)
    if (.not. gpu_vxb_on(.true., gpu_lr_mode())) return
    If (.not.Fields_views_valid(lanes,nw,.true.)) Call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    call gpu_vxb_pass(lanes(1)%sigma, lanes(1)%rng, lanes(1)%report, lanes(1)%updates, &
         & n1, n2, nt, dir, phase(1), propose_s0)
    done = .true.
  end Subroutine Gpu_local_pass

  !> Whether the resident groups of this run are updated in blocks (Block_plan, at set-up).
  Logical Function gpu_blocks_ready()
    gpu_blocks_ready = block_on .and. residence%shape%with_local
  End Function gpu_blocks_ready

!> Optional operation block: the visits of a slice of a resident group (gpu_update_block_mod).
  Subroutine Gpu_local_block(lanes, G, n, nfl, nw, nt, dir, nv, vert, hs_new, s0, t0, draw, active, phase, &
       & ratio, weight, phase_after, accept)
    Use field_state_mod, only: field_view_t
    Type(field_view_t), intent(in) :: lanes(:)
    Integer, intent(in) :: n, nfl, nw, nt, dir, nv, vert(nv)
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw,nv), phase(nw)
    Real (Kind=Kind(0.d0)), intent(in) :: s0(nw,nv), t0(nw,nv), draw(nw,nv)
    Logical, intent(in) :: active(nw,nv)
    Complex (Kind=Kind(0.d0)), intent(out) :: ratio(nw,nv), phase_after(nw,nv)
    Real (Kind=Kind(0.d0)), intent(out) :: weight(nw,nv)
    Logical, intent(out) :: accept(nw,nv)
    Integer :: first, w
    first = local_origin(lanes, G, n, nfl, nw, nt=nt, explicit_g=.false.)
    If (abs(dir) /= 1) Call Resident_error('local operator direction')
    Call Block_slice(lanes, G, n, nfl, nw, first, nt, dir, nv, vert, hs_new, s0, t0, draw, active, phase, &
         & ratio, weight, phase_after, accept)
    Do w = 1, nw
       Associate (counts => lanes(w)%updates%gpu_counts)
          counts%site_proposals = counts%site_proposals + count(active(w,:))
          counts%site_accepted = counts%site_accepted + count(accept(w,:))
       End Associate
    Enddo
  End Subroutine Gpu_local_block

!> save = .true.: G_st_d = G_d; else G_d = G_st_d (flavours of Calc_Fl_map, device to device)
  Subroutine g_backup(save)
    Implicit none
    Logical, intent(in) :: save
    Integer :: nf, nf_eff
    if (.not. allocated(G_st_d)) then
       allocate(G_st_d(Ndim,Ndim,N_FL))
       call Dev_map_gstore()
    endif
    Do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (save) then
          call k_gcopy(G_d(1,1,nf), G_st_d(1,1,nf), Ndim, Ndim)
       else
          call k_gcopy(G_st_d(1,1,nf), G_d(1,1,nf), Ndim, Ndim)
       endif
    enddo
  end Subroutine g_backup

end Module gpu_update_mod
#endif
