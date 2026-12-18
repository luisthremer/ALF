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
!> (Upgrade_*_host, Lowrank_*_slot). The device never draws random numbers: ranf_wrap() is drawn by Upgrade2 in ALF's order,
!> so for the same compiler and seeds the trajectory is the CPU one until round-off first changes a decision.
!>
!> Per site and flavour (nf), as before the merge:
!>   Local_wrap   the per-site wrap (Op_Wrapup/Op_Wrapdo, N_Type 1 and 2, fused kernel for N = 1, dense-block kernels for
!>                non-diagonal and type-4 operators), the low-rank modes standard / delayed / submatrix of gpu_lowrank_mod.
!>   Local_ratio  the small ratio block (Upgrade2's code, one complex element or the r x r block D->H); stores the data
!>                Local_accept needs (l_gb, l_Dl, l_Delta, l_gpp, ...).
!>   Local_accept the update of G_d (rank 1 fast path; rank r > 1 or N > 1 in Upgrade2's grouping, rk_xtri), the field value
!>                on host and device (nsigma_d, Sync_to_device); explicit_g (global tau moves, PlaceGR, MALA vertices) flushes
!>                the pending low-rank state and does the standard update.
!>   Local_flush  LOCAL_SLICE_ENTER makes G_d current and registers the host GR as its mirror; the slice end flushes the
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
  Use Fields_mod, only: fields
  Use Hamiltonian_main, only: calc_fl_map, ham, n_fl, n_fl_eff, n_sun, ndim, nsigma, op_v, reconstruction_needed
  Use Control, only: Control_upgrade, Control_upgrade_eff
  Use Random_Wrap, only: ranf_wrap
  Use replay_mod, only: replay_mode, Replay_decision, REPLAY_LOCAL
  Use Natural_Constants, only: Eps_small
  Use device_memory_mod, only: wg_g, Dev_map_gstore, Dev_map_rank, Dev_unmap_gstore, Dev_unmap_rank, g_d, nsigma_d, scr_vec, v_exp, &
       &                       v_meta, v_type, v_nmax, rk_g, rk_w, rk_c, rk_t, rk_p, G_st_d, Sync_to_device, Sync_to_host, &
       &                       Sync_to_device_i
  Use gpu_state_mod, only: g_dev_ok, g_host_ok, gpu_active, gpu_is_g_d, gpu_set_mirror, info_line, upd_cnt, v_nd
  Use debug_config_mod, only: Debug_is
  Use MyMats, only: Det
  Use gpu_wrap_mod, only: gpu_Vop_wrap
  Use accelerate_mod, only: Local_update_add, LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_SWEEP_END, LOCAL_SLICE_ENTER, &
       &                    LOCAL_G_SAVE, LOCAL_G_RESTORE
  Use accel_config_mod, only: Accel_get_str, ACCEL_STABLE, ACCEL_EXPERIMENTAL
  Use accel_coverage_mod, only: Coverage_add, COV_ASSISTED, COV_HOST, COV_DEVICE
  Use upgrade_mod, only: Upgrade_wrap_host, Upgrade_ratio_host, Upgrade_accept_host, Upgrade_flush_host
  Use lowrank_update_mod, only: Lowrank_wrap_slot, Lowrank_ratio_slot, Lowrank_accept_slot, Lowrank_flush_slot, Lowrank_scheme_name
  Use QMC_runtime_var, only: get_Nt_sequential_start, get_Nt_sequential_end
  Use gpu_lowrank_mod, only: gpu_lr_accept, gpu_lr_blk_enter, gpu_lr_blk_leave, gpu_lr_blockmode, gpu_lr_commit, &
       & gpu_lr_defer, gpu_lr_fast, gpu_lr_flush, gpu_lr_flush_all, gpu_lr_gpp, gpu_lr_mode, gpu_lr_site_ok, &
       & gpu_lr_step_down, gpu_lr_step_up, gpu_lr_wrap, gpu_lr_gen_ok, gpu_lr_gen_wrap, gpu_lr_gen_block, gpu_lr_gen_accept
  Use gpu_uprof_mod, only: up_on, up_tic, up_toc, up_sync_toc, up_report, UP_HOP, UP_SEQ
  Use gpu_vxb_mod, only: gpu_group_pass, gpu_vxb_on, gpu_vxb_pass, gpu_vxb_finalize, gpu_vxb_coverage

  Implicit none

  Private
  Public :: gpu_upd_enabled, gpu_upd_coverage, gpu_set_host_sweep, gpu_g_host, gpu_g_host_wrote, gpu_upd_finalize, Gpu_local_declare_settings

  Logical, Save :: checked = .false., enabled = .false.
  Logical, Save :: fault_upd = .false., fault_nsig = .false.     ! negative controls ALF_GPU_FAULT=upd|nsig (debug runs only)
  Logical, Save :: host_known = .false., host_std = .false.   ! the scheme that takes over on host data is standard
  Logical, Save :: vtx_acc = .false.                    ! the update of the current vertex was accepted (deferred wrap of the fast path)
  Logical, Save :: lr = .false., lrf = .false., lrg = .false.   ! path of the vertex of the last ratio: low-rank, fused, general delayed
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: l_gb(:,:,:), l_Dl(:,:), l_Delta(:), l_gpp(:)   ! what the accept needs from the ratio
  Logical, Allocatable, Save :: l_gen(:)
  Integer, Allocatable, Save :: flog(:,:)                ! fields flipped by explicit updates since LOCAL_G_SAVE
  Integer, Save :: nflog = 0
  Logical, Save :: gsave_on = .false.
  Logical, Save :: fault_gtau = .false.     ! negative control ALF_GPU_FAULT=gtau: a rejected multi-flip move keeps the trial G
  Type (Fields), Save :: nsigma_new
  Logical, Save :: nsigma_new_made = .false.
  ! P2.6.1: device scratch of the rank-r update (block of G, W, sites, C = G(:,P), T = W R), allocated at the first use
  ! P2.6 global: .true. while G is moved by gpu_placegr or a global tau move runs: the wraps and the update take the standard
  ! device path (delayed / submatrix state flushed first, as the CPU calls Lowrank_flush before the global tau moves)
  Logical, Save :: glob_std = .false.
  ! host sweep (gpu_host_sweep in gpu_tau_mod: sequential and global tau MALA): the sweep runs the host WRAPGRUP/DO
  Logical, Save :: host_sweep = .false.
  ! P2.6 global: device copy GR_st of Wrapgr_Random_update (moves with Flip_length > 1), allocated at the first such move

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
          elseif (Accel_get_str('Sequential_scheme') == 'group_device') then
             call info_line('GPU update path: ACTIVE (grouped wraps, local decisions and hopping)')
          else
             call info_line('GPU update path: ACTIVE (device wraps and local updates, host decision; G stays on the device)')
             fault_upd  = Debug_is('gpu_fault', 'upd')
             fault_nsig = Debug_is('gpu_fault', 'nsig')
             fault_gtau = Debug_is('gpu_fault', 'gtau')
          endif
       endif
       checked = .true.
    endif
    gpu_upd_enabled = enabled .and. .not. host_sweep
  end function gpu_upd_enabled

!> Registers the device coverage of the local update (accel_coverage_mod): its form, vertex blocks (the whole vertex update,
!> decision included, on the device) or per-vertex (the accept decision is drawn on the host: a host-assisted step, listed,
!> not a host variant), or the update is the host one. Decides the vertex blocks here (gpu_vxb_on decides once).
  Subroutine gpu_upd_coverage()
    Implicit none
    if (.not. gpu_active) return
    if (gpu_upd_enabled()) then
       if (Accel_get_str('Sequential_scheme') == 'group_device') then
          call Coverage_add('Sequential_scheme', 'local update: walker groups', COV_DEVICE)
          call Coverage_add('Sequential_scheme', 'proposal and group staging', COV_ASSISTED, 'host proposals and RNG, G to device and back each slice')
          call Coverage_add('propagate_slice', 'hopping: walker groups', COV_DEVICE)
          return
       endif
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

!> switches the device update path off (.true.) or on again (.false.) for the host sweeps of gpu_host_sweep
  Subroutine gpu_set_host_sweep(flag)
    Implicit none
    Logical, intent(in) :: flag
    host_sweep = flag
  end subroutine gpu_set_host_sweep

!====================================================================
!  Interim copies of G (host GR <-> G_d)
!====================================================================
  !> G is device-authoritative during the sweep.  g_in copies the host GR to G_d only for a flavour whose device
  !> copy is not current (start of the run, after a host write); g_out leaves G_d current and marks the host GR stale.  A host reader
  !> calls gpu_g_host(GR) first; code that writes the host GR calls gpu_g_host_wrote().
  Subroutine g_in(GR)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(in) :: GR(:,:,:)
    Integer :: nf_eff, nf
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (g_dev_ok(nf)) cycle
       G_d(:,:,nf) = GR(:,:,nf)
       call Sync_to_device('G, before the device update', size(G_d,1)*size(G_d,2), G_d(1,1,nf))
       g_dev_ok(nf) = .true.
       upd_cnt(7) = upd_cnt(7) + 1
       upd_cnt(9) = upd_cnt(9) + 16_int64*Ndim*Ndim
    enddo
  end subroutine g_in

  Subroutine g_out(GR)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: GR(:,:,:)
    Integer :: nf_eff, nf
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       g_host_ok(nf) = .false.
    enddo
  end subroutine g_out

  !> D->H of G for every flavour whose host copy is stale (before a host reader of GR)
  Subroutine gpu_g_host(GR)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: GR(:,:,:)
    Integer :: nf_eff, nf
    if (.not. allocated(g_host_ok)) return
    do nf_eff = 1, N_FL_eff
       nf = Calc_Fl_map(nf_eff)
       if (g_host_ok(nf)) cycle
       call Sync_to_host('G, after the device update', size(G_d,1)*size(G_d,2), G_d(1,1,nf))
       GR(:,:,nf) = G_d(:,:,nf)
       g_host_ok(nf) = .true.
       upd_cnt(8) = upd_cnt(8) + 1
       upd_cnt(9) = upd_cnt(9) + 16_int64*Ndim*Ndim
    enddo
  end subroutine gpu_g_host

  !> The host GR was written (host-only code): the device copy is stale
  Subroutine gpu_g_host_wrote()
    Implicit none
    if (.not. allocated(g_dev_ok)) return
    g_dev_ok = .false.
    g_host_ok = .true.
  end subroutine gpu_g_host_wrote

!====================================================================
!  Device kernels
!====================================================================
!> Op_Wrapup (dir = +1) / Op_Wrapdo (dir = -1), N_Type 1, of the single-site operator n at slice t on G, one launch: the
!> row r and the column r of G; element (r,r) gets the row factor, then the column factor (ALF's ZSCAL order).
  Subroutine k_site_wrap(G, ld, nd, n, t, dir, r, eo, nt)
    Implicit none
    Integer, intent(in) :: ld, nd, n, t, dir, r, eo, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,nd)
    Integer :: j, sp
    Complex (Kind=Kind(0.d0)) :: za, zb
    !$omp target teams distribute parallel do private(sp, za, zb) OMP_TARGET_TL
    do j = 1, nd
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
  Subroutine site_wrap2(nf, n, t, dir)
    Implicit none
    Integer, intent(in) :: nf, n, t, dir
    if (V_meta(6,n,nf) == 1) return
    if (gpu_lr_gen_ok(n) .and. .not. glob_std) then
       call gpu_lr_gen_wrap(nf, n, t, dir, 2)    ! delayed general vertex: pending X, Y follow the wrap
       return
    endif
    if (gpu_lr_mode() /= 0) call gpu_lr_flush(nf, 2)
    call gpu_Vop_wrap(G_d(1,1,nf), Ndim, n, nf, t, dir, 2)
    upd_cnt(3) = upd_cnt(3) + 2
  end subroutine site_wrap2

  Subroutine site_wrap(nf, n, t, dir)
    Implicit none
    Integer, intent(in) :: nf, n, t, dir
    if (gpu_lr_mode() /= 0 .and. .not. glob_std) then
       if (V_meta(1,n,nf) == 1 .and. v_nd(n,nf) == 0) then
          call gpu_lr_wrap(nf, n, t, dir)       ! pending delayed / submatrix state follows the wrap
          return
       endif
       if (gpu_lr_gen_ok(n)) then
          call gpu_lr_gen_wrap(nf, n, t, dir, 1)   ! P2.6.1: delayed general vertex
          return
       endif
       call gpu_lr_flush(nf, 2)                 ! N > 1 vertex: the general wrap needs a flushed G
    endif
    if (V_meta(1,n,nf) == 1 .and. v_nd(n,nf) == 0) then      ! single-site table operator (type 1, 2)
       call k_site_wrap(G_d(1,1,nf), Ndim, Ndim, n, t, dir, Op_V(n,nf)%P(1), V_meta(3,n,nf), V_type(n))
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
         & .true., Gpu_local_pass)
    call Local_update_add('delayed', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, ACCEL_STABLE, &
         & .true., Gpu_local_pass)
    call Local_update_add('submatrix', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, ACCEL_STABLE, &
         & .true., Gpu_local_pass)
    call Local_update_add('auto', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, ACCEL_STABLE, &
         & .true., Gpu_local_pass)
    call Local_update_add('group_device', Gpu_local_wrap, Gpu_local_ratio, Gpu_local_accept, Gpu_local_flush, &
         & ACCEL_EXPERIMENTAL, .true., Gpu_local_pass, takes_group=.true.)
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

!> Operation wrap. Device: Op_Wrapup / Op_Wrapdo of vertex n_op on G_d (wkind 1 = N_Type 1, 2 = N_Type 2) with the delayed /
!> submatrix state following, or the fused step / block of the scheme (the same launches as before, one slot call per
!> wrap of the host vertex loop of WRAPGRUP / WRAPGRDO). explicit_g: pending state flushed, standard wrap.
  Subroutine Gpu_local_wrap(G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
    Implicit none
    Integer, intent(in) :: n, nfl, nw, n_op, nt, wkind, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: field(nw)
    Logical, intent(in) :: explicit_g
    Integer :: nf, nf_eff
    Logical :: fast_lr, bm
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_wrap_host(G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
       else
          call Lowrank_wrap_slot(G, n, nfl, nw, n_op, nt, field, wkind, dir, explicit_g)
       endif
       return
    endif
    if (nw /= 1) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)   ! walker groups: ticket #31
    glob_std = explicit_g
    if (explicit_g) then
       call gpu_lr_flush_all(2)            ! the placement and the global tau moves see the explicit G
       fast_lr = .false.; bm = .false.
    else
       fast_lr = gpu_lr_fast()
       bm = gpu_lr_blockmode()
    endif
    if (wkind == 1) then
       if (dir > 0) then
          vtx_acc = .false.
          if (bm) then
             call gpu_lr_blk_enter(n_op, get_Nt_sequential_end(), 1, nt, .true.)   ! submatrix block mode: host block, wrap on the host copy
          elseif (fast_lr) then
             call gpu_lr_step_up(n_op, nt)         ! wrap + gather / G(p,p) of all flavours, one launch (old field)
          else
             do nf_eff = 1, N_FL_eff
                nf = Calc_Fl_map(nf_eff)
                call site_wrap(nf, n_op, nt, 1)      ! Op_Wrapup, N_Type 1 (reads nsigma_d(n,nt), the old field)
             enddo
          endif
       else
          ! the field has changed after the update: Op_Wrapdo N_Type 1 reads the new nsigma_d(n,nt)
          if (bm) then
             call gpu_lr_blk_leave(n_op, nt, .true.)    ! host wrap (final field); the block closes after its last vertex
          elseif (fast_lr) then
             call gpu_lr_defer(n_op, nt, vtx_acc, .true.)   ! the wrap follows in the next launch (or the end-of-slice sync)
          else
             do nf_eff = 1, N_FL_eff
                nf = Calc_Fl_map(nf_eff)
                call site_wrap(nf, n_op, nt, -1)
             enddo
          endif
       endif
    else
       if (dir > 0) then
          if (bm) then
             call gpu_lr_blk_leave(n_op, nt, .false.)
          elseif (fast_lr) then
             call gpu_lr_defer(n_op, nt, vtx_acc, .false.)
          else
             do nf_eff = 1, N_FL_eff
                nf = Calc_Fl_map(nf_eff)
                call site_wrap2(nf, n_op, nt, 1)     ! Op_Wrapup N_Type 2 (nothing for a diagonal vertex)
             enddo
          endif
       else
          vtx_acc = .false.
          if (.not. (bm .or. fast_lr)) then
             do nf_eff = 1, N_FL_eff
                nf = Calc_Fl_map(nf_eff)
                call site_wrap2(nf, n_op, nt, -1)    ! Op_Wrapdo N_Type 2 (nothing for a diagonal vertex)
             enddo
          endif
          if (bm) then
             call gpu_lr_blk_enter(n_op, get_Nt_sequential_start(), -1, nt, .false.)
          elseif (fast_lr) then
             call gpu_lr_step_down(n_op, nt)   ! deferred wrap of the previous vertex + gather / G(p,p), one launch
          endif
       endif
    endif
    glob_std = .false.
  end Subroutine Gpu_local_wrap

!> Operation ratio. Device: the ratio of Upgrade2 for the device-resident G (the code of the former site_update up to the
!> decision): G(P,P) from the device (one element for rank 1, N = 1, else the r x r block), Op_V%alpha and exp(Z1 E) on the
!> host. Keeps what Gpu_local_accept needs (Delta, gpp, the block, the path of the vertex).
  Subroutine Gpu_local_ratio(G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
    Implicit none
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw), prev(nw)
    Complex (Kind=Kind(0.d0)), intent(out) :: ratio(nw)
    Logical, intent(in) :: explicit_g

    Complex (Kind=Kind(0.d0)) :: Ratio_fl(N_FL), Ratiotot, Z1
    Complex (Kind=Kind(0.d0)) :: Z, D_Mat, myexp, g_loc, Mat11, s1, s2, Mat(V_NMAX,V_NMAX)
    Integer :: nf, nf_eff, op_dim_nf, p1, m, k
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_ratio_host(G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
       else
          call Lowrank_ratio_slot(G, n, nfl, nw, n_op, nt, hs_new, prev, ratio, explicit_g)
       endif
       return
    endif
    if (nw /= 1) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)   ! walker groups: ticket #31
    glob_std = explicit_g
    lr = ( gpu_lr_mode() /= 0 .and. .not. glob_std )
    if (lr) lr = gpu_lr_site_ok(n_op)
    lrf = lr .and. gpu_lr_fast()
    lrg = (.not. lr) .and. (.not. glob_std) .and. gpu_lr_gen_ok(n_op)    ! P2.6.1: delayed general vertex (G = G0 - X Y^T kept)
    if (lrg) then
       ! the delayed general decision needs every computed flavour general (rank > 1 or N > 1); a rank-1 N = 1 vertex
       ! (e.g. continuous HS, type > 2) reads / writes raw G_d, which must be current: flush (issue #224)
       do nf_eff = 1, N_FL_eff
          nf = Calc_Fl_map(nf_eff)
          if (.not. (Op_V(n_op,nf)%N_non_zero > 1 .or. (Op_V(n_op,nf)%N_non_zero == 1 .and. Op_V(n_op,nf)%N > 1))) lrg = .false.
       enddo
    endif
    if (.not. (lr .or. lrg)) call gpu_lr_flush_all(2)   ! standard update of this site: G_d must be current
    if (.not. nsigma_new_made) then
       Call nsigma_new%make(1,1)
       nsigma_new_made = .true.
    endif
    if (.not. allocated(l_gb)) allocate(l_gb(V_NMAX,V_NMAX,N_FL), l_Dl(V_NMAX,N_FL), l_Delta(N_FL), l_gpp(N_FL), l_gen(N_FL))
    Ratio_fl = cmplx(1.d0,0.d0,kind(0.d0)); l_Delta = cmplx(0.d0,0.d0,kind(0.d0)); l_gpp = l_Delta

    ! Compute the ratio (Upgrade2)
    nf = 1
    nsigma_new%f(1,1)  = hs_new(1)
    nsigma_new%t(1)    = Op_V(n_op,nf)%Type
    Do nf_eff = 1,N_FL_eff
       nf=Calc_Fl_map(nf_eff)
       g_loc = Op_V(n_op,nf)%g
       if (op_v(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
       Z1 = g_loc * ( nsigma_new%Phi(1,1) -  nsigma%Phi(n_op,nt) )
       op_dim_nf = Op_V(n_op,nf)%N_non_zero
       ! P2.6.1: general vertex (rank > 1 or N > 1): the r x r block, Upgrade2's Mat and determinant branches
       l_gen(nf) = (op_dim_nf > 1 .or. (op_dim_nf == 1 .and. Op_V(n_op,nf)%N > 1))
       if (l_gen(nf)) then
          if (lrg) then
             call gpu_lr_gen_block(nf, n_op, op_dim_nf, l_gb(1:op_dim_nf,1:op_dim_nf,nf))
          else
             call rk_block(nf, n_op, op_dim_nf, l_gb(1:op_dim_nf,1:op_dim_nf,nf))
          endif
          do m = 1, op_dim_nf
             myexp = exp( Z1* Op_V(n_op,nf)%E(m) )
             Z = myexp - 1.d0
             l_Dl(m,nf) = Z
             do k = 1, op_dim_nf
                Mat(k,m) = - Z * l_gb(k,m,nf)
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
          if (lr) then
             ! delayed / submatrix (gpu_lowrank_mod): G(p,p) of G0 + pending update, one device region, one D->H
             call gpu_lr_gpp(nf, nf_eff, p1, l_gpp(nf_eff))
          else
             call Sync_to_host('G diagonal element', 1, G_d(p1,p1,nf))
             upd_cnt(5) = upd_cnt(5) + 1
             l_gpp(nf_eff) = G_d(p1,p1,nf)
          endif
          myexp = exp( Z1* Op_V(n_op,nf)%E(1) )
          Z = myexp - 1.d0
          l_Delta(nf_eff) = Z
          Mat11 = - Z * l_gpp(nf_eff)
          Mat11 = myexp + Mat11
          D_mat = Mat11
       endif
       Ratio_fl(nf) =  D_Mat * exp( Z1*Op_V(n_op,nf)%alpha )
    Enddo

    ! Fill the non-calculated flavours, as Upgrade2
    if (reconstruction_needed) call ham%weight_reconstruction(Ratio_fl)

    Ratiotot = Product(Ratio_fl)
    nf = 1
    Ratiotot = (Ratiotot**dble(N_SUN)) * nsigma_new%Gama(1,1)/nsigma%Gama(n_op,nt)
    ratio(1) = Ratiotot * prev(1)
    upd_cnt(1) = upd_cnt(1) + 1
    glob_std = .false.
  end Subroutine Gpu_local_ratio

!> Operation accept (the accepted branch of the former site_update): the update of G_d of the proposal of the last
!> Gpu_local_ratio, then the field on the host and the device copy nsigma_d (one scalar H->D).
  Subroutine Gpu_local_accept(G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
    Implicit none
    Integer, intent(in) :: n, nfl, nw, n_op, nt
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(in) :: hs_new(nw)
    Logical, intent(in) :: acc(nw), explicit_g

    Complex (Kind=Kind(0.d0)) :: vii, xv, Zg
    Complex (Kind=Kind(0.d0)) :: Xm(V_NMAX,V_NMAX), Tm(V_NMAX,V_NMAX)
    Integer :: nf, nf_eff, op_dim_nf, p1, r2
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_accept_host(G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
       else
          call Lowrank_accept_slot(G, n, nfl, nw, n_op, nt, hs_new, acc, explicit_g)
       endif
       return
    endif
    if (.not. acc(1)) return
    glob_std = explicit_g
    vtx_acc = .true.
    upd_cnt(2) = upd_cnt(2) + 1
    Do nf_eff = 1,N_FL_eff
       nf=Calc_Fl_map(nf_eff)
       if (l_gen(nf)) then
          op_dim_nf = Op_V(n_op,nf)%N_non_zero
          r2 = op_dim_nf**2
          call rk_xtri(op_dim_nf, l_gb(1:op_dim_nf,1:op_dim_nf,nf), l_Dl(1:op_dim_nf,nf), Xm(1:op_dim_nf,1:op_dim_nf), &
               & Tm(1:op_dim_nf,1:op_dim_nf))
          if (lrg) then
             if (fault_upd) Xm(1:op_dim_nf,1:op_dim_nf) = Xm(1:op_dim_nf,1:op_dim_nf) * (1.d0 + 1.d-6)   ! negative control (G6)
             call gpu_lr_gen_accept(nf, n_op, op_dim_nf, reshape(Xm(1:op_dim_nf,1:op_dim_nf), (/r2/)), &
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
          vii = 1.d0 - l_gpp(nf_eff)
          xv  = l_Delta(nf_eff)/(1.d0 + vii*l_Delta(nf_eff))
          Zg  = - xv
          if (lr) then
             if (fault_upd) xv = xv * (1.d0 + 1.d-6)        ! negative control (ALF_GPU_FAULT=upd, G6)
             call gpu_lr_accept(nf, nf_eff, p1, xv)
          else
             if (fault_upd) Zg = Zg * (1.d0 + 1.d-6)        ! negative control (ALF_GPU_FAULT=upd)
             call k_upd_prep(G_d(1,1,nf), Ndim, Ndim, p1, scr_vec(1,1), scr_vec(1,2))
             call k_upd_geru(G_d(1,1,nf), Ndim, Ndim, real(Zg), aimag(Zg), scr_vec(1,1), scr_vec(1,2))
             upd_cnt(4) = upd_cnt(4) + 2
          endif
       endif
    enddo
    if (lrf) call gpu_lr_commit()           ! delayed fast path: both flavours' accepts in one launch
    ! Flip the spin: host field, and the device copy that the wrap kernels read
    nsigma%f(n_op,nt) = hs_new(1)
    nsigma_d(n_op,nt) = nsigma%f(n_op,nt)
    if (lrf) then
       continue                              ! the device copy is written by the next launch (gpu_lr_defer)
    elseif (.not. fault_nsig) then
       ! one scalar H->D: the device copy of the field must follow the accepted flip (no stale nsigma_d reads)
       call Sync_to_device('field, after an accepted update', 1, nsigma_d(n_op,nt))
       upd_cnt(6) = upd_cnt(6) + 1
    endif
    if (explicit_g .and. gsave_on) call log_field(n_op, nt)
    glob_std = .false.
  end Subroutine Gpu_local_accept

!> Records a field flipped by an explicit update since LOCAL_G_SAVE (the restore re-sends it to the device)
  Subroutine log_field(n_op, nt)
    Implicit none
    Integer, intent(in) :: n_op, nt
    Integer, allocatable :: tmp(:,:)
    if (.not. allocated(flog)) allocate(flog(2,16))
    if (nflog == size(flog,2)) then
       allocate(tmp(2, 2*nflog)); tmp(:,1:nflog) = flog; call move_alloc(tmp, flog)
    endif
    nflog = nflog + 1
    flog(1,nflog) = n_op; flog(2,nflog) = nt
  end Subroutine log_field

!> Operation flush. Device: LOCAL_SLICE_ENTER makes G_d current (g_in), registers the host GR as its mirror and marks the host
!> copy stale; the slice end flushes the delayed / submatrix state; LOCAL_G_SAVE / _RESTORE keep and put back G_d (device
!> to device), the restore also re-sends the fields flipped since the save.
  Subroutine Gpu_local_flush(G, n, nfl, nw, point)
    Implicit none
    Integer, intent(in) :: n, nfl, nw, point
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Integer :: i
    if (nw > 1) then
       if (.not. allocated(wg_g)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       if (any(shape(wg_g) /= shape(G))) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       select case (point)
       case (LOCAL_SLICE_ENTER)
          wg_g(:,:,:,:) = G
          call Sync_to_device('walker group, slice input', size(wg_g), wg_g)
       case (LOCAL_SLICE_BEGIN, LOCAL_SLICE_END, LOCAL_SWEEP_END)
          continue
       case default
          call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
       end select
       return
    endif
    if (point == LOCAL_SLICE_ENTER) then
       if (gpu_upd_enabled()) then
          upd_cnt(10) = upd_cnt(10) + 1
          call g_in(G(:,:,:,1))
          call gpu_set_mirror(G)
          call g_out(G(:,:,:,1))      ! the device copy is the current one from here on
          nflog = 0; gsave_on = .false.
       endif
       return
    endif
    if (.not. gpu_is_g_d(G)) then
       if (host_scheme_is_std()) then
          call Upgrade_flush_host(G, n, nfl, nw, point)
       else
          call Lowrank_flush_slot(G, n, nfl, nw, point)
       endif
       return
    endif
    select case (point)
    case (LOCAL_SLICE_BEGIN)
       call up_tic(UP_SEQ)
    case (LOCAL_SLICE_END, LOCAL_SWEEP_END)
       call gpu_lr_flush_all(2)         ! delayed / submatrix: G_d must be current at the end of the slice
       call up_sync_toc(UP_SEQ)
    case (LOCAL_G_SAVE)
       call gpu_lr_flush_all(2)
       call g_backup(.true.)
       nflog = 0; gsave_on = .true.
    case (LOCAL_G_RESTORE)
       if (.not. fault_gtau) call g_backup(.false.)
       do i = 1, nflog
          nsigma_d(flog(1,i), flog(2,i)) = nsigma%f(flog(1,i), flog(2,i))
          call Sync_to_device('field, global tau move', 1, nsigma_d(flog(1,i), flog(2,i)))
          upd_cnt(6) = upd_cnt(6) + 1
       enddo
       nflog = 0; gsave_on = .false.
    case default                        ! LOCAL_FLUSH_NOW
       call gpu_lr_flush_all(2)
    end select
  end Subroutine Gpu_local_flush

!> Optional operation pass: the device vertex blocks (gpu_vxblock_mod) do the whole vertex loop of the slice, with their own
!> proposals, decisions (Replay_force) and accounting, in the random-number order of the host loop. done = .false. when
!> the blocks are not active (or G is host data): the caller runs the per-vertex loop.
  Subroutine Gpu_local_pass(G, n, nfl, nw, nt, n1, n2, dir, phase, propose_s0, done)
    Implicit none
    Integer, intent(in) :: n, nfl, nw, nt, n1, n2, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(n, n, nfl, nw)
    Complex (Kind=Kind(0.d0)), intent(inout) :: phase(nw)
    Logical, intent(in) :: propose_s0
    Logical, intent(out) :: done
    done = .false.
    if (nw > 1) then
       call gpu_group_pass(n1, n2, nt, dir, phase, nw, propose_s0)
       if (dir > 0) then
          call Sync_to_host('walker group, up local pass', size(wg_g), wg_g)
          G = wg_g
       endif
       done = .true.
       return
    endif
    if (.not. gpu_is_g_d(G)) return
    if (.not. gpu_vxb_on(.true., gpu_lr_mode())) return
    call gpu_vxb_pass(n1, n2, nt, dir, phase(1), propose_s0)
    done = .true.
  end Subroutine Gpu_local_pass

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
