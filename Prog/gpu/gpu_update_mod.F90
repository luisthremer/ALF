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
!> GPU port (P2.4 step 1c): WRAPGRUP / WRAPGRDO on a device-resident Green function.  The per-site
!> wraps and the rank-1 update run on the device, the small ratio block and the accept/reject decision on the host, with
!> the random numbers drawn in exactly ALF's order, so that for the same compiler and seeds the trajectory is the CPU
!> one until round-off first changes a decision.  Compiled only with -DALF_GPU; entered from Wrapgr_mod through guarded
!> early branches.
!>
!> Per site and flavour (nf):
!>   1. wrap: Op_Wrapup/Op_Wrapdo (N_Type 1) of operator n, one fused kernel launch for N = 1 operators (rows and columns
!>      of the one site together, rows before columns for the corner element as in ALF), else the 204 two-kernel routine.
!>      Non-diagonal / type-4 operators (P2.6.1): dense-block kernels of gpu_wrap_mod (nd_wrap), N_Type 1 and, after the update
!>      (WRAPGRUP) / before it (WRAPGRDO), N_Type 2 as in Wrapgr_mod; N_Type 2 does nothing for a diagonal operator.
!>   2. ratio (host, the code of Upgrade2): needs G(P(a),P(b),nf), a, b <= r = N_non_zero: one complex element D->H per
!>      flavour for r = 1, N = 1, else the r x r block (one gather kernel, one D->H).  Op_V%alpha and exp(Z1*E) are host data.
!>   3. decision (host): ranf_wrap() drawn at the same point as Upgrade2 (after the T0 test of WRAPGR).
!>   4. accept: per flavour 2 launches (copy the column G(:,P) and the row y = (-G(P,:), 1-G(P,P) at P) into scratch, then
!>      G += Zg * x y^T, the ZGERU of Upgrade2 for op_dim 1), then the field value on the host and one scalar H->D copy
!>      of nsigma_d(n,t) (the wrap kernels read the field on the device, so it must not go stale).
!>   Rank r > 1 or N > 1 (P2.6.1, port of gpu-port ticket 401-A): G <- G - (G(:,P) X) (Tri^T R), R = E_P^T - G(P,:), with
!>   the r x r factors X = x_v(P,:) and Tri (y_v = R^T Tri) of Upgrade2's recursion (host, rk_xtri), one H->D, two kernels.
!>   Upgrade2's grouping, not the Woodbury form G(:,P) W R with W = X Tri^T: that form loses ~30x in Precision Green for the
!>   type-4 J vertices of Spin_Peierls 12x12 (KNOWN_ISSUES G10; the CPU delayed/submatrix updates use it and show the same).
!>
!> Global tau moves (P2.6): gpu_random_update mirrors Wrapgr_Random_update (model proposal on the host, standard device wraps
!> and updates, INTERMEDIATE / FINAL modes of Upgrade2, device copy of G for a rejected multi-flip move); gpu_placegr mirrors
!> Wrapgr_PlaceGR, also for the H5 placement around a partial sequential range.
!>
!> G is device-authoritative while the sweep runs: WRAPGRUP/DO copy the host GR to G_d only when the device copy is not current
!> (g_in) and leave the host GR stale (g_out).  The stabilisation (gpu_stab_mod, step 1d) keeps G on the device; the sweep
!> (qmc_sweep_mod) fetches it (gpu_g_host) before each host reader of GR, and host code that writes GR calls gpu_g_host_wrote.
!>
!> Environment (debug runs): ALF_GPU_NOUPDATE=1 keeps the host WRAPGRUP/DO in a GPU build; ALF_GPU_FAULT=upd|nsig injects a
!> fault into the device update, ALF_GPU_FAULT=gtau skips the G restore of a rejected multi-flip global tau move (negative controls).
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_update_mod

  Use iso_fortran_env, only: output_unit, error_unit, int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Fields_mod, only: fields
  Use Hamiltonian_main, only: calc_fl_map, ham, n_fl, n_fl_eff, n_sun, ndim, nsigma, op_v, reconstruction_needed
  Use Control, only: Control_upgrade, Control_upgrade_eff
  Use Random_Wrap, only: ranf_wrap
  Use replay_mod, only: replay_mode, Replay_decision, REPLAY_LOCAL
  Use Natural_Constants, only: Eps_small
  Use device_memory_mod, only: Dev_map_gstore, Dev_map_rank, Dev_unmap_gstore, Dev_unmap_rank, g_d, nsigma_d, scr_vec, v_exp, &
       &                       v_meta, v_type, v_nmax, rk_g, rk_w, rk_c, rk_t, rk_p, G_st_d, Sync_to_device, Sync_to_host, &
       &                       Sync_to_device_i
  Use gpu_state_mod, only: g_dev_ok, g_host_ok, gpu_active, gpu_env_is, info_line, upd_cnt, v_nd
  Use MyMats, only: Det
#if defined(ALF_LA_HIP)
  Use alf_hipk_mod, only: hk_enabled, hk_rk_gpp, hk_rk_accept
#endif
  Use gpu_wrap_mod, only: gpu_Vop_wrap
  Use accelerate_mod, only: Propagate_slice
  Use gpu_lowrank_mod, only: gpu_lr_accept, gpu_lr_blk_enter, gpu_lr_blk_leave, gpu_lr_blockmode, gpu_lr_commit, &
       & gpu_lr_defer, gpu_lr_fast, gpu_lr_flush, gpu_lr_flush_all, gpu_lr_gpp, gpu_lr_mode, gpu_lr_site_ok, &
       & gpu_lr_step_down, gpu_lr_step_up, gpu_lr_wrap, gpu_lr_gen_ok, gpu_lr_gen_wrap, gpu_lr_gen_block, gpu_lr_gen_accept
  Use gpu_uprof_mod, only: up_on, up_tic, up_toc, up_sync_toc, up_report, UP_HOP, UP_SEQ
  Use gpu_vxb_mod, only: gpu_vxb_on, gpu_vxb_pass, gpu_vxb_finalize

  Implicit none

  Private
  Public :: gpu_upd_enabled, gpu_set_host_sweep, gpu_g_host, gpu_g_host_wrote, gpu_wrapgrup, gpu_wrapgrdo, gpu_upd_finalize

  Logical, Save :: checked = .false., enabled = .false.
  Logical, Save :: fault_upd = .false., fault_nsig = .false.     ! negative controls ALF_GPU_FAULT=upd|nsig (debug runs only)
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
          if (gpu_env_is('ALF_GPU_NOUPDATE', '1')) then
             enabled = .false.
             call info_line('GPU update path: DISABLED by ALF_GPU_NOUPDATE=1, host WRAPGRUP/DO')
          else
             call info_line('GPU update path: ACTIVE (device wraps and local updates, host decision; G stays on the device)')
             fault_upd  = gpu_env_is('ALF_GPU_FAULT', 'upd')
             fault_nsig = gpu_env_is('ALF_GPU_FAULT', 'nsig')
             fault_gtau = gpu_env_is('ALF_GPU_FAULT', 'gtau')
          endif
       endif
       checked = .true.
    endif
    gpu_upd_enabled = enabled .and. .not. host_sweep
  end function gpu_upd_enabled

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
    !$omp target teams distribute parallel do private(sp, za, zb)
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
    !$omp target teams distribute parallel do collapse(2)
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
    !$omp target teams distribute parallel do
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
    !$omp target teams distribute parallel do collapse(2) private(tmp, Zg)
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
#if defined(ALF_LA_HIP)
    if (hk_enabled()) then
       call hk_rk_gpp(G, ld, P, r, buf)
       return
    endif
#endif
    !$omp target teams distribute parallel do collapse(2)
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
    !$omp target teams distribute parallel do private(a, b, acc, rb)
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
    !$omp target teams distribute parallel do collapse(2) private(a, acc)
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

!--------------------------------------------------------------------
!> Wrapgr_PlaceGR on the device: G(tau, m) -> G(tau, m1), the same wrap order (upward: N_Type 1 of all flavours, then
!> N_Type 2; downward: N_Type 2, then N_Type 1).  The delayed / submatrix state is flushed first; standard wraps only.
  Subroutine gpu_placegr(m, m1, nt)
    Implicit none
    Integer, intent(in) :: m, m1, nt
    Integer :: n, nf, nf_eff
    Logical :: std0
    if (m == m1) return
    if (.not. glob_std) call gpu_lr_flush_all(2)
    std0 = glob_std
    glob_std = .true.
    if (m1 > m) then
       do n = m+1, m1
          do nf_eff = 1, N_FL_eff
             nf = Calc_Fl_map(nf_eff)
             call site_wrap(nf, n, nt, 1)
          enddo
          do nf_eff = 1, N_FL_eff
             nf = Calc_Fl_map(nf_eff)
             call site_wrap2(nf, n, nt, 1)
          enddo
       enddo
    else
       do n = m, m1+1, -1
          do nf_eff = 1, N_FL_eff
             nf = Calc_Fl_map(nf_eff)
             call site_wrap2(nf, n, nt, -1)
          enddo
          do nf_eff = 1, N_FL_eff
             nf = Calc_Fl_map(nf_eff)
             call site_wrap(nf, n, nt, -1)
          enddo
       enddo
    endif
    glob_std = std0
  end subroutine gpu_placegr

!--------------------------------------------------------------------
!> Upgrade2 for the device-resident G: same ratio code, the decision draw at the same point, the update on the device.
!> Mode FINAL with Prev_Ratiotot = 1 unless prev / inter are given (global tau moves: inter = .true. is mode INTERMEDIATE,
!> prev the running Prev_Ratiotot).
  Subroutine site_update(N_op, NT, PHASE, Hs_new, S0_ratio, T0_proposal_ratio, toggle, prev, inter)
    Implicit none
    Integer, intent(in) :: N_op, NT
    Complex (Kind=Kind(0.d0)), intent(inout) :: PHASE
    Complex (Kind=Kind(0.d0)), intent(in) :: Hs_new
    Real (Kind=Kind(0.d0)), intent(in) :: S0_ratio, T0_proposal_ratio
    Logical, intent(inout) :: toggle
    Complex (Kind=Kind(0.d0)), intent(inout), optional :: prev
    Logical, intent(in), optional :: inter

    Complex (Kind=Kind(0.d0)) :: Ratio(N_FL), Ratiotot, Z1, Prev_Ratiotot, Delta(N_FL), gpp(N_FL)
    Complex (Kind=Kind(0.d0)) :: Z, D_Mat, myexp, g_loc, Mat11, vii, xv, Zg, s1, s2
    Complex (Kind=Kind(0.d0)) :: gb(V_NMAX,V_NMAX,N_FL), Dl(V_NMAX,N_FL), Mat(V_NMAX,V_NMAX)
    Complex (Kind=Kind(0.d0)) :: Xm(V_NMAX,V_NMAX), Tm(V_NMAX,V_NMAX)
    Real (Kind=Kind(0.d0)) :: Weight, ranf_val
    Integer :: nf, nf_eff, op_dim_nf, p1, m, k, r2
    Logical :: lr, lrf, lrg, gen(N_FL), im

    toggle = .false.
    im = .false.
    if (present(inter)) im = inter
    if (im .and. .not. present(prev)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    lr = ( gpu_lr_mode() /= 0 .and. .not. glob_std )
    if (lr) lr = gpu_lr_site_ok(N_op)
    lrf = lr .and. gpu_lr_fast()
    lrg = (.not. lr) .and. (.not. glob_std) .and. gpu_lr_gen_ok(N_op)    ! P2.6.1: delayed general vertex (G = G0 - X Y^T kept)
    if (.not. (lr .or. lrg)) call gpu_lr_flush_all(2)   ! standard update of this site: G_d must be current
    if (.not. nsigma_new_made) then
       Call nsigma_new%make(1,1)
       nsigma_new_made = .true.
    endif
    Prev_Ratiotot = cmplx(1.d0,0.d0,kind(0.d0))
    if (present(prev)) Prev_Ratiotot = prev
    Ratio = cmplx(1.d0,0.d0,kind(0.d0)); Delta = cmplx(0.d0,0.d0,kind(0.d0)); gpp = Delta

    ! Compute the ratio (Upgrade2)
    nf = 1
    nsigma_new%f(1,1)  = Hs_new
    nsigma_new%t(1)    = Op_V(n_op,nf)%Type
    Do nf_eff = 1,N_FL_eff
       nf=Calc_Fl_map(nf_eff)
       g_loc = Op_V(n_op,nf)%g
       if (op_v(n_op,nf)%get_g_t_alloc()) g_loc = Op_V(n_op,nf)%g_t(nt)
       Z1 = g_loc * ( nsigma_new%Phi(1,1) -  nsigma%Phi(n_op,nt) )
       op_dim_nf = Op_V(n_op,nf)%N_non_zero
       ! P2.6.1: general vertex (rank > 1 or N > 1): the r x r block, Upgrade2's Mat and determinant branches
       gen(nf) = (op_dim_nf > 1 .or. (op_dim_nf == 1 .and. Op_V(n_op,nf)%N > 1))
       if (gen(nf)) then
          if (lrg) then
             call gpu_lr_gen_block(nf, n_op, op_dim_nf, gb(1:op_dim_nf,1:op_dim_nf,nf))
          else
             call rk_block(nf, n_op, op_dim_nf, gb(1:op_dim_nf,1:op_dim_nf,nf))
          endif
          do m = 1, op_dim_nf
             myexp = exp( Z1* Op_V(n_op,nf)%E(m) )
             Z = myexp - 1.d0
             Dl(m,nf) = Z
             do k = 1, op_dim_nf
                Mat(k,m) = - Z * gb(k,m,nf)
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
             call gpu_lr_gpp(nf, nf_eff, p1, gpp(nf_eff))
          else
             call Sync_to_host('G diagonal element', 1, G_d(p1,p1,nf))
             upd_cnt(5) = upd_cnt(5) + 1
             gpp(nf_eff) = G_d(p1,p1,nf)
          endif
          myexp = exp( Z1* Op_V(n_op,nf)%E(1) )
          Z = myexp - 1.d0
          Delta(nf_eff) = Z
          Mat11 = - Z * gpp(nf_eff)
          Mat11 = myexp + Mat11
          D_mat = Mat11
       endif
       Ratio(nf) =  D_Mat * exp( Z1*Op_V(n_op,nf)%alpha )
    Enddo

    ! Fill the non-calculated flavours, as Upgrade2
    if (reconstruction_needed) call ham%weight_reconstruction(Ratio)

    Ratiotot = Product(Ratio)
    nf = 1
    Ratiotot = (Ratiotot**dble(N_SUN)) * nsigma_new%Gama(1,1)/nsigma%Gama(n_op,nt)
    if (im) then
       Weight = 1.5D0
       prev = Prev_Ratiotot*Ratiotot
    else
       Ratiotot = Ratiotot * Prev_Ratiotot
       Weight = S0_ratio * T0_proposal_ratio * abs(  real(Phase * Ratiotot, kind=Kind(0.d0))/real(Phase,kind=Kind(0.d0)) )
    endif

    upd_cnt(1) = upd_cnt(1) + 1
    ranf_val = ranf_wrap()
    if (replay_mode /= 0) call Replay_decision(REPLAY_LOCAL, Weight, ranf_val)
    if ( Weight > ranf_val )  Then
       toggle = .true.
       upd_cnt(2) = upd_cnt(2) + 1
       if (.not. im) Phase = Phase * Ratiotot/sqrt(Ratiotot*conjg(Ratiotot))
       Do nf_eff = 1,N_FL_eff
          nf=Calc_Fl_map(nf_eff)
          if (gen(nf)) then
             op_dim_nf = Op_V(n_op,nf)%N_non_zero
             r2 = op_dim_nf**2
             call rk_xtri(op_dim_nf, gb(1:op_dim_nf,1:op_dim_nf,nf), Dl(1:op_dim_nf,nf), Xm(1:op_dim_nf,1:op_dim_nf), &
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
#if defined(ALF_LA_HIP)
             if (hk_enabled()) then
                call hk_rk_accept(G_d(1,1,nf), Ndim, Ndim, rk_p, op_dim_nf, rk_w, rk_c, rk_t)
             else
#endif
             call k_rk_prep(G_d(1,1,nf), Ndim, Ndim, rk_p, op_dim_nf, rk_w, rk_c, rk_t)
             call k_rk_upd(G_d(1,1,nf), Ndim, Ndim, op_dim_nf, rk_c, rk_t)
#if defined(ALF_LA_HIP)
             endif
#endif
             upd_cnt(4) = upd_cnt(4) + 2
          elseif (Op_V(n_op,nf)%N_non_zero > 0) then
             p1 = Op_V(n_op,nf)%P(1)
             ! u = Delta, v(P) = 1 - G(P,P): x_v = u/(1 + v u), ZGERU alpha = -x_v(P)
             vii = 1.d0 - gpp(nf_eff)
             xv  = Delta(nf_eff)/(1.d0 + vii*Delta(nf_eff))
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
       nsigma%f(n_op,nt) = nsigma_new%f(1,1)
       nsigma_d(n_op,nt) = nsigma%f(n_op,nt)
       if (lrf) then
          continue                              ! the device copy is written by the next launch (gpu_lr_defer)
       elseif (.not. fault_nsig) then
          ! one scalar H->D: the device copy of the field must follow the accepted flip (no stale nsigma_d reads)
          call Sync_to_device('field, after an accepted update', 1, nsigma_d(n_op,nt))
          upd_cnt(6) = upd_cnt(6) + 1
       endif
    endif

    if (.not. im) then
       Call Control_upgrade(toggle)
       Call Control_upgrade_eff(toggle)
    endif
  End Subroutine site_update

!--------------------------------------------------------------------
!> Wrapgr_Random_update on the device-resident G: the model proposes on the host (Global_move_tau, fields current there),
!> per flip gpu_placegr, Op_Wrapup N_Type 1, site_update (INTERMEDIATE for all flips but the last, FINAL for the last),
!> Op_Wrapup N_Type 2; a rejected move with Flip_length > 1 restores G from the device copy G_st_d and the fields (host and
!> nsigma_d).  Same random numbers in the same order as the CPU.  On return G is at m.
  Subroutine gpu_random_update(m, nt, PHASE, N_Global_tau)
    Implicit none
    Integer, intent(inout) :: m
    Integer, intent(in) :: nt, N_Global_tau
    Complex (Kind=Kind(0.d0)), intent(inout) :: PHASE

    Integer :: n, Flip_length, nf, nf_eff, ng_c, Flip_count
    Real (Kind=Kind(0.d0)) :: T0_Proposal_ratio, S0_ratio
    Complex (Kind=Kind(0.d0)) :: Prev_Ratiotot
    Logical :: Acc
    Integer, allocatable :: Flip_list(:)
    Complex (Kind=Kind(0.d0)), allocatable :: Flip_value(:), Flip_value_st(:)
    Real (Kind=Kind(0.d0)), parameter :: Zero = Eps_small

    Allocate ( Flip_list(Size(Op_V,1)), Flip_value(Size(Op_V,1)), Flip_value_st(Size(Op_V,1)) )
    call gpu_lr_flush_all(2)
    glob_std = .true.
    Acc = .false.
    Do ng_c = 1,N_Global_tau
       Call ham%Global_move_tau(T0_Proposal_ratio, S0_ratio, Flip_list, Flip_length, Flip_value, nt)
       If ( T0_Proposal_ratio > Zero ) Then
          Call sort_flips(Flip_length, Flip_list, Flip_value)
          Do Flip_count = 1, Flip_length-1
             Flip_value_st(Flip_count) = nsigma%f( Flip_list(Flip_count), nt )
          Enddo
          Prev_Ratiotot = cmplx(1.d0,0.d0,kind(0.d0))
          Do Flip_count = 1,Flip_length
             n = Flip_list(Flip_count)
             call gpu_placegr(m, n-1, nt)
             If ( Flip_count == 1 .and. Flip_length > 1 ) call g_backup(.true.)
             Do nf_eff = 1, N_FL_eff
                nf = Calc_Fl_map(nf_eff)
                call site_wrap(nf, n, nt, 1)
             enddo
             call site_update(n, nt, PHASE, Flip_value(Flip_count), S0_ratio, T0_Proposal_ratio, Acc, &
                  & Prev_Ratiotot, Flip_count < Flip_length)
             Do nf_eff = 1, N_FL_eff
                nf = Calc_Fl_map(nf_eff)
                call site_wrap2(nf, n, nt, 1)
             enddo
             m = n
          enddo
          If ( .not. Acc .and. Flip_length > 1 ) then
             if (.not. fault_gtau) call g_backup(.false.)
             m = Flip_list(1) - 1
             Do Flip_count = 1, Flip_length-1
                n = Flip_list(Flip_count)
                nsigma%f(n, nt) = Flip_value_st(Flip_count)
                nsigma_d(n, nt) = nsigma%f(n, nt)
                call Sync_to_device('field, global tau move', 1, nsigma_d(n,nt))
                upd_cnt(6) = upd_cnt(6) + 1
             Enddo
          Endif
       endif
    Enddo
    glob_std = .false.
    Deallocate ( Flip_list, Flip_value, Flip_value_st )
  end Subroutine gpu_random_update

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

!> Wrapgr_sort_value (Wrapgr_mod uses this module): bubble sort of Flip_list, Flip_value follows
  Subroutine sort_flips(Flip_length, Flip_list, Flip_value)
    Implicit none
    Integer, intent(in) :: Flip_length
    Integer, intent(inout) :: Flip_list(:)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Flip_value(:)
    Integer :: swaps, nc, temp
    Complex (Kind=Kind(0.d0)) :: X
    if ( Flip_length == 1 ) return
    do
       swaps = 0
       do nc = 1, (Flip_length - 1)
          if ( Flip_list(nc) > Flip_list(nc+1) ) then
             temp            = Flip_list(nc)
             Flip_list(nc)   = Flip_list(nc+1)
             Flip_list(nc+1) = temp
             X                = Flip_value(nc)
             Flip_value(nc)   = Flip_value(nc+1)
             Flip_value(nc+1) = X
             swaps = swaps + 1
          end if
       end do
       if ( swaps == 0 ) exit
    end do
  end Subroutine sort_flips

!--------------------------------------------------------------------
!> WRAPGRUP of Wrapgr_mod on the device: G(tau) -> G(tau+1) with the sequential updates of slice tau+1.
!> Global tau moves (N_Global_tau > 0) after the sequential range, as WRAPGRUP; Global_moves run as the host Global_Updates (main.F90), MALA in the sweep as host sweeps.
  Subroutine gpu_wrapgrup(GR, NTAU, PHASE, Propose_S0, Nt_sequential_start, Nt_sequential_end, N_Global_tau)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: GR(:,:,:)
    Complex (Kind=Kind(0.d0)), intent(inout) :: PHASE
    Integer, intent(in) :: NTAU
    Logical, intent(in) :: Propose_S0
    Integer, intent(in) :: Nt_sequential_start, Nt_sequential_end, N_Global_tau

    Integer :: nf, nf_eff, NTAU1, n, m
    Complex (Kind=Kind(0.d0)) :: HS_New
    Real (Kind=Kind(0.d0)) :: T0_proposal, T0_Proposal_ratio, S0_ratio
    Logical :: Acc, toggle1, fast_lr, bm, vxb

    upd_cnt(10) = upd_cnt(10) + 1
    fast_lr = gpu_lr_fast()
    bm = gpu_lr_blockmode()
    NTAU1 = NTAU + 1
    call g_in(GR)
    if (up_on()) call up_tic(UP_HOP)
    ! Wrap up with B(tau1): the hopping through the slot, on G_d (a walker group of one)
    call Propagate_slice(G_d, Ndim, N_FL, 1, ntau1, +1)
    ! G is at m = 0; the sequential range starts at m = Nt_sequential_start - 1 (KNOWN_ISSUES.md, H5)
    if (Nt_sequential_end >= Nt_sequential_start) call gpu_placegr(0, Nt_sequential_start-1, ntau1)
    call up_sync_toc(UP_HOP)
    call up_tic(UP_SEQ)
    ! P2.11: device vertex blocks (whole vertex update on the device, delayed rank-k update per block)
    vxb = (.not. glob_std) .and. gpu_vxb_on(.true., gpu_lr_mode())
    if (vxb) call gpu_vxb_pass(Nt_sequential_start, Nt_sequential_end, ntau1, 1, PHASE, Propose_S0)
    Do n = Nt_sequential_start,Nt_sequential_end
       if (vxb) exit
       if (bm) then
          call gpu_lr_blk_enter(n, Nt_sequential_end, 1, ntau1, .true.)   ! submatrix block mode: host block, wrap on the host copy
       elseif (fast_lr) then
          call gpu_lr_step_up(n, ntau1)             ! wrap + gather / G(p,p) of all flavours, one launch (old field)
       else
          Do nf_eff = 1, N_FL_eff
             nf=Calc_Fl_map(nf_eff)
             call site_wrap(nf, n, ntau1, 1)           ! Op_Wrapup, N_Type 1 (reads nsigma_d(n,ntau1), the old field)
          enddo
       endif
       nf = 1
       T0_proposal       = 1.5D0
       T0_Proposal_ratio = 1.D0
       Hs_New =   nsigma%flip(n,ntau1)
       S0_ratio          = ham%S0(n,ntau1, Hs_New )
       if ( Propose_S0 ) then
          If ( Op_V(n,nf)%type == 1)  then
             T0_proposal       = 1.d0 - 1.d0/(1.d0+S0_ratio)
             T0_Proposal_ratio = 1.d0/S0_ratio
          endif
       Endif
       Acc = .false.
       If ( T0_proposal > ranf_wrap() ) Then
          call site_update(n, ntau1, PHASE, HS_new, S0_ratio, T0_Proposal_ratio, Acc)
       else
          toggle1 = .false.
          Call Control_upgrade_eff(toggle1)
       Endif
       if (bm) then
          call gpu_lr_blk_leave(n, ntau1, .false.)
       elseif (fast_lr) then
          call gpu_lr_defer(n, ntau1, Acc, .false.)
       endif
       ! Op_Wrapup with N_Type 2 (P2.6.1: non-diagonal operators; nothing for diagonal ones)
       if (.not. (bm .or. fast_lr)) then
          Do nf_eff = 1, N_FL_eff
             nf=Calc_Fl_map(nf_eff)
             call site_wrap2(nf, n, ntau1, 1)
          enddo
       endif
    Enddo
    call gpu_lr_flush_all(2)                    ! delayed / submatrix: G_d must be current at the end of the slice
    call up_sync_toc(UP_SEQ)
    m = 0
    if (Nt_sequential_end >= Nt_sequential_start) m = Nt_sequential_end
    if (N_Global_tau > 0) call gpu_random_update(m, ntau1, PHASE, N_Global_tau)
    ! G leaves at m = Size(Op_V,1) (KNOWN_ISSUES.md, H5)
    call gpu_placegr(m, Size(Op_V,1), ntau1)
    call g_out(GR)
  end Subroutine gpu_wrapgrup

!--------------------------------------------------------------------
!> WRAPGRDO of Wrapgr_mod on the device: updates of slice tau, then G(tau) -> G(tau-1).
  Subroutine gpu_wrapgrdo(GR, NTAU, PHASE, Propose_S0, Nt_sequential_start, Nt_sequential_end, N_Global_tau)
    Implicit none
    Complex (Kind=Kind(0.d0)), intent(inout) :: GR(:,:,:)
    Complex (Kind=Kind(0.d0)), intent(inout) :: PHASE
    Integer, intent(in) :: NTAU
    Logical, intent(in) :: Propose_S0
    Integer, intent(in) :: Nt_sequential_start, Nt_sequential_end, N_Global_tau

    Integer :: nf, nf_eff, n, m, m1
    Complex (Kind=Kind(0.d0)) :: HS_New
    Real (Kind=Kind(0.d0)) :: T0_proposal, T0_Proposal_ratio, S0_ratio
    Logical :: Acc, toggle1, fast_lr, bm, vxb

    upd_cnt(10) = upd_cnt(10) + 1
    fast_lr = gpu_lr_fast()
    bm = gpu_lr_blockmode()
    call g_in(GR)
    m = Size(Op_V,1)
    if (N_Global_tau > 0) call gpu_random_update(m, ntau, PHASE, N_Global_tau)
    m1 = 0
    if (Nt_sequential_end >= Nt_sequential_start) m1 = Nt_sequential_end
    if (up_on()) call up_tic(UP_HOP)
    call gpu_placegr(m, m1, ntau)
    call up_sync_toc(UP_HOP)
    call up_tic(UP_SEQ)
    vxb = (.not. glob_std) .and. gpu_vxb_on(.true., gpu_lr_mode())
    if (vxb) call gpu_vxb_pass(Nt_sequential_start, Nt_sequential_end, ntau, -1, PHASE, Propose_S0)
    Do n =  Nt_sequential_end, Nt_sequential_start, -1
       if (vxb) exit
       ! Op_Wrapdo with N_Type 2 (P2.6.1: non-diagonal operators; nothing for diagonal ones)
       if (.not. (bm .or. fast_lr)) then
          Do nf_eff = 1, N_FL_eff
             nf=Calc_Fl_map(nf_eff)
             call site_wrap2(nf, n, ntau, -1)
          enddo
       endif
       if (bm) then
          call gpu_lr_blk_enter(n, Nt_sequential_start, -1, ntau, .false.)
       elseif (fast_lr) then
          call gpu_lr_step_down(n, ntau)   ! deferred wrap of the previous vertex + gather / G(p,p), one launch
       endif
       nf = 1
       T0_proposal       = 1.5D0
       T0_Proposal_ratio = 1.D0
       HS_new            = nsigma%flip(n,ntau)
       S0_ratio          = ham%S0(n,ntau,HS_new)
       if ( Propose_S0 ) then
          If ( Op_V(n,nf)%type == 1)  then
             T0_proposal       = 1.d0 - 1.d0/(1.d0+S0_ratio)
             T0_Proposal_ratio = 1.d0/S0_ratio
          endif
       Endif
       Acc = .false.
       If ( T0_proposal > ranf_wrap() ) Then
          call site_update(n, ntau, PHASE, HS_new, S0_ratio, T0_Proposal_ratio, Acc)
       else
          toggle1 = .false.
          Call Control_upgrade_eff(toggle1)
       Endif
       ! the field has changed after the update: Op_Wrapdo N_Type 1 reads the new nsigma_d(n,ntau)
       if (bm) then
          call gpu_lr_blk_leave(n, ntau, .true.)      ! host wrap (final field); the block closes after its last vertex
       elseif (fast_lr) then
          call gpu_lr_defer(n, ntau, Acc, .true.)     ! the wrap follows in the next launch (or the end-of-slice sync)
       else
          Do nf_eff = 1, N_FL_eff
             nf=Calc_Fl_map(nf_eff)
             call site_wrap(nf, n, ntau, -1)
          enddo
       endif
    Enddo
    call gpu_lr_flush_all(2)                    ! delayed / submatrix: flush before the hopping wrap
    call up_sync_toc(UP_SEQ)
    call up_tic(UP_HOP)
    ! G is at m = Nt_sequential_start - 1; the hopping propagation needs m = 0 (KNOWN_ISSUES.md, H5)
    if (Nt_sequential_end >= Nt_sequential_start) call gpu_placegr(Nt_sequential_start-1, 0, ntau)
    call Propagate_slice(G_d, Ndim, N_FL, 1, ntau, -1)    ! the hopping through the slot, on G_d
    call up_sync_toc(UP_HOP)
    call g_out(GR)
  end Subroutine gpu_wrapgrdo


end Module gpu_update_mod
#endif
