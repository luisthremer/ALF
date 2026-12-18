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
!> P2.11: device vertex blocks.  The whole sequential pass of one time slice (WRAPGRUP / WRAPGRDO) for models with
!> non-diagonal vertices that declare a slice-local bare action (S0_slice_local, ADR 0010): every vertex update (wraps, ratio, Metropolis decision, rank-r update) runs on the
!> device, with a delayed rank-k update of G per block of vertices.  No host round trip per vertex.
!> @details
!> Host, once per pass (before any device work): the proposals and random numbers in exactly ALF's order (per vertex
!> nsigma%flip, ham%S0, the T0 draw, the acceptance draw), the field-dependent scalars of the ratio (exp(Z1 E_m),
!> exp(Z1 alpha), Gama) and the partition of the vertices into blocks.  This is valid because a vertex's proposal depends
!> only on its own field, which no other vertex of the pass changes, and ham%S0 of a vertex depends on no other field of
!> the slice (the model declares it: Hamiltonian_main S0_slice_local, ADR 0010).
!> One upload per pass, one download (accept flags, phase) at its end; the host then sets nsigma and the counters.
!>
!> Device, per block (site set S, m = |S| <= MB, every vertex of the block acts on sites in S; R = the other sites):
!>   G is kept as G_SS (Gs, m x m, exact) and A, B, K (m x m), A = B = 1, K = 0 at the start:
!>   G_RS = G0_RS A, G_SR = B G0_SR, G_RR = G0_RR + G0_RS K G0_SR  (G0 = G at the start of the block).
!>   wrap  G <- E G F (E on rows P, F on columns P, Op_Wrapup / Op_Wrapdo N_Type 1 or 2): Gs <- E Gs F, A <- A F, B <- E B.
!>   accept (Upgrade2's rank-r form G <- G - (G(:,P) X)(Tri^T R), R = E_P^T - G(P,:)):  c = Gs(:,P) X, t = Tri^T R_S,
!>         aP = A(:,P) X, bP = Tri^T B(P,:);  Gs -= c t, A -= aP t, B += c bP, K += aP bP (old A, B).
!>   The decision needs only Gs(P,P).  One kernel (one team) runs all vertices of the block; then the flush:
!>   gather C = G0(:,S), Rr = G0(S,:);  TC = C [K | A] (one GEMM);  G += TC(:,1:m) Rr;  BR = B Rr;
!>   G(:,S) = C A, G(S,:) = B Rr, G(S,S) = Gs (two scatter kernels).
!> Derivation and numerical check against the full inverse: development notes phase2/p2_11/block_oracle.py.
!> Selected when Sequential_scheme = "auto" resolves to STANDARD on the device because of non-diagonal vertices
!> (lowrank_update_mod), for models that declare S0_slice_local (ADR 0010); gpu_vxb = .false. switches it off (standard device path).
!> gpu_vxb_m (sites per block, default 64 or what the native kernel fits), gpu_vxb_nt (threads of the block kernel, default 256),
!> gpu_vxb_nat (native block kernel: -1 where the backend has one, 0 never, 1 also on the host backend); acceleration file,
!> all experimental.
!> gpu_vxb_host (stable setting, a list of Hamiltonian names, default empty = off; N_FL = 1; ticket #56): for the models it
!> names, the vertex chain of every block runs on ONE host thread with the same body
!> (alf_vxb_body.h, compiled for the host: alf_vxb_hostexec.cpp) instead of the device kernel: per block one D->H of G0(S,S)
!> (written by the gather kernel into XP) and one H->D of the packed outputs XP = [K | A | B | Gs]; per pass one D->H of the
!> wrap matrices (WM, WI) and one H->D of the fields of the slice (nsigma_d(:,nt)); the decisions (vacc, phase) stay on the host.
!> The flush GEMMs and the scatter are unchanged (they read K, A, B, Gs from XP).
!--------------------------------------------------------------------
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module gpu_vxb_mod

  Use iso_fortran_env, only: int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Fields_mod, only: Fields
  Use Hamiltonian_main, only: Calc_Fl_map, ham, N_FL, N_FL_eff, N_SUN, Ndim, nsigma, Op_V, reconstruction_needed, &
       & S0_slice_local
  Use Control, only: Control_upgrade, Control_upgrade_eff
  Use Random_Wrap, only: ranf_wrap
  Use group_fields_mod, only: Group_select, Group_release, Group_fields_select, Group_fields_release
  Use replay_mod, only: Replay_group_read, Replay_group_check, replay_mode, Replay_force, REPLAY_LOCAL
  Use linalg_mod, only: la_zgemm
  Use lowrank_update_mod, only: Lowrank_device_auto_std
  Use accel_config_mod, only: Accel_declare_flag, Accel_declare_number, Accel_get_int, Accel_get_log, ACCEL_EXPERIMENTAL, &
       &                      ACCEL_STABLE, Accel_declare_text, Accel_get_text
  Use QMC_runtime_var, only: get_ham_name
  Use config_text_mod, only: lower
  Use accel_coverage_mod, only: Coverage_add, COV_ASSISTED
  Use device_memory_mod, only: wg_g, wg_phase, wg_factor, wg_draw, wg_row, wg_col, Sync_to_host_r
  Use device_memory_mod, only: Dev_map_vxblock, Dev_unmap_vxblock, g_d, nsigma_d, V_E, V_exp, V_g, V_M, V_meta, V_NMAX, V_P, &
       &                       V_phi4, V_type, V_U, vrk, vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d, Gs, Bm, &
       &                       KA, CT, RT, TC, BR, WM, WI, XP, Dev_map_vxhost, Dev_unmap_vxhost, Sync_to_device, &
       &                       Sync_to_host, Sync_to_device_r, Sync_to_device_i, Sync_to_host_i
  Use gpu_state_mod, only: info_line, upd_cnt
  Use debug_config_mod, only: Debug_get, Debug_is
  Use QMC_runtime_var, only: get_Sequential_MALA
  Use gpu_wrap_mod, only: nd_factors, nd_work
  Use omp_lib, only: omp_get_thread_num, omp_get_num_threads
#define VXB_NATIVE 1
  Use iso_c_binding, only: c_ptr, c_int, c_loc, c_null_ptr
  Use alf_vxb_mod, only: alf_vxb_maxm, alf_vxb_block_c, alf_vxb_block_host
  Use accel_kernels_mod, only: kn_vxb_init, kn_vxb_stream
  Use gpu_uprof_mod, only: up_tic, up_toc, up_sync_toc, UP_VX_HOST, UP_VX_WMATS, UP_VX_GATHER, UP_VX_VERT, &
       & UP_VX_BLKEND, UP_VX_GEMM, UP_VX_SCATTER, UP_VX_RES

  Implicit none

  Private
  Public :: gpu_group_pass, group_local_launches
  Integer(int64), Save :: group_local_launches = 0
  Public :: gpu_vxb_on, gpu_vxb_pass, gpu_vxb_finalize, Vxb_declare_settings, gpu_vxb_coverage, Vxb_refusal

  Integer, Parameter :: RMAX = 2                ! largest update rank (N_non_zero) of the block kernel
  Integer, Parameter :: NWS = 4                 ! largest operator size N of the block kernel (staged in team memory)
  Integer, Save :: vstate = -1                  ! -1 not decided, 0 off, 1 on
  Integer, Save :: nat_maxm = 0
  Character (len=64), Save :: nat_note = ''
  Integer, Save :: MB = 64, NTH = 256, nvmax = 0, nfl = 0, NW = 1, DBG = 0
  Logical, Save :: nat = .false.              ! the native block kernel (alf_vxb_body.h, wrapped by every backend) is available
#ifdef VXB_NATIVE
  Type (c_ptr), Save :: np(18)                ! device addresses of the arrays of the native kernel (set at the first block)
#endif
  Logical, Save :: np_set = .false.
  Logical, Save :: fault_upd = .false.
  Integer(int64), Save :: n_pass = 0, n_blk = 0

  ! per pass (host + device): vertex n, active flag, accept flag, local slots of P(1:N) per flavour
  ! exp(Z1 E_m) (1:RMAX) and exp(Z1 alpha) (RMAX+1) per flavour; new field; Gama new, Gama old, S0, T0 ratio, acceptance draw
  ! blocks: first / last vertex (position in the pass), sites
  ! wrap matrices of the pass (device only): WM(:,:,1,k,fl,v) = E (rows), WM(:,:,2,k,fl,v) = F (columns) of slot k = 1 (wrap
  ! before the update), 2 (after, rejected), 3 (after, accepted); WI(1:3,k,fl,v) = N, kind (0 none, 1 dense, 2 diagonal), columns first
  ! device work (per flavour index fl = 1..N_FL_eff)
  ! host scratch
  Type (Fields), Save :: fnew
  Logical, Save :: fnew_made = .false.
  Integer, Allocatable, Save :: slot(:)
  ! gpu_vxb_host: the vertex chain on the host (vxb_block_host).  XP(MB,4*MB) host + device, per block [K | A | B | Gs] in the
  ! columns 1:2m | 2m+1:3m | 3m+1:4m (leading dimension MB); on entry its columns 1:m hold G0(S,S) (k_gather_hx); G0h host only
  Logical, Save :: hx_on = .false.
  Complex (Kind=Kind(0.d0)), Allocatable, Save, Target :: G0h(:,:)   ! XP: device_memory_mod

Contains

  !> @brief Stage the independent discrete proposals and run one vertex pass for the group.
  !> @details S0_slice_local and a single visit to each vertex allow all draws before the launch.
  !> The fifth entry of draw is -1 for a natural decision and the forced decision on replay.
  Subroutine gpu_group_pass(n1, n2, nt, dir, phase, nwalk, propose_s0)
    Integer, intent(in) :: n1, n2, nt, dir, nwalk
    Complex (Kind=Kind(0.d0)), intent(inout) :: phase(nwalk)
    Logical, intent(in) :: propose_s0
    Complex (Kind=Kind(0.d0)) :: proposal(n2,nwalk), z
    Real (Kind=Kind(0.d0)) :: ignored
    Integer :: w, n, f, lo, hi, sp, sn, eo, dim, nf, ns
    Logical :: accepted

    if (propose_s0 .or. n1 /= 1 .or. n2 /= size(wg_draw,2)) call Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
    if (.not. fnew_made) then
       call fnew%make(1,1)
       fnew_made = .true.
    endif
    lo = merge(n1,n2,dir > 0)
    hi = merge(n2,n1,dir > 0)
    dim = Ndim
    nf = N_FL
    ns = N_SUN
    do w = 1, nwalk
       call Group_select(w)
       do n = lo, hi, dir
          proposal(n,w) = nsigma%flip(n,nt)
          wg_draw(3,n,w) = ham%S0(n,nt,proposal(n,w))
          ignored = ranf_wrap()  ! proposal always made, as in Wrapgr_pass
          fnew%f(1,1) = proposal(n,w)
          fnew%t(1) = Op_V(n,1)%Type
          wg_draw(1,n,w) = fnew%Gama(1,1)
          wg_draw(2,n,w) = nsigma%Gama(n,nt)
          wg_draw(4,n,w) = ranf_wrap()
          wg_draw(5,n,w) = -1.d0
          wg_draw(6,n,w) = 0.d0
          if (replay_mode == 2) wg_draw(5,n,w) = Replay_group_read()
          sp = nint(real(nsigma%f(n,nt),kind(0.d0)))
          sn = nint(real(proposal(n,w),kind(0.d0)))
          do f = 1, nf
             eo = V_meta(3,n,f) + 1 + V_type(n)
             z = Op_V(n,f)%g*(fnew%Phi(1,1) - nsigma%Phi(n,nt))
             wg_factor(:,f,n,w) = [V_exp(eo+sp), V_exp(eo-sp), V_exp(eo+sn), V_exp(eo-sn), &
                  & exp(z*Op_V(n,f)%E(1)), exp(z*Op_V(n,f)%alpha)]
          enddo
       enddo
       call Group_release(w)
    enddo
    wg_phase(:) = phase
    call Sync_to_device('group phases', nwalk, wg_phase)
    call Sync_to_device('group factors', size(wg_factor), wg_factor)
    call Sync_to_device_r('group proposals', size(wg_draw), wg_draw)
    call group_vertices(dim, nf, ns, lo, hi, dir, nwalk)
    group_local_launches = group_local_launches + 1
    upd_cnt(4) = upd_cnt(4) + 1
    call Sync_to_host('group phases', nwalk, wg_phase)
    call Sync_to_host_r('group decisions', size(wg_draw), wg_draw)
    phase = wg_phase
    do w = 1, nwalk
       call Group_fields_select(w)
       do n = lo, hi, dir
          accepted = wg_draw(5,n,w) > 0.d0
          if (replay_mode == 2) call Replay_group_check(wg_draw(5,n,w),wg_draw(6,n,w),wg_draw(4,n,w))
          call Control_upgrade(accepted)
          call Control_upgrade_eff(accepted)
          upd_cnt(1) = upd_cnt(1) + 1
          if (accepted) then
             upd_cnt(2) = upd_cnt(2) + 1
             nsigma%f(n,nt) = proposal(n,w)
          endif
       enddo
       call Group_fields_release(w)
    enddo
  End Subroutine gpu_group_pass

  ! One team advances a walker in vertex order. Keep the parallel region and
  ! all team barriers together in this launch. The scratch vectors belong to w.
  Subroutine group_vertices(dim, nf, ns, lo, hi, dir, nwalk)
    Implicit none
    Integer, intent(in) :: dim, nf, ns, lo, hi, dir, nwalk
    Complex (Kind=Kind(0.d0)) :: ratio, delta, x
    Integer :: w, lane, stride, n, f, i, j, p, k
    Integer :: first_i, first_j, column_stride
    Logical :: take

    !$omp target teams distribute num_teams(nwalk) OMP_TARGET_TL
    do w = 1, nwalk
       !$omp parallel private(lane,stride,n,f,i,j,p,k,first_i,first_j,column_stride,ratio,delta,x,take)
       lane = omp_get_thread_num()
       stride = omp_get_num_threads()
       ! Adjacent threads update adjacent rows. If there are more threads than
       ! rows, the threads assigned to the same row split its columns cyclically.
       ! Their count can differ by one when dim does not divide the team size.
       first_i = mod(lane,dim) + 1
       first_j = lane/dim + 1
       column_stride = 1 + (stride-first_i)/dim
       do n = lo, hi, dir
          ! The same thread owns both multiplications at the intersection (p,p).
          if (dir > 0) then
             do f = 1, nf
                p = V_P(V_meta(2,n,f)+1)
                do i = lane+1, dim, stride
                   wg_g(p,i,f,w) = wg_factor(1,f,n,w)*wg_g(p,i,f,w)
                   wg_g(i,p,f,w) = wg_factor(2,f,n,w)*wg_g(i,p,f,w)
                enddo
             enddo
             !$omp barrier
          endif

          ! Only the primary thread reads the forced decision and writes the
          ! phase and replay record. Preserve the flavour product order.
          if (lane == 0) then
             ratio = 1.d0
             do f = 1, nf
                p = V_P(V_meta(2,n,f)+1)
                delta = wg_factor(5,f,n,w) - 1.d0
                ratio = ratio * ((wg_factor(5,f,n,w) - delta*wg_g(p,p,f,w))*wg_factor(6,f,n,w))
             enddo
             ratio = ratio**ns * wg_draw(1,n,w) / wg_draw(2,n,w)
             wg_draw(6,n,w) = wg_draw(3,n,w)*abs(real(wg_phase(w)*ratio,kind(0.d0))/real(wg_phase(w),kind(0.d0)))
             take = wg_draw(6,n,w) > wg_draw(4,n,w)
             if (wg_draw(5,n,w) >= 0.d0) take = wg_draw(5,n,w) > 0.d0
             wg_draw(5,n,w) = merge(1.d0,0.d0,take)
             if (take) wg_phase(w) = wg_phase(w)*ratio/sqrt(ratio*conjg(ratio))
          endif
          !$omp barrier
          take = wg_draw(5,n,w) > 0.d0
          if (take) then
             do f = 1, nf
                p = V_P(V_meta(2,n,f)+1)
                delta = wg_factor(5,f,n,w) - 1.d0
                x = delta/(1.d0+(1.d0-wg_g(p,p,f,w))*delta)
                do i = lane+1, dim, stride
                   wg_row(i,w) = -wg_g(p,i,f,w)
                   wg_col(i,w) = wg_g(i,p,f,w)*x
                   if (i == p) wg_row(i,w) = 1.d0 + wg_row(i,w)
                enddo
                ! Finish the snapshot before changing G, and all reads of the
                ! snapshot before the next flavour or vertex reuses it.
                !$omp barrier
                do j = first_j, dim, column_stride
                   do i = first_i, dim, stride
                      wg_g(i,j,f,w) = wg_g(i,j,f,w) - wg_col(i,w)*wg_row(j,w)
                   enddo
                enddo
                !$omp barrier
             enddo
          endif
          if (dir < 0) then
             k = merge(3,1,take)
             do f = 1, nf
                p = V_P(V_meta(2,n,f)+1)
                do i = lane+1, dim, stride
                   wg_g(p,i,f,w) = wg_factor(k+1,f,n,w)*wg_g(p,i,f,w)
                   wg_g(i,p,f,w) = wg_factor(k,f,n,w)*wg_g(i,p,f,w)
                enddo
             enddo
             !$omp barrier
          endif
       enddo
       !$omp end parallel
    enddo
    !$omp end target teams distribute
  End Subroutine group_vertices

!--------------------------------------------------------------------
!> @brief .true. iff the device vertex-block pass replaces the per-vertex loop of WRAPGRUP / WRAPGRDO (decided once).
  Logical function gpu_vxb_on(gpu_upd, lr_mode)
    Implicit none
    Logical, intent(in) :: gpu_upd       !< the device update path is active
    Integer, intent(in) :: lr_mode       !< gpu_lr_mode(): 0 = standard on the device
    Character (len=200) :: line
    Integer :: n, nf, iv, ios
    Character (len=16) :: dv
    Logical :: ok
    if (vstate < 0) then
       if (Vxb_refusal(line)) then       ! KNOWN_ISSUES T39-1: the gate itself refuses, not only the routing of the sweeps
          vstate = 0
          call info_line('GPU vertex blocks (P2.13): OFF, ' // trim(line))
       endif
    endif
    if (vstate < 0) then
       ok = gpu_upd .and. lr_mode == 0 .and. Lowrank_device_auto_std()
       ok = ok .and. Accel_get_log('gpu_vxb')
       ! proposals of a pass are drawn up front: valid when flip (always) and ham%S0 of a vertex depend on no other field of
       ! the slice; the model declares the second (ADR 0010)
       if (ok .and. .not. S0_slice_local) call info_line('GPU vertex blocks (P2.13): OFF, the bare action is not ' // &
            & 'slice-local (S0_slice_local, ADR 0010): per-vertex device update')
       ok = ok .and. S0_slice_local
       ok = ok .and. .not. reconstruction_needed .and. N_FL_eff == N_FL .and. N_FL == 1   ! N_FL = 2 paths untested
       if (ok) then
          do nf = 1, N_FL
             do n = 1, size(Op_V,1)
                if (Op_V(n,nf)%N_non_zero > RMAX .or. Op_V(n,nf)%N > NWS .or. Op_V(n,nf)%get_g_t_alloc()) ok = .false.
             enddo
          enddo
       endif
       vstate = 0
       if (ok) then
          call native_setup()
          if (.not. nat) then            ! no native kernel in this build (the OpenMP copy is gone, ticket #23): standard device path
             call info_line('GPU vertex blocks (P2.13): OFF, no native block kernel in this build'//trim(nat_note))
             ok = .false.
          endif
       endif
       if (ok) then
          if (Accel_get_int('gpu_vxb_m') > 0) MB = Accel_get_int('gpu_vxb_m')     ! 0: the default above
          if (Accel_get_int('gpu_vxb_nt') > 0) NTH = Accel_get_int('gpu_vxb_nt')
          if (Debug_get('gpu_vxb_dbg', dv)) then   ! debug namelist gpu_vxb_dbg, timing experiments only: 1 no wraps, 2 no decision, 4 no accept
             read(dv, *, iostat=ios) iv
             if (ios == 0 .and. iv >= 1) DBG = iv
          endif
          MB = max(MB, V_NMAX)
          NTH = max(32, min(NTH, 1024))
          ! a requested block too large for shared memory, or more K elements per thread than registers: smaller blocks
          if (MB > nat_maxm) MB = max(8, 8*(nat_maxm/8))
          if (MB*MB > 16*NTH) NTH = min(1024, 16*((MB*MB + 15)/16))
          fault_upd = Debug_is('gpu_fault', 'upd')
          call vxb_alloc()
          vstate = 1
          write(line,'(A,I0,A,I0,A)') 'GPU vertex blocks (P2.11): ACTIVE (whole vertex update on the device, delayed rank-k ' // &
               & 'update per block of <= ', MB, ' sites, ', NTH, ' threads)'
          call info_line(line)
          call info_line('GPU vertex blocks (P2.13): native block kernel (block state in shared memory)')
          if (hx_on) call info_line('GPU vertex blocks: vertex chain on a host core (gpu_vxb_host): 1 host thread, per ' // &
               & 'block 1 D->H (G(S,S)) + 1 H->D (packed K, A, B, Gs), same kernel body')
       endif
    endif
    gpu_vxb_on = (vstate == 1)
  end function gpu_vxb_on

!> @brief .true. (with the reason) when the run asks for something a vertex block cannot do, independent of the model and the device.
!> @details Sequential MALA moves one vertex by the force of its field and draws its proposal inside the sweep; a block draws the
!> proposals of the whole slice up front, so they would be the wrong ones. MALA sweeps run on the host today and never reach the
!> gate; this check keeps a later change of the routing from giving MALA moves block proposals.
  Logical function Vxb_refusal(reason)
    Implicit none
    Character (len=*), intent(out) :: reason
    reason = ''
    Vxb_refusal = get_Sequential_MALA()
    if (Vxb_refusal) reason = 'sequential MALA (Sequential_MALA = .true.) needs its own proposal for each vertex: per-vertex update'
  end function Vxb_refusal

  Subroutine vxb_alloc()
    Implicit none
    nvmax = size(Op_V,1)
    nfl = N_FL_eff
    NW = maxval(V_meta(1,:,:))
    allocate(vn(nvmax), vact(nvmax), vacc(nvmax), vpl(V_NMAX,nfl,nvmax), vex(RMAX+1,nfl,nvmax), vhs(nvmax), vrw(5,nvmax))
    allocate(bv(2,nvmax), bS(MB,nvmax), bsz(nvmax), ph_d(1), slot(Ndim), vrk(nvmax))
    vrk = 0
    vn = 0; vact = 0; vacc = 0; vpl = 1; vex = (0.d0,0.d0); vhs = (0.d0,0.d0); vrw = 0.d0
    bv = 1; bS = 1; bsz = 0; ph_d = (1.d0,0.d0); slot = 0
    allocate(Gs(MB,MB,nfl), Bm(MB,MB,nfl), KA(MB,2*MB,nfl), CT(Ndim,MB,nfl), RT(MB,Ndim,nfl), TC(Ndim,2*MB,nfl), &
         & BR(MB,Ndim,nfl))
    Gs = (0.d0,0.d0); Bm = Gs(1,1,1); KA = Gs(1,1,1); CT = Gs(1,1,1); RT = Gs(1,1,1); TC = Gs(1,1,1); BR = Gs(1,1,1)
    allocate(WM(NW,NW,2,3,nfl,nvmax), WI(3,3,nfl,nvmax))
    call Dev_map_vxblock()
    hx_on = (nfl == 1) .and. host_chain_named()
    if (hx_on) then
       allocate(XP(MB,4*MB), G0h(MB,MB))
       XP = (0.d0,0.d0); G0h = XP(1,1)
       call Dev_map_vxhost()
    endif
  end subroutine vxb_alloc

!> @brief Frees the device arrays of the vertex-block pass (no-op if never allocated).
  Subroutine gpu_vxb_finalize()
    Implicit none
    if (.not. allocated(vn)) return
    call Dev_unmap_vxblock()
    if (hx_on) then
       call Dev_unmap_vxhost()
       deallocate(XP, G0h)
       hx_on = .false.
    endif
    deallocate(vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d, slot, Gs, Bm, KA, CT, RT, TC, BR, WM, WI, vrk)
    vstate = -1
    np_set = .false.
  end subroutine gpu_vxb_finalize

!> @brief Device coverage of gpu_vxb_host (ADR 0011): with the setting on and the vertex blocks active (decided at start-up by
!> gpu_upd_coverage), the chain on the host core is listed as host-assisted with the setting's name.
  Subroutine gpu_vxb_coverage(gpu_upd, lr_mode)
    Implicit none
    Logical, intent(in) :: gpu_upd       !< the device update path is active
    Integer, intent(in) :: lr_mode       !< gpu_lr_mode()
    Logical :: on
    Character (len=:), allocatable :: list
    list = trim(Accel_get_text('gpu_vxb_host'))
    if (.not. gpu_upd .or. len(list) == 0) return
    on = gpu_vxb_on(gpu_upd, lr_mode)    ! its own statement: in 'f() .and. hx_on' a compiler may skip the call (nvfortran does)
    if (on .and. hx_on) then
       call Coverage_add('Sequential_scheme', 'vertex chain of the vertex blocks', COV_ASSISTED, &
            & 'optional host switch: gpu_vxb_host = "'//list//'" names '//trim(get_ham_name())//' (one host core per block chain)')
    elseif (.not. host_chain_named()) then
       call info_line('GPU vertex blocks: gpu_vxb_host = "'//list//'" does not name '//trim(get_ham_name())// &
            & ': the vertex chain stays on the device')
    else
       call info_line('GPU vertex blocks: gpu_vxb_host = "'//list//'" has no effect (the vertex blocks are not active in this run)')
    endif
  end subroutine gpu_vxb_coverage

!> @brief .true. iff the list gpu_vxb_host (Hamiltonian names separated by commas or blanks, any case) names the model of the run.
  Logical function host_chain_named()
    Implicit none
    Character (len=:), allocatable :: list, me
    Integer :: i, j
    list = Accel_get_text('gpu_vxb_host')
    me = lower(trim(get_ham_name()))
    host_chain_named = .false.
    i = 1
    do while (i <= len(list))
       if (index(', ', list(i:i)) > 0) then
          i = i + 1; cycle
       endif
       j = i
       do while (j < len(list))
          if (index(', ', list(j+1:j+1)) > 0) exit
          j = j + 1
       enddo
       if (lower(list(i:j)) == me) host_chain_named = .true.
       i = j + 1
    enddo
  end function host_chain_named

!--------------------------------------------------------------------
!> @brief The sequential vertices n1..n2 of slice nt (dir = +1: WRAPGRUP order n1 -> n2, N_Type 1 wrap before and N_Type 2
!> after each update; dir = -1: WRAPGRDO order n2 -> n1, N_Type 2 before and N_Type 1 (final field) after).  G_d must be
!> current on entry and is current on return.
  Subroutine gpu_vxb_pass(n1, n2, nt, dir, PHASE, Propose_S0)
    Implicit none
    Integer, intent(in) :: n1, n2, nt, dir
    Complex (Kind=Kind(0.d0)), intent(inout) :: PHASE
    Logical, intent(in) :: Propose_S0

    Integer :: nv, v, n, nf, fl, nb, b, k, m, rk, ksum, nin, i
    Real (Kind=Kind(0.d0)) :: T0_proposal, T0_ratio, S0_ratio
    Complex (Kind=Kind(0.d0)) :: Hs_new, Z1, g_loc
    Logical :: tg

    if (n2 < n1) return
    if (.not. fnew_made) then
       call fnew%make(1,1)
       fnew_made = .true.
    endif
    n_pass = n_pass + 1
    call up_tic(UP_VX_HOST)
    nv = n2 - n1 + 1
    ! ---- host: proposals and random numbers in ALF's order, ratio scalars, blocks ----
    nb = 0; m = 0; ksum = 0
    do v = 1, nv
       n = n1 + v - 1
       if (dir < 0) n = n2 - v + 1
       vn(v) = n
       T0_proposal = 1.5D0
       T0_ratio    = 1.D0
       Hs_new      = nsigma%flip(n,nt)
       S0_ratio    = ham%S0(n,nt,Hs_new)
       if (Propose_S0) then
          if (Op_V(n,1)%type == 1) then
             T0_proposal = 1.d0 - 1.d0/(1.d0+S0_ratio)
             T0_ratio    = 1.d0/S0_ratio
          endif
       endif
       vact(v) = 0
       vacc(v) = 0
       vrk(v) = Op_V(n,Calc_Fl_map(1))%N_non_zero
       if (T0_proposal > ranf_wrap()) then
          vact(v) = 1
          fnew%f(1,1) = Hs_new
          fnew%t(1)   = Op_V(n,1)%Type
          do fl = 1, nfl
             nf = Calc_Fl_map(fl)
             g_loc = Op_V(n,nf)%g
             Z1 = g_loc * ( fnew%Phi(1,1) - nsigma%Phi(n,nt) )
             do k = 1, Op_V(n,nf)%N_non_zero
                vex(k,fl,v) = exp( Z1 * Op_V(n,nf)%E(k) )
             enddo
             vex(RMAX+1,fl,v) = exp( Z1 * Op_V(n,nf)%alpha )
          enddo
          vhs(v) = Hs_new
          vrw(1,v) = fnew%Gama(1,1)
          vrw(2,v) = nsigma%Gama(n,nt)
          vrw(3,v) = S0_ratio
          vrw(4,v) = T0_ratio
          vrw(5,v) = ranf_wrap()
          if (replay_mode /= 0) call Replay_force(REPLAY_LOCAL, vrw(5,v))
       endif
       ! block partition: the sites of all flavours of vertex n must fit (union with the open block)
       rk = 0
       nin = 0
       do fl = 1, nfl
          nf = Calc_Fl_map(fl)
          rk = max(rk, Op_V(n,nf)%N_non_zero)
          do k = 1, Op_V(n,nf)%N
             if (slot(Op_V(n,nf)%P(k)) == 0) nin = nin + 1
          enddo
       enddo
       ! capacity: m sites <= MB, pending update columns (sum of the ranks) <= MB
       if (nb == 0 .or. m + nin > MB .or. ksum + rk > MB .or. v - bv(1,max(nb,1)) + 1 > MB) then
          if (nb > 0) then
             do i = 1, m
                slot(bS(i,nb)) = 0
             enddo
             bsz(nb) = m
          endif
          nb = nb + 1
          bv(1,nb) = v
          m = 0
          ksum = 0
       endif
       ksum = ksum + rk
       bv(2,nb) = v
       do fl = 1, nfl
          nf = Calc_Fl_map(fl)
          do k = 1, Op_V(n,nf)%N
             i = Op_V(n,nf)%P(k)
             if (slot(i) == 0) then
                m = m + 1
                bS(m,nb) = i
                slot(i) = m
             endif
             vpl(k,fl,v) = slot(i)
          enddo
       enddo
    enddo
    do i = 1, m
       slot(bS(i,nb)) = 0
    enddo
    bsz(nb) = m
    ph_d(1) = PHASE
    call Sync_to_device_i('vertex-block pass data', nv, vn(1))
    call Sync_to_device_i('vertex-block pass data', nv, vact(1))
    call Sync_to_device_i('vertex-block pass data', nv, vacc(1))
    call Sync_to_device_i('vertex-block pass data', size(vpl,1)*size(vpl,2)*nv, vpl(1,1,1))
    call Sync_to_device('vertex-block pass data', size(vex,1)*size(vex,2)*nv, vex(1,1,1))
    call Sync_to_device('vertex-block pass data', nv, vhs(1))
    call Sync_to_device_r('vertex-block pass data', size(vrw,1)*nv, vrw(1,1))
    call Sync_to_device_i('vertex-block pass data', nv, vrk(1))
    call Sync_to_device_i('vertex-block pass data', size(bv,1)*nb, bv(1,1))
    call Sync_to_device_i('vertex-block pass data', size(bS,1)*nb, bS(1,1))
    call Sync_to_device_i('vertex-block pass data', nb, bsz(1))
    call Sync_to_device('vertex-block pass data', size(ph_d), ph_d)
    call up_sync_toc(UP_VX_HOST)

    ! ---- device: the wrap matrices of all vertices (one launch), then one kernel and one flush per block ----
    call up_tic(UP_VX_WMATS)
    call k_wmats(nv, nt, dir, nvmax, nfl, Calc_Fl_map(1), Calc_Fl_map(nfl), NW, vn, vhs, WM, WI)
    if (hx_on) then        ! the host chain reads the wrap matrices of the pass
       call Sync_to_host('vertex-block host chain: wrap matrices', size(WM,1)*size(WM,2)*size(WM,3)*size(WM,4)*nfl*nv, WM(1,1,1,1,1,1))
       call Sync_to_host_i('vertex-block host chain: wrap matrices', size(WI,1)*size(WI,2)*nfl*nv, WI(1,1,1,1))
    endif
    call up_sync_toc(UP_VX_WMATS)
    do b = 1, nb
       call vxb_block(b, bsz(b), nt, dir)
    enddo
    n_blk = n_blk + nb

    ! ---- host: results ----
    call up_tic(UP_VX_RES)
    if (.not. hx_on) then  ! gpu_vxb_host: vacc and ph_d were written on the host
       call Sync_to_host_i('vertex-block decisions', nv, vacc(1))
       call Sync_to_host('vertex-block decisions', size(ph_d), ph_d)
    endif
    PHASE = ph_d(1)
    do v = 1, nv
       n = vn(v)
       tg = (vacc(v) == 1)
       if (vact(v) == 1) then
          upd_cnt(1) = upd_cnt(1) + 1
          Call Control_upgrade(tg)
          Call Control_upgrade_eff(tg)
       else
          Call Control_upgrade_eff(tg)
       endif
       if (tg) then
          upd_cnt(2) = upd_cnt(2) + 1
          nsigma%f(n,nt) = vhs(v)
       endif
    enddo
    upd_cnt(4) = upd_cnt(4) + 7*nb
    if (hx_on) then        ! the device fields of slice nt follow the accepted flips (the device kernel writes them itself)
       nsigma_d(:,nt) = nsigma%f(:,nt)
       call Sync_to_device('vertex-block host chain: fields', size(nsigma_d,1), nsigma_d(1,nt))
    endif
    call up_toc(UP_VX_RES)
  end subroutine gpu_vxb_pass

!--------------------------------------------------------------------
!> One block: gather, the vertex kernel, the flush.
  Subroutine vxb_block(b, m, nt, dir)
    Implicit none
    Integer, intent(in) :: b, m, nt, dir
    Integer :: fl, nf, nf1, nf2
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), czero = (0.d0,0.d0)
    nf1 = Calc_Fl_map(1)
    nf2 = Calc_Fl_map(nfl)
    if (hx_on) then
       call vxb_block_host(b, m, nt, nf1)
       return
    endif
    call up_tic(UP_VX_GATHER)
    call k_gather(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, nfl, nf1, nf2, MB, nvmax, bS, CT, RT)
    call up_sync_toc(UP_VX_GATHER)
    call up_tic(UP_VX_VERT)
    call native_block(b, m, nt)
    call up_sync_toc(UP_VX_VERT)
    call up_tic(UP_VX_GEMM)
    do fl = 1, nfl
       nf = Calc_Fl_map(fl)
       ! TC = C [K | A];  G += (C K) Rr;  BR = B Rr
       call la_zgemm('N', 'N', Ndim, 2*m, m, cone, CT(1,1,fl), Ndim, KA(1,1,fl), MB, czero, TC(1,1,fl), Ndim)
       call la_zgemm('N', 'N', Ndim, Ndim, m, cone, TC(1,1,fl), Ndim, RT(1,1,fl), MB, cone, G_d(1,1,nf), size(G_d,1))
       call la_zgemm('N', 'N', m, Ndim, m, cone, Bm(1,1,fl), MB, RT(1,1,fl), MB, czero, BR(1,1,fl), MB)
    enddo
    call up_sync_toc(UP_VX_GEMM)
    call up_tic(UP_VX_SCATTER)
    call k_scatter(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, nfl, nf1, nf2, MB, nvmax, bS, TC, BR, Gs)
    call up_sync_toc(UP_VX_SCATTER)
  end subroutine vxb_block

!> gpu_vxb_host: one block with the vertex chain on the host (one flavour).  gather (+ G0(S,S) into XP) | D->H of G0(S,S) |
!> the body of the device kernel on this thread (alf_vxb_block_host) | H->D of [K | A | B | Gs] | the flush GEMMs and the
!> scatter of vxb_block on the packed factors.  Timers: 'vxb k_blkend' = the two copies, 'vxb k_vertices' = the host body.
  Subroutine vxb_block_host(b, m, nt, nf)
    Implicit none
    Integer, intent(in) :: b, m, nt, nf
    Integer :: v1, v2, fault
    Integer (c_int) :: rc
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), czero = (0.d0,0.d0)
    call up_tic(UP_VX_GATHER)
    call k_gather_hx(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, nf, MB, nvmax, bS, CT, RT, XP)
    call up_sync_toc(UP_VX_GATHER)
    call up_tic(UP_VX_BLKEND)
    call Sync_to_host('vertex-block host chain: block state', MB*m, XP(1,1))
    call up_toc(UP_VX_BLKEND)
    call up_tic(UP_VX_VERT)
    G0h(:,1:m) = XP(:,1:m)
    v1 = bv(1,b); v2 = bv(2,b)
    fault = merge(1, 0, fault_upd) + 2*DBG
    rc = alf_vxb_block_host(m, v1, v2, nt, MB, nvmax, NW, V_NMAX, N_SUN, fault, size(nsigma_d,1), vn, vact, vacc, vpl, WI, vrk, &
         & vex, vhs, vrw, G0h, WM, ph_d, XP(1,3*m+1), XP(1,2*m+1), XP(1,1), nsigma_d)
    if (rc /= 0) then
       write(*,*) 'gpu_vxb: host vertex chain failed, code ', rc
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    call up_toc(UP_VX_VERT)
    call up_tic(UP_VX_BLKEND)
    call Sync_to_device('vertex-block host chain: block factors', 4*MB*m, XP(1,1))
    call up_sync_toc(UP_VX_BLKEND)
    call up_tic(UP_VX_GEMM)
    ! TC = C [K | A];  G += (C K) Rr;  BR = B Rr  (as vxb_block, K | A, B from XP)
    call la_zgemm('N', 'N', Ndim, 2*m, m, cone, CT(1,1,1), Ndim, XP(1,1), MB, czero, TC(1,1,1), Ndim)
    call la_zgemm('N', 'N', Ndim, Ndim, m, cone, TC(1,1,1), Ndim, RT(1,1,1), MB, cone, G_d(1,1,nf), size(G_d,1))
    call la_zgemm('N', 'N', m, Ndim, m, cone, XP(1,2*m+1), MB, RT(1,1,1), MB, czero, BR(1,1,1), MB)
    call up_sync_toc(UP_VX_GEMM)
    call up_tic(UP_VX_SCATTER)
    call k_scatter(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, 1, nf, nf, MB, nvmax, bS, TC, BR, XP(1,3*m+1))
    call up_sync_toc(UP_VX_SCATTER)
  end subroutine vxb_block_host

!> Declares the settings of the vertex-block kernel (all experimental): gpu_vxb (on, the default), gpu_vxb_m and gpu_vxb_nt
!> (0 = automatic), gpu_vxb_nat (-1 and 1: the native kernel, 0: vertex blocks off), gpu_vxb_host (stable, a list of Hamiltonian names, empty = off: the vertex chain
!> on a host core, see vxb_block_host).
  Subroutine Vxb_declare_settings()
    Implicit none
    Call Accel_declare_flag('gpu_vxb', .true., ACCEL_EXPERIMENTAL)
    Call Accel_declare_text('gpu_vxb_host', '', ACCEL_STABLE)
    Call Accel_declare_number('gpu_vxb_m', 0, 0, huge(0), ACCEL_EXPERIMENTAL)
    Call Accel_declare_number('gpu_vxb_nt', 0, 0, huge(0), ACCEL_EXPERIMENTAL)
    Call Accel_declare_number('gpu_vxb_nat', -1, -1, 1, ACCEL_EXPERIMENTAL)
  end subroutine Vxb_declare_settings

!> P2.13: decides once whether the native block kernel is available (every backend wraps it; gpu_vxb_nat = 0 switches the vertex blocks off) and
!> sets the default block size to the largest multiple of 8 (<= 64) whose block state fits into shared memory.
  Subroutine native_setup()
    Implicit none
    nat = .false.
    if (Accel_get_int('gpu_vxb_nat') == 0) return        ! gpu_vxb_nat = 0: no native kernel, so no vertex blocks
    if (associated(kn_vxb_init)) then                 ! a backend whose native kernel runs on its own queue starts it
       if (kn_vxb_init() /= 0) return
    endif
    nat_maxm = alf_vxb_maxm(maxval(V_meta(1,:,:)), V_NMAX)
    if (nat_maxm < 0) nat_note = ' (native kernel not built: no nvcc at build time)'
    if (nat_maxm < 8) return
    MB = min(64, 8*(nat_maxm/8))
    nat = .true.
  end subroutine native_setup

!> P2.13: the vertex loop of block b by the native kernel (replaces k_vertices + k_blkend; same outputs Gs, Bm, KA, vacc, ph_d,
!> nsigma_d).  The device addresses of the mapped arrays are taken once (np_*, as gpu_lowrank_mod's asynchronous block path).
  Subroutine native_block(b, m, nt)
    Implicit none
    Integer, intent(in) :: b, m, nt
#ifdef VXB_NATIVE
    Integer :: fault
    Integer (c_int) :: rc
    Type (c_ptr) :: strm
    if (.not. np_set) then
       np(1) = devi(vn); np(2) = devi(vact); np(3) = devi(vacc); np(4) = devi(vpl); np(5) = devi(bv); np(6) = devi(bS)
       np(7) = devi(WI); np(8) = devi(vrk); np(9) = devz(vex); np(10) = devz(vhs); np(11) = devd(vrw); np(12) = devz(CT)
       np(13) = devz(WM); np(14) = devz(ph_d); np(15) = devz(Gs); np(16) = devz(Bm); np(17) = devz(KA); np(18) = devz(nsigma_d)
       np_set = .true.
    endif
    fault = merge(1, 0, fault_upd) + 2*DBG
    strm = c_null_ptr
    if (associated(kn_vxb_stream)) strm = kn_vxb_stream()   ! the backend's stream (else the default one)
    rc = alf_vxb_block_c(strm, b, m, nt, Ndim, MB, nvmax, NW, V_NMAX, N_SUN, fault, size(nsigma_d,1), NTH, bv(2,b) - bv(1,b) + 1, &
         & np(1), np(2), np(3), np(4), np(5), np(6), np(7), np(8), np(9), np(10), np(11), np(12), np(13), np(14), np(15), np(16), &
         & np(17), np(18))
    if (rc /= 0) then
       write(*,*) 'gpu_vxb: native block kernel failed, code ', rc
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
#endif
  end subroutine native_block

#ifdef VXB_NATIVE
  Function devz(A) result(p)
    Complex (Kind=Kind(0.d0)), Target :: A(*)
    Type (c_ptr) :: p
    !$omp target data use_device_addr(A)
    p = c_loc(A(1))
    !$omp end target data
  end function devz

  Function devd(A) result(p)
    Real (Kind=Kind(0.d0)), Target :: A(*)
    Type (c_ptr) :: p
    !$omp target data use_device_addr(A)
    p = c_loc(A(1))
    !$omp end target data
  end function devd

  Function devi(A) result(p)
    Integer, Target :: A(*)
    Type (c_ptr) :: p
    !$omp target data use_device_addr(A)
    p = c_loc(A(1))
    !$omp end target data
  end function devi
#endif

!> CT(i,a,fl) = G(i,S(a)), RT(a,j,fl) = G(S(a),j) for flavour fl (G index nf1 or nf2)
  Subroutine k_gather(G, ld, nfg, nd, m, b, nfl, nf1, nf2, mb, nvx, S, C, R)
    Implicit none
    Integer, intent(in) :: ld, nfg, nd, m, b, nfl, nf1, nf2, mb, nvx
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,ld,nfg)
    Integer, intent(in) :: S(mb,nvx)
    Complex (Kind=Kind(0.d0)), intent(inout) :: C(nd,mb,nfl), R(mb,nd,nfl)
    Integer :: fl, a, i, nf
    !$omp target teams distribute parallel do collapse(3) private(nf) OMP_TARGET_TL
    do fl = 1, nfl
       do a = 1, m
          do i = 1, nd
             nf = nf1
             if (fl == 2) nf = nf2
             C(i,a,fl) = G(i,S(a,b),nf)
             R(a,i,fl) = G(S(a,b),i,nf)
          enddo
       enddo
    enddo
  end subroutine k_gather

!> k_gather for one flavour (gpu_vxb_host), and G0(S,S) into P(1:m,1:m) in the same launch
  Subroutine k_gather_hx(G, ld, nfg, nd, m, b, nf, mb, nvx, S, C, R, P)
    Implicit none
    Integer, intent(in) :: ld, nfg, nd, m, b, nf, mb, nvx
    Complex (Kind=Kind(0.d0)), intent(in) :: G(ld,ld,nfg)
    Integer, intent(in) :: S(mb,nvx)
    Complex (Kind=Kind(0.d0)), intent(inout) :: C(nd,mb,1), R(mb,nd,1), P(mb,4*mb)
    Integer :: a, i
    !$omp target teams distribute parallel do collapse(2) OMP_TARGET_TL
    do a = 1, m
       do i = 1, nd
          C(i,a,1) = G(i,S(a,b),nf)
          R(a,i,1) = G(S(a,b),i,nf)
          if (i <= m) P(a,i) = G(S(a,b),S(i,b),nf)
       enddo
    enddo
  end subroutine k_gather_hx

!> G(:,S) = C A (TC(:,m+1:2m)), then G(S,:) = B Rr (BR) except G(S,S) = Gs
  Subroutine k_scatter(G, ld, nfg, nd, m, b, nfl, nf1, nf2, mb, nvx, S, T, Q, Gss)
    Implicit none
    Integer, intent(in) :: ld, nfg, nd, m, b, nfl, nf1, nf2, mb, nvx
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,ld,nfg)
    Integer, intent(in) :: S(mb,nvx)
    Complex (Kind=Kind(0.d0)), intent(in) :: T(nd,2*mb,nfl), Q(mb,nd,nfl), Gss(mb,mb,nfl)
    Integer :: fl, a, i, nf, c, cs
    !$omp target teams distribute parallel do collapse(3) private(nf) OMP_TARGET_TL
    do fl = 1, nfl
       do a = 1, m
          do i = 1, nd
             nf = nf1
             if (fl == 2) nf = nf2
             G(i,S(a,b),nf) = T(i,m+a,fl)
          enddo
       enddo
    enddo
    !$omp target teams distribute parallel do collapse(3) private(nf, c, cs) OMP_TARGET_TL
    do fl = 1, nfl
       do i = 1, nd
          do a = 1, m
             nf = nf1
             if (fl == 2) nf = nf2
             cs = 0
             do c = 1, m
                if (S(c,b) == i) cs = c
             enddo
             if (cs == 0) then
                G(S(a,b),i,nf) = Q(a,i,fl)
             else
                G(S(a,b),i,nf) = Gss(a,cs,fl)
             endif
          enddo
       enddo
    enddo
  end subroutine k_scatter


!--------------------------------------------------------------------
!> Wrap matrices of every vertex of the pass, one thread per (vertex, slot, flavour): G <- E G F on the rows / columns P of
!> Op_Wrapup (dir = +1) / Op_Wrapdo (dir = -1).  E(i,l), F(l,i) are the WORK matrices of k_nd_rows / k_nd_cols (k_vop_wrap_rows
!> / _cols, k_site_wrap for a diagonal table operator).  Slot 1: before the update (dir > 0: N_Type 1, old field; dir < 0:
!> N_Type 2), slots 2 / 3: after it (dir > 0: N_Type 2; dir < 0: N_Type 1 with the old / the new field).  nsigma_d holds the old
!> fields of the pass.  WI(2) = 0 nothing, 1 dense, 2 diagonal; WI(3) = 1: columns first (the order of Operator_mod).
  Subroutine k_wmats(nv, nt, dir, nvx, nfl, nf1, nf2, nw, vn, vhs, WM, WI)
    Implicit none
    Integer, intent(in) :: nv, nt, dir, nvx, nfl, nf1, nf2, nw
    Integer, intent(in) :: vn(nvx)
    Complex (Kind=Kind(0.d0)), intent(in) :: vhs(nvx)
    Complex (Kind=Kind(0.d0)), intent(inout) :: WM(nw,nw,2,3,nfl,nvx)
    Integer, intent(inout) :: WI(3,3,nfl,nvx)
    Integer :: v, k, fl, n, nf, ntype, N1, i, l, sp, eo, po, mt(5), s, mr, mc, sr, sc, cf
    Complex (Kind=Kind(0.d0)) :: f, zk(V_NMAX)
    !$omp target teams distribute parallel do collapse(3) private(n, nf, ntype, N1, i, l, sp, eo, po, mt, s, mr, mc, sr, sc, cf, f, zk) OMP_TARGET_TL
    do v = 1, nv
       do k = 1, 3
          do fl = 1, nfl
             n = vn(v)
             nf = nf1
             if (fl == 2) nf = nf2
             ntype = 1
             if ((dir > 0 .and. k >= 2) .or. (dir < 0 .and. k == 1)) ntype = 2
             f = nsigma_d(n,nt)
             if (k == 3) f = vhs(v)
             N1 = V_meta(1,n,nf)
             WI(1,k,fl,v) = N1
             WI(2,k,fl,v) = 0
             WI(3,k,fl,v) = 0
             if (V_meta(6,n,nf) == 1 .and. V_type(n) <= 2) then
                if (ntype == 1) then
                   sp = nint(real(f))
                   eo = V_meta(3,n,nf)
                   do i = 1, N1
                      WM(i,i,1,k,fl,v) = V_exp(eo + i + (dir*sp+V_type(n))*N1)
                      WM(i,i,2,k,fl,v) = V_exp(eo + i + (-dir*sp+V_type(n))*N1)
                   enddo
                   WI(2,k,fl,v) = 2
                endif
             elseif (.not. (ntype == 2 .and. V_meta(6,n,nf) == 1)) then
                po = V_meta(2,n,nf)
                mt(1) = N1; mt(2) = V_meta(3,n,nf); mt(3) = V_meta(7,n,nf); mt(4) = V_meta(8,n,nf); mt(5) = V_type(n)
                cf = 0
                if (dir > 0 .and. ntype == 1) then
                   mc = 4; sc = -1; mr = 5; sr = 1; cf = 1
                elseif (dir > 0) then
                   mr = 6; sr = 1; mc = 7; sc = 1
                elseif (ntype == 1) then
                   mr = 4; sr = -1; mc = 5; sc = 1
                else
                   mc = 6; sc = 1; mr = 7; sr = 1; cf = 1
                endif
                call nd_factors(N1, mt(5), V_g(n,nf), V_E(po+1), V_phi4, f, mr, sr, s, zk)
                do l = 1, N1
                   do i = 1, N1
                      WM(i,l,1,k,fl,v) = nd_work(mt, mr, s, i, l, zk, V_M, V_U, V_exp)
                   enddo
                enddo
                call nd_factors(N1, mt(5), V_g(n,nf), V_E(po+1), V_phi4, f, mc, sc, s, zk)
                do i = 1, N1
                   do l = 1, N1
                      WM(l,i,2,k,fl,v) = nd_work(mt, mc, s, l, i, zk, V_M, V_U, V_exp)
                   enddo
                enddo
                WI(2,k,fl,v) = 1
                WI(3,k,fl,v) = cf
             endif
          enddo
       enddo
    enddo
  end subroutine k_wmats


end Module gpu_vxb_mod
#endif
