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
!> non-diagonal vertices (Kondo, tV): every vertex update (wraps, ratio, Metropolis decision, rank-r update) runs on the
!> device, with a delayed rank-k update of G per block of vertices.  No host round trip per vertex.
!> @details
!> Host, once per pass (before any device work): the proposals and random numbers in exactly ALF's order (per vertex
!> nsigma%flip, ham%S0, the T0 draw, the acceptance draw), the field-dependent scalars of the ratio (exp(Z1 E_m),
!> exp(Z1 alpha), Gama) and the partition of the vertices into blocks.  This is valid because a vertex's proposal depends
!> only on its own field, which no other vertex of the pass changes, and ham%S0 is 1 for the models admitted (Kondo, tV).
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
!> Derivation and numerical check against the full inverse: docs/ai/phase2/p2_11/block_oracle.py.
!> Selected when Sequential_scheme = "auto" resolves to STANDARD on the device because of non-diagonal vertices
!> (lowrank_update_mod), for the models Kondo and tV; gpu_vxb = .false. switches it off (standard device path).
!> gpu_vxb_m (sites per block, default 64 or what the native kernel fits), gpu_vxb_nt (threads of the block kernel, default 256),
!> gpu_vxb_nat (native block kernel: -1 where the backend has one, 0 never, 1 also on the host backend); acceleration file,
!> all experimental.
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_vxb_mod

  Use iso_fortran_env, only: int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Fields_mod, only: Fields
  Use Hamiltonian_main, only: Calc_Fl_map, ham, N_FL, N_FL_eff, N_SUN, Ndim, nsigma, Op_V, reconstruction_needed
  Use Control, only: Control_upgrade, Control_upgrade_eff
  Use Random_Wrap, only: ranf_wrap
  Use replay_mod, only: replay_mode, Replay_force, REPLAY_LOCAL
  Use Files_mod, only: str_to_upper
  Use QMC_runtime_var, only: get_ham_name
  Use linalg_mod, only: la_zgemm
  Use lowrank_update_mod, only: Lowrank_device_auto_std
  Use accel_config_mod, only: Accel_declare_flag, Accel_declare_number, Accel_get_int, Accel_get_log, ACCEL_EXPERIMENTAL
  Use device_memory_mod, only: Dev_map_vxblock, Dev_unmap_vxblock, g_d, nsigma_d, V_E, V_exp, V_g, V_M, V_meta, V_NMAX, V_P, &
       &                       V_phi4, V_type, V_U, vrk, vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d, Gs, Bm, &
       &                       KA, CT, RT, TC, BR, WM, WI, Sync_to_device, Sync_to_host, Sync_to_device_r, &
       &                       Sync_to_device_i, Sync_to_host_i
  Use gpu_state_mod, only: gpu_env_get, gpu_env_is, info_line, upd_cnt
  Use gpu_wrap_mod, only: nd_factors, nd_work
  Use omp_lib, only: omp_get_thread_num, omp_get_num_threads
#define VXB_NATIVE 1
  Use iso_c_binding, only: c_ptr, c_int, c_loc, c_null_ptr
  Use alf_vxb_mod, only: alf_vxb_maxm, alf_vxb_block_c
  Use accel_kernels_mod, only: kn_vxb_init, kn_vxb_stream
  Use gpu_uprof_mod, only: up_tic, up_toc, up_sync_toc, UP_VX_HOST, UP_VX_WMATS, UP_VX_GATHER, UP_VX_VERT, &
       & UP_VX_BLKEND, UP_VX_GEMM, UP_VX_SCATTER, UP_VX_RES

  Implicit none

  Private
  Public :: gpu_vxb_on, gpu_vxb_pass, gpu_vxb_finalize, Vxb_declare_settings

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
  ! gpu_vxb_live: flush only the live columns (the sites of the accepted vertices of the block), see vxb_flush_live
  Logical, Save :: live_on = .false.
  Integer, Allocatable, Save, Target :: lvn(:), lvl(:), flg(:)                         ! m_live (host + device), live slots, flags
  Complex (Kind=Kind(0.d0)), Allocatable, Save, Target :: CL(:,:), RL(:,:), KL(:,:)   ! compacted factors of the big flush GEMM

Contains

!--------------------------------------------------------------------
!> @brief .true. iff the device vertex-block pass replaces the per-vertex loop of WRAPGRUP / WRAPGRDO (decided once).
  Logical function gpu_vxb_on(gpu_upd, lr_mode)
    Implicit none
    Logical, intent(in) :: gpu_upd       !< the device update path is active
    Integer, intent(in) :: lr_mode       !< gpu_lr_mode(): 0 = standard on the device
    Character (len=64) :: hn
    Character (len=200) :: line
    Integer :: n, nf, iv, ios
    Character (len=16) :: dv
    Logical :: ok
    if (vstate < 0) then
       ok = gpu_upd .and. lr_mode == 0 .and. Lowrank_device_auto_std()
       ok = ok .and. Accel_get_log('gpu_vxb')
       hn = str_to_upper(get_ham_name())
       ! proposals of a pass are drawn up front: valid while ham%S0 is S0_base (= 1, Kondo and tV define no S0) and flip depends
       ! only on the vertex's own field.  A model with its own S0 must not be added here.
       ok = ok .and. (trim(hn) == 'KONDO' .or. trim(hn) == 'TV')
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
          if (gpu_env_get('ALF_GPU_VXB_DBG', dv)) then   ! debug namelist gpu_vxb_dbg, timing experiments only: 1 no wraps, 2 no decision, 4 no accept
             read(dv, *, iostat=ios) iv
             if (ios == 0 .and. iv >= 1) DBG = iv
          endif
          MB = max(MB, V_NMAX)
          NTH = max(32, min(NTH, 1024))
          ! a requested block too large for shared memory, or more K elements per thread than registers: smaller blocks
          if (MB > nat_maxm) MB = max(8, 8*(nat_maxm/8))
          if (MB*MB > 16*NTH) NTH = min(1024, 16*((MB*MB + 15)/16))
          fault_upd = gpu_env_is('ALF_GPU_FAULT', 'upd')
          call vxb_alloc()
          vstate = 1
          write(line,'(A,I0,A,I0,A)') 'GPU vertex blocks (P2.11): ACTIVE (whole vertex update on the device, delayed rank-k ' // &
               & 'update per block of <= ', MB, ' sites, ', NTH, ' threads)'
          call info_line(line)
          call info_line('GPU vertex blocks (P2.13): native block kernel (block state in shared memory)')
       endif
    endif
    gpu_vxb_on = (vstate == 1)
  end function gpu_vxb_on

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
    live_on = (nfl == 1) .and. Accel_get_log('gpu_vxb_live')
    if (live_on) then
       allocate(lvn(1), lvl(MB), flg(MB), CL(Ndim,MB), RL(MB,Ndim), KL(MB,MB))
       lvn = 0; lvl = 1; flg = 0
       CL = Gs(1,1,1); RL = Gs(1,1,1); KL = Gs(1,1,1)
       !$omp target enter data map(alloc: lvn, lvl, flg, CL, RL, KL)
    endif
  end subroutine vxb_alloc

!> @brief Frees the device arrays of the vertex-block pass (no-op if never allocated).
  Subroutine gpu_vxb_finalize()
    Implicit none
    if (.not. allocated(vn)) return
    call Dev_unmap_vxblock()
    if (live_on) then
       !$omp target exit data map(delete: lvn, lvl, flg, CL, RL, KL)
       deallocate(lvn, lvl, flg, CL, RL, KL)
       live_on = .false.
    endif
    deallocate(vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d, slot, Gs, Bm, KA, CT, RT, TC, BR, WM, WI, vrk)
    vstate = -1
    np_set = .false.
  end subroutine gpu_vxb_finalize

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
    call up_sync_toc(UP_VX_WMATS)
    do b = 1, nb
       call vxb_block(b, bsz(b), nt, dir)
    enddo
    n_blk = n_blk + nb

    ! ---- host: results ----
    call up_tic(UP_VX_RES)
    call Sync_to_host_i('vertex-block decisions', nv, vacc(1))
    call Sync_to_host('vertex-block decisions', size(ph_d), ph_d)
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
    call up_tic(UP_VX_GATHER)
    call k_gather(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, nfl, nf1, nf2, MB, nvmax, bS, CT, RT)
    call up_sync_toc(UP_VX_GATHER)
    call up_tic(UP_VX_VERT)
    call native_block(b, m, nt)
    call up_sync_toc(UP_VX_VERT)
    if (live_on) then
       call vxb_flush_live(b, m, nf1)
       return
    endif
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

!> The flush of block b with the big GEMM restricted to the live sites L of the block (the sites P(1:N) of the ACCEPTED vertices; N
!> covers the update and the wrap sites).  K = 0 outside L x L (checked numerically on the host build: the wraps of the rejected
!> vertices live in A and B, not in K; A and B are NOT the unit matrix outside L, the wrap of a rejected vertex is not the identity).
!> With CL = C(:,L), RL = R(L,:), ml = |L|:  G += (CL K_LL) RL  [Ndim x Ndim x ml, the GEMM that dominates]; the two small ones
!> TC2 = C A and BR = B R keep the size m.  Then the unchanged k_scatter.  ml is read back to the host (one integer per block): the
!> GEMM sizes need it.  Only for N_FL = 1 (the vertex-block gate).
  Subroutine vxb_flush_live(b, m, nf)
    Implicit none
    Integer, intent(in) :: b, m, nf
    Integer :: ml
    Complex (Kind=Kind(0.d0)), parameter :: cone = (1.d0,0.d0), czero = (0.d0,0.d0)
    call up_tic(UP_VX_BLKEND)
    call k_live(m, b, MB, nvmax, size(vpl,1), bv, vacc, vrk, WI, vpl, flg, lvl, lvn)
    call Sync_to_host_i('vertex-block live count', 1, lvn(1))
    ml = lvn(1)
    if (ml > 0) call k_compact(m, ml, Ndim, MB, lvl, CT, RT, KA, CL, RL, KL)
    call up_sync_toc(UP_VX_BLKEND)
    call up_tic(UP_VX_GEMM)
    if (ml > 0) then
       call la_zgemm('N', 'N', Ndim, ml, ml, cone, CL(1,1), Ndim, KL(1,1), MB, czero, TC(1,1,1), Ndim)
       call la_zgemm('N', 'N', Ndim, Ndim, ml, cone, TC(1,1,1), Ndim, RL(1,1), MB, cone, G_d(1,1,nf), size(G_d,1))
    endif
    call la_zgemm('N', 'N', Ndim, m, m, cone, CT(1,1,1), Ndim, KA(1,m+1,1), MB, czero, TC(1,m+1,1), Ndim)
    call la_zgemm('N', 'N', m, Ndim, m, cone, Bm(1,1,1), MB, RT(1,1,1), MB, czero, BR(1,1,1), MB)
    call up_sync_toc(UP_VX_GEMM)
    call up_tic(UP_VX_SCATTER)
    call k_scatter(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, 1, nf, nf, MB, nvmax, bS, TC, BR, Gs)
    call up_sync_toc(UP_VX_SCATTER)
  end subroutine vxb_flush_live

!> Live slots of block b: slot a is live iff some accepted vertex of the block has a in P(1:nn), nn = max(rank, N of its wraps).
!> flg(a) = 0/1, lvl(1:ml) the live slots ascending, lvn(1) = ml.
  Subroutine k_live(m, b, mb, nvx, nvn, bv, vacc, vrk, WI, vpl, flg, lvl, lvn)
    Implicit none
    Integer, intent(in) :: m, b, mb, nvx, nvn
    Integer, intent(in) :: bv(2,nvx), vacc(nvx), vrk(nvx), WI(3,3,1,nvx), vpl(nvn,1,nvx)
    Integer, intent(inout) :: flg(mb), lvl(mb), lvn(1)
    Integer :: a, v, k, sl, nn, f, v1, v2, cnt
    v1 = bv(1,b); v2 = bv(2,b)
    !$omp target teams distribute parallel do private(v, k, sl, nn, f)
    do a = 1, m
       f = 0
       do v = v1, v2
          if (vacc(v) == 1) then
             nn = vrk(v)
             do sl = 1, 3
                if (WI(2,sl,1,v) /= 0) nn = max(nn, WI(1,sl,1,v))
             enddo
             do k = 1, nn
                if (vpl(k,1,v) == a) f = 1
             enddo
          endif
       enddo
       flg(a) = f
    enddo
    !$omp target private(a, cnt)
    cnt = 0
    do a = 1, m
       if (flg(a) == 1) then
          cnt = cnt + 1
          lvl(cnt) = a
       endif
    enddo
    lvn(1) = cnt
    !$omp end target
  end subroutine k_live

!> Compacted factors of the big flush GEMM for ml live slots lvl(1:ml) of a block of m slots: CL = C(:,L), RL = R(L,:), KL = K(L,L).
  Subroutine k_compact(m, ml, nd, mb, lvl, C, R, KA, CL, RL, KL)
    Implicit none
    Integer, intent(in) :: m, ml, nd, mb
    Integer, intent(in) :: lvl(mb)
    Complex (Kind=Kind(0.d0)), intent(in) :: C(nd,mb,1), R(mb,nd,1), KA(mb,2*mb,1)
    Complex (Kind=Kind(0.d0)), intent(inout) :: CL(nd,mb), RL(mb,nd), KL(mb,mb)
    Integer :: i, a, p, q
    !$omp target teams distribute parallel do collapse(2)
    do a = 1, ml
       do i = 1, nd
          CL(i,a) = C(i,lvl(a),1)
          RL(a,i) = R(lvl(a),i,1)
       enddo
    enddo
    !$omp target teams distribute parallel do collapse(2)
    do q = 1, ml
       do p = 1, ml
          KL(p,q) = KA(lvl(p),lvl(q),1)
       enddo
    enddo
  end subroutine k_compact

!> Declares the settings of the vertex-block kernel (all experimental): gpu_vxb (on, the default), gpu_vxb_m and gpu_vxb_nt
!> (0 = automatic), gpu_vxb_nat (-1 and 1: the native kernel, 0: vertex blocks off),
!> gpu_vxb_live (off by default: the flush GEMMs take the live columns of the block only).
  Subroutine Vxb_declare_settings()
    Implicit none
    Call Accel_declare_flag('gpu_vxb', .true., ACCEL_EXPERIMENTAL)
    Call Accel_declare_number('gpu_vxb_m', 0, 0, huge(0), ACCEL_EXPERIMENTAL)
    Call Accel_declare_number('gpu_vxb_nt', 0, 0, huge(0), ACCEL_EXPERIMENTAL)
    Call Accel_declare_number('gpu_vxb_nat', -1, -1, 1, ACCEL_EXPERIMENTAL)
    Call Accel_declare_flag('gpu_vxb_live', .false., ACCEL_EXPERIMENTAL)   ! flush only the live columns of a block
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
    !$omp target teams distribute parallel do collapse(3) private(nf)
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

!> G(:,S) = C A (TC(:,m+1:2m)), then G(S,:) = B Rr (BR) except G(S,S) = Gs
  Subroutine k_scatter(G, ld, nfg, nd, m, b, nfl, nf1, nf2, mb, nvx, S, T, Q, Gss)
    Implicit none
    Integer, intent(in) :: ld, nfg, nd, m, b, nfl, nf1, nf2, mb, nvx
    Complex (Kind=Kind(0.d0)), intent(inout) :: G(ld,ld,nfg)
    Integer, intent(in) :: S(mb,nvx)
    Complex (Kind=Kind(0.d0)), intent(in) :: T(nd,2*mb,nfl), Q(mb,nd,nfl), Gss(mb,mb,nfl)
    Integer :: fl, a, i, nf, c, cs
    !$omp target teams distribute parallel do collapse(3) private(nf)
    do fl = 1, nfl
       do a = 1, m
          do i = 1, nd
             nf = nf1
             if (fl == 2) nf = nf2
             G(i,S(a,b),nf) = T(i,m+a,fl)
          enddo
       enddo
    enddo
    !$omp target teams distribute parallel do collapse(3) private(nf, c, cs)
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
    !$omp target teams distribute parallel do collapse(3) private(n, nf, ntype, N1, i, l, sp, eo, po, mt, s, mr, mc, sr, sc, cf, f, zk)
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
