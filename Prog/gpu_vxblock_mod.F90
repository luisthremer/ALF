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
!> (lowrank_update_mod), for the models Kondo and tV; ALF_GPU_VXB=0 switches it off (standard device path).
!> ALF_GPU_VXB_M (sites per block, default 64), ALF_GPU_VXB_NT (threads of the block kernel, default 256).
!--------------------------------------------------------------------
#ifdef ALF_GPU
Module gpu_vxb_mod

  Use iso_fortran_env, only: int64
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  Use Fields_mod, only: Fields
  Use Hamiltonian_main, only: Calc_Fl_map, ham, N_FL, N_FL_eff, N_SUN, Ndim, nsigma, Op_V, reconstruction_needed
  Use Control, only: Control_upgrade, Control_upgrade_eff
  Use Random_Wrap, only: ranf_wrap
  Use Files_mod, only: str_to_upper
  Use QMC_runtime_var, only: get_ham_name
  Use linalg_mod, only: la_zgemm
  Use lowrank_update_mod, only: Lowrank_device_auto_std
  Use gpu_state_mod, only: g_d, gpu_env_int, gpu_env_is, info_line, nsigma_d, upd_cnt, V_E, V_exp, V_g, V_M, V_meta, &
       & V_NMAX, V_P, V_phi4, V_type, V_U
  Use gpu_wrap_mod, only: nd_factors, nd_work
  Use omp_lib, only: omp_get_thread_num, omp_get_num_threads
  Use gpu_uprof_mod, only: up_tic, up_toc, up_sync_toc, UP_VX_HOST, UP_VX_WMATS, UP_VX_GATHER, UP_VX_VERT, &
       & UP_VX_BLKEND, UP_VX_GEMM, UP_VX_SCATTER, UP_VX_RES

  Implicit none

  Private
  Public :: gpu_vxb_on, gpu_vxb_pass, gpu_vxb_finalize

  Integer, Parameter :: RMAX = 2                ! largest update rank (N_non_zero) of the block kernel
  Integer, Parameter :: NWS = 4                 ! largest operator size N of the block kernel (staged in team memory)
  Integer, Save :: vstate = -1                  ! -1 not decided, 0 off, 1 on
  Integer, Save :: MB = 64, NTH = 256, nvmax = 0, nfl = 0, NW = 1, DBG = 0
  Integer, Save :: KVER = 2                     ! block kernel: 2 explicit block state (P2.13), 1 pending columns (P2.11)
  Logical, Save :: fault_upd = .false.
  Integer(int64), Save :: n_pass = 0, n_blk = 0

  ! per pass (host + device): vertex n, active flag, accept flag, local slots of P(1:N) per flavour
  Integer, Allocatable, Save :: vn(:), vact(:), vacc(:), vpl(:,:,:)
  ! exp(Z1 E_m) (1:RMAX) and exp(Z1 alpha) (RMAX+1) per flavour; new field; Gama new, Gama old, S0, T0 ratio, acceptance draw
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: vex(:,:,:), vhs(:)
  Real    (Kind=Kind(0.d0)), Allocatable, Save :: vrw(:,:)
  ! blocks: first / last vertex (position in the pass), sites
  Integer, Allocatable, Save :: bv(:,:), bS(:,:), bsz(:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: ph_d(:)
  Integer, Allocatable, Save :: kcd(:)        ! pending columns per flavour at the end of the block kernel (device)
  ! wrap matrices of the pass (device only): WM(:,:,1,k,fl,v) = E (rows), WM(:,:,2,k,fl,v) = F (columns) of slot k = 1 (wrap
  ! before the update), 2 (after, rejected), 3 (after, accepted); WI(1:3,k,fl,v) = N, kind (0 none, 1 dense, 2 diagonal), columns first
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: WM(:,:,:,:,:,:)
  Integer, Allocatable, Save :: WI(:,:,:,:)
  ! device work (per flavour index fl = 1..N_FL_eff)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: Gs(:,:,:), Bm(:,:,:), KA(:,:,:), CT(:,:,:), RT(:,:,:), TC(:,:,:), BR(:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: pv(:,:,:,:)    ! (MB, MB, 4, nfl): pending columns X, Y, AP, BP of the block
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: gpb(:,:,:,:)   ! (RMAX, RMAX, nfl, 2): wrapped G(P,P) of a vertex (k_vx2)
  ! host scratch
  Type (Fields), Save :: fnew
  Logical, Save :: fnew_made = .false.
  Integer, Allocatable, Save :: slot(:)

Contains

!--------------------------------------------------------------------
!> @brief .true. iff the device vertex-block pass replaces the per-vertex loop of WRAPGRUP / WRAPGRDO (decided once).
  Logical function gpu_vxb_on(gpu_upd, lr_mode)
    Implicit none
    Logical, intent(in) :: gpu_upd       !< the device update path is active
    Integer, intent(in) :: lr_mode       !< gpu_lr_mode(): 0 = standard on the device
    Character (len=64) :: hn
    Character (len=200) :: line
    Integer :: n, nf
    Logical :: ok
    if (vstate < 0) then
       ok = gpu_upd .and. lr_mode == 0 .and. Lowrank_device_auto_std()
       ok = ok .and. .not. gpu_env_is('ALF_GPU_VXB', '0')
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
          call gpu_env_int('ALF_GPU_VXB_M', MB)
          call gpu_env_int('ALF_GPU_VXB_NT', NTH)
          call gpu_env_int('ALF_GPU_VXB_DBG', DBG)      ! timing experiments only: 1 no wraps, 2 no decision, 4 no accept
          call gpu_env_int('ALF_GPU_VXB_K', KVER)       ! debug: 1 = the P2.11 kernel
          if (KVER /= 1) KVER = 2
          MB = max(MB, V_NMAX)
          NTH = max(32, min(NTH, 1024))
          fault_upd = gpu_env_is('ALF_GPU_FAULT', 'upd')
          call vxb_alloc()
          vstate = 1
          write(line,'(A,I0,A,I0,A,I0,A)') 'GPU vertex blocks (P2.11): ACTIVE (whole vertex update on the device, delayed rank-k ' // &
               & 'update per block of <= ', MB, ' sites, ', NTH, ' threads, kernel ', KVER, ')'
          call info_line(line)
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
    allocate(bv(2,nvmax), bS(MB,nvmax), bsz(nvmax), ph_d(1), slot(Ndim))
    vn = 0; vact = 0; vacc = 0; vpl = 1; vex = (0.d0,0.d0); vhs = (0.d0,0.d0); vrw = 0.d0
    bv = 1; bS = 1; bsz = 0; ph_d = (1.d0,0.d0); slot = 0
    allocate(Gs(MB,MB,nfl), Bm(MB,MB,nfl), KA(MB,2*MB,nfl), CT(Ndim,MB,nfl), RT(MB,Ndim,nfl), TC(Ndim,2*MB,nfl), &
         & BR(MB,Ndim,nfl), pv(MB,MB,4,nfl))
    Gs = (0.d0,0.d0); Bm = Gs(1,1,1); KA = Gs(1,1,1); CT = Gs(1,1,1); RT = Gs(1,1,1); TC = Gs(1,1,1); BR = Gs(1,1,1)
    pv = Gs(1,1,1)
    !$omp target enter data map(to: vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d)
    !$omp target enter data map(to: Gs, Bm, KA, CT, RT, TC, BR, pv)
    allocate(WM(NW,NW,2,3,nfl,nvmax), WI(3,3,nfl,nvmax))
    !$omp target enter data map(alloc: WM, WI)
    allocate(kcd(2)); kcd = 0
    !$omp target enter data map(to: kcd)
    allocate(gpb(RMAX,RMAX,nfl,2)); gpb = (0.d0,0.d0)
    !$omp target enter data map(to: gpb)
  end subroutine vxb_alloc

!> @brief Frees the device arrays of the vertex-block pass (no-op if never allocated).
  Subroutine gpu_vxb_finalize()
    Implicit none
    if (.not. allocated(vn)) return
    !$omp target exit data map(delete: vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d)
    !$omp target exit data map(delete: Gs, Bm, KA, CT, RT, TC, BR, pv, WM, WI, kcd, gpb)
    deallocate(vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d, slot, Gs, Bm, KA, CT, RT, TC, BR, pv, WM, WI, kcd, gpb)
    vstate = -1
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
       if (nb == 0 .or. m + nin > MB .or. ksum + rk > MB) then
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
    !$omp target update to(vn(1:nv), vact(1:nv), vacc(1:nv), vpl(:,:,1:nv), vex(:,:,1:nv), vhs(1:nv), vrw(:,1:nv))
    !$omp target update to(bv(:,1:nb), bS(:,1:nb), bsz(1:nb), ph_d)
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
    !$omp target update from(vacc(1:nv), ph_d)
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
    if (KVER == 2) then
       call k_vx2(b, m, nt, Ndim, MB, nvmax, nfl, nf1, nf2, NTH, N_SUN, NW, merge(1, 0, fault_upd) + 2*DBG, &
            & vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, ph_d, CT, Gs, Bm, KA, pv, gpb, WM, WI)
       call up_sync_toc(UP_VX_VERT)
    else
       call k_vertices(b, m, nt, Ndim, MB, nvmax, nfl, nf1, nf2, NTH, N_SUN, NW, merge(1, 0, fault_upd) + 2*DBG, &
            & vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, ph_d, CT, Gs, Bm, KA, pv, WM, WI, kcd)
       call up_sync_toc(UP_VX_VERT)
       call up_tic(UP_VX_BLKEND)
       call k_blkend(m, MB, nfl, kcd, Gs, Bm, KA, pv)
       call up_sync_toc(UP_VX_BLKEND)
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


!--------------------------------------------------------------------
!> The vertex kernel of block b: one team; thread 0 takes the decisions, all threads share the O(m) and O(m k) work
!> (explicit thread loops and barriers; no internal procedures in the device code).
!> Delayed form inside the block, k pending columns (pv(:,:,q,fl), q = 1 X, 2 Y, 3 AP, 4 BP):
!>   Gs = Gs0 - X Y^T,  A = Aw - AP Y^T,  B = Bw + X BP^T,  K = AP BP^T
!> with Gs0, Aw, Bw the wrapped start values.  Wrap E (rows P): rows P of Gs0, Bw, X;  F (columns P): columns P of Gs0, Aw and
!> rows P of Y (F^T); one phase, the corner Gs0(P,P) one thread per element in Operator_mod's order.  Accept: new columns
!> X = Gs(:,P) Xr, Y = R_S^T Tri, AP = A(:,P) Xr, BP = B(P,:)^T Tri (current values).  k_blkend forms Gs, A, B, K.
!> The small data of a vertex (sites, wrap matrices) is staged in team memory one vertex ahead (buffer mod(v,2)).
  Subroutine k_vertices(b, m, nt, nd, mb, nvx, nfl, nf1, nf2, nth, nsun, nw, fault, vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, &
       & ph, C, Gs, Bm, KA, pv, WM, WI, kcd)
    Implicit none
    Integer, intent(in) :: b, m, nt, nd, mb, nvx, nfl, nf1, nf2, nth, nsun, nw, fault
    Integer, intent(in) :: vn(nvx), vact(nvx), vpl(V_NMAX,nfl,nvx), bv(2,nvx), bS(mb,nvx), WI(3,3,nfl,nvx)
    Integer, intent(inout) :: vacc(nvx), kcd(2)
    Complex (Kind=Kind(0.d0)), intent(in) :: vex(RMAX+1,nfl,nvx), vhs(nvx), C(nd,mb,nfl), WM(nw,nw,2,3,nfl,nvx)
    Real (Kind=Kind(0.d0)), intent(in) :: vrw(5,nvx)
    Complex (Kind=Kind(0.d0)), intent(inout) :: ph(1), Gs(mb,mb,nfl), Bm(mb,mb,nfl), KA(mb,2*mb,nfl), pv(mb,mb,4,nfl)

    Integer, parameter :: NS = 32                ! slices of the pending columns in the wrap phase (partial sums of Gs(P,P))
    ! team-shared
    Complex (Kind=Kind(0.d0)) :: Xr(RMAX,RMAX,2), Tr(RMAX,RMAX,2), gp(RMAX,RMAX,2), part(RMAX*RMAX,NS,2), phs
    Complex (Kind=Kind(0.d0)) :: sW(NWS,NWS,2,3,2,2)              ! staged WM of a vertex (E/F, slot, flavour, buffer)
    Integer :: sP(NWS,2,2), sI(3,3,2,2), sR(2,2)                    ! staged sites, WI, rank
    Integer :: rr(2), accf
    ! per thread
    Integer :: tid, nt_, v, n, fl, nf, i, j, a, w, idx, sl, l, k, q, N1, p1, hw, kc(2), e, ia, ib, r, cf, it, bf, bn, vv, nst
    Complex (Kind=Kind(0.d0)) :: zz(NWS), zc(NWS,NWS), pa(RMAX*RMAX), sm, s2v, rb, rt, s1, s2, D, m11, m12, m21, m22, tk
    Complex (Kind=Kind(0.d0)) :: Vp(RMAX,RMAX), Dl(RMAX), syu, sxv, Zx
    Real (Kind=Kind(0.d0)) :: weight
    Logical :: inP, dopart, any_w

    nst = nfl*(2*3*nw*nw + nw + 3*3 + 1)       ! staged values per vertex
    !$omp target teams num_teams(1) thread_limit(nth) private(Xr, Tr, gp, part, phs, sW, sP, sI, sR, rr, accf)
    !$omp parallel private(tid, nt_, v, n, fl, nf, i, j, a, w, idx, sl, l, k, q, N1, p1, hw, kc, e, ia, ib, r, cf, it, bf, bn, vv, &
    !$omp& zz, zc, pa, sm, s2v, rb, rt, s1, s2, D, m11, m12, m21, m22, tk, Vp, Dl, syu, sxv, Zx, weight, inP, dopart, any_w)
    tid = omp_get_thread_num()
    nt_ = omp_get_num_threads()
    kc = 0
    ! ---- start of the block: Gs0 = G0(S,S), Aw = Bw = 1; stage the first vertex ----
    do fl = 1, nfl
       do idx = tid, m*m - 1, nt_
          j = idx/m
          i = idx - j*m + 1
          j = j + 1
          Gs(i,j,fl) = C(bS(i,b), j, fl)
          Bm(i,j,fl) = (0.d0,0.d0)
          KA(i,m+j,fl) = (0.d0,0.d0)
          if (i == j) then
             Bm(i,j,fl) = (1.d0,0.d0)
             KA(i,m+j,fl) = (1.d0,0.d0)
          endif
       enddo
    enddo
    vv = bv(1,b)
    bn = mod(vv,2) + 1
    do idx = tid, nst - 1, nt_
       fl = idx/(nst/nfl) + 1
       e = idx - (fl-1)*(nst/nfl)
       if (e < 6*nw*nw) then
          q = e/(nw*nw)                  ! 0..5 = (E/F) + 2*(slot-1)
          e = e - q*nw*nw
          ia = e - (e/nw)*nw + 1
          ib = e/nw + 1
          sW(ia, ib, mod(q,2)+1, q/2+1, fl, bn) = WM(ia, ib, mod(q,2)+1, q/2+1, fl, vv)
       elseif (e < 6*nw*nw + nw) then
          sP(e - 6*nw*nw + 1, fl, bn) = vpl(e - 6*nw*nw + 1, fl, vv)
       elseif (e < 6*nw*nw + nw + 9) then
          e = e - 6*nw*nw - nw
          sI(mod(e,3)+1, e/3+1, fl, bn) = WI(mod(e,3)+1, e/3+1, fl, vv)
       else
          nf = nf1
          if (fl == 2) nf = nf2
          sR(fl, bn) = V_meta(5, vn(vv), nf)
       endif
    enddo
    if (tid == 0) phs = ph(1)
    !$omp barrier

    do v = bv(1,b), bv(2,b)
       n = vn(v)
       bf = mod(v,2) + 1
       do w = 1, 2
          ! ---- wrap: w = 1 before the update, w = 2 after it (slot 2 + accept flag); w = 1 of an active vertex also forms the
          !      partial sums of X(P,:) Y(P,:)^T for the decision; w = 1 stages the next vertex (so it always has a barrier) ----
          sl = 1
          if (w == 2) sl = 2 + vacc(v)
          dopart = (w == 1 .and. vact(v) == 1)
          any_w = dopart .or. (w == 1 .and. v < bv(2,b))
          ! from the global WI, not the staged copy: at w = 2 a phase without a barrier must not read a buffer that a
          ! faster thread already re-stages for vertex v + 2
          do fl = 1, nfl
             if (WI(2,sl,fl,v) /= 0) any_w = .true.
          enddo
          if (iand(fault/2, 1) == 1) any_w = (w == 1 .and. v < bv(2,b))
          if (any_w) then
             if (w == 1 .and. v < bv(2,b)) then
                vv = v + 1
                bn = mod(vv,2) + 1
                do idx = tid, nst - 1, nt_
                   fl = idx/(nst/nfl) + 1
                   e = idx - (fl-1)*(nst/nfl)
                   if (e < 6*nw*nw) then
                      q = e/(nw*nw)                  ! 0..5 = (E/F) + 2*(slot-1)
                      e = e - q*nw*nw
                      ia = e - (e/nw)*nw + 1
                      ib = e/nw + 1
                      sW(ia, ib, mod(q,2)+1, q/2+1, fl, bn) = WM(ia, ib, mod(q,2)+1, q/2+1, fl, vv)
                   elseif (e < 6*nw*nw + nw) then
                      sP(e - 6*nw*nw + 1, fl, bn) = vpl(e - 6*nw*nw + 1, fl, vv)
                   elseif (e < 6*nw*nw + nw + 9) then
                      e = e - 6*nw*nw - nw
                      sI(mod(e,3)+1, e/3+1, fl, bn) = WI(mod(e,3)+1, e/3+1, fl, vv)
                   else
                      nf = nf1
                      if (fl == 2) nf = nf2
                      sR(fl, bn) = V_meta(5, vn(vv), nf)
                   endif
                enddo
             endif
             do fl = 1, nfl
                hw = sI(2,sl,fl,bf)
                N1 = sI(1,sl,fl,bf)
                cf = sI(3,sl,fl,bf)
                r = sR(fl,bf)
                if (iand(fault/2, 1) == 1) hw = 0
                if (hw == 0 .and. .not. dopart) cycle
                do idx = tid, 4*m + NS, nt_
                   if (idx < 4*m) then
                      if (hw == 0) cycle
                      a = idx/m                          ! 0: Gs0 column i (rows P), 1: Gs0 row i (columns P), 2: Bw column i, 3: Aw row i
                      i = idx - a*m + 1
                      inP = .false.
                      do k = 1, N1
                         if (sP(k,fl,bf) == i) inP = .true.
                      enddo
                      if (a <= 1 .and. inP) cycle        ! the corner: last items
                      do k = 1, N1
                         p1 = sP(k,fl,bf)
                         if (a == 0) zz(k) = Gs(p1, i, fl)
                         if (a == 1) zz(k) = Gs(i, p1, fl)
                         if (a == 2) zz(k) = Bm(p1, i, fl)
                         if (a == 3) zz(k) = KA(i, m + p1, fl)
                      enddo
                      do k = 1, N1
                         if (a == 0 .or. a == 2) then
                            if (hw == 2) then
                               sm = sW(k,k,1,sl,fl,bf) * zz(k)
                            else
                               sm = sW(k,1,1,sl,fl,bf) * zz(1)
                               do q = 2, N1
                                  sm = sm + sW(k,q,1,sl,fl,bf) * zz(q)
                               enddo
                            endif
                         else
                            if (hw == 2) then
                               sm = zz(k) * sW(k,k,2,sl,fl,bf)
                            else
                               sm = zz(1) * sW(1,k,2,sl,fl,bf)
                               do q = 2, N1
                                  sm = sm + zz(q) * sW(q,k,2,sl,fl,bf)
                               enddo
                            endif
                         endif
                         p1 = sP(k,fl,bf)
                         if (a == 0) Gs(p1, i, fl) = sm
                         if (a == 1) Gs(i, p1, fl) = sm
                         if (a == 2) Bm(p1, i, fl) = sm
                         if (a == 3) KA(i, m + p1, fl) = sm
                      enddo
                   elseif (idx < 4*m + NS) then
                      ! slice: pending columns l = s, s + NS, ...: X(P,l) <- E X(P,l), Y(P,l) <- F^T Y(P,l); partial sums
                      it = idx - 4*m
                      do e = 1, RMAX*RMAX
                         pa(e) = (0.d0,0.d0)
                      enddo
                      do l = it + 1, kc(fl), NS
                         if (hw /= 0) then
                            do q = 1, 2
                               do k = 1, N1
                                  zz(k) = pv(sP(k,fl,bf), l, q, fl)
                               enddo
                               do k = 1, N1
                                  if (hw == 2) then
                                     if (q == 1) sm = sW(k,k,1,sl,fl,bf) * zz(k)
                                     if (q == 2) sm = zz(k) * sW(k,k,2,sl,fl,bf)
                                  elseif (q == 1) then
                                     sm = sW(k,1,1,sl,fl,bf) * zz(1)
                                     do e = 2, N1
                                        sm = sm + sW(k,e,1,sl,fl,bf) * zz(e)
                                     enddo
                                  else
                                     sm = zz(1) * sW(1,k,2,sl,fl,bf)
                                     do e = 2, N1
                                        sm = sm + zz(e) * sW(e,k,2,sl,fl,bf)
                                     enddo
                                  endif
                                  pv(sP(k,fl,bf), l, q, fl) = sm
                               enddo
                            enddo
                         endif
                         if (dopart) then
                            do ib = 1, r
                               do ia = 1, r
                                  pa(ia + (ib-1)*r) = pa(ia + (ib-1)*r) + pv(sP(ia,fl,bf), l, 1, fl) * pv(sP(ib,fl,bf), l, 2, fl)
                               enddo
                            enddo
                         endif
                      enddo
                      if (dopart) then
                         do e = 1, r*r
                            part(e, it+1, fl) = pa(e)
                         enddo
                      endif
                   elseif (hw /= 0) then
                      ! corner Gs0(P,P) <- E Gs0(P,P) F, one thread, the first side first (the order of the two-step wrap);
                      ! no other item of the phase reads or writes the corner
                      do k = 1, N1
                         do q = 1, N1
                            zc(k,q) = Gs(sP(k,fl,bf), sP(q,fl,bf), fl)
                         enddo
                      enddo
                      do e = 1, 2
                         if ((e == 1) .eqv. (cf == 1)) then
                            do k = 1, N1                       ! columns: zc <- zc F
                               do q = 1, N1
                                  zz(q) = zc(k,q)
                               enddo
                               do q = 1, N1
                                  if (hw == 2) then
                                     sm = zz(q) * sW(q,q,2,sl,fl,bf)
                                  else
                                     sm = zz(1) * sW(1,q,2,sl,fl,bf)
                                     do ia = 2, N1
                                        sm = sm + zz(ia) * sW(ia,q,2,sl,fl,bf)
                                     enddo
                                  endif
                                  zc(k,q) = sm
                               enddo
                            enddo
                         else
                            do q = 1, N1                       ! rows: zc <- E zc
                               do k = 1, N1
                                  zz(k) = zc(k,q)
                               enddo
                               do k = 1, N1
                                  if (hw == 2) then
                                     sm = sW(k,k,1,sl,fl,bf) * zz(k)
                                  else
                                     sm = sW(k,1,1,sl,fl,bf) * zz(1)
                                     do ia = 2, N1
                                        sm = sm + sW(k,ia,1,sl,fl,bf) * zz(ia)
                                     enddo
                                  endif
                                  zc(k,q) = sm
                               enddo
                            enddo
                         endif
                      enddo
                      do k = 1, N1
                         do q = 1, N1
                            Gs(sP(k,fl,bf), sP(q,fl,bf), fl) = zc(k,q)
                         enddo
                      enddo
                   endif
                enddo
             enddo
             !$omp barrier
          endif
          if (w == 2) exit
          if (vact(v) /= 1) cycle
          ! ---- decision (Upgrade2's ratio), Upgrade2's X and Tri (rk_xtri) ----
          if (tid == 0 .and. iand(fault/4, 1) == 1) then
             accf = 0
             if (vrw(5,v) < 0.3d0) accf = 1
             rr(1) = sR(1,bf); rr(2) = sR(2,bf)
          elseif (tid == 0) then
             accf = 0
             rt = (1.d0,0.d0)
             do fl = 1, nfl
                rr(fl) = sR(fl,bf)
                r = rr(fl)
                do ib = 1, r
                   do ia = 1, r
                      sm = (0.d0,0.d0)
                      do q = 1, min(NS, kc(fl))
                         sm = sm + part(ia + (ib-1)*r, q, fl)
                      enddo
                      gp(ia,ib,fl) = Gs(sP(ia,fl,bf), sP(ib,fl,bf), fl) - sm
                   enddo
                enddo
                D = (1.d0,0.d0)
                if (r == 1) then
                   D = vex(1,fl,v) + ( - (vex(1,fl,v) - 1.d0) * gp(1,1,fl) )
                elseif (r == 2) then
                   m11 = vex(1,fl,v) + ( - (vex(1,fl,v) - 1.d0) * gp(1,1,fl) )
                   m22 = vex(2,fl,v) + ( - (vex(2,fl,v) - 1.d0) * gp(2,2,fl) )
                   m12 = - (vex(2,fl,v) - 1.d0) * gp(1,2,fl)
                   m21 = - (vex(1,fl,v) - 1.d0) * gp(2,1,fl)
                   s1 = m11*m22
                   s2 = m21*m12
                   if (abs(s1) > abs(s2)) then
                      D = s1*(1.D0 - s2/s1)
                   else
                      D = s2*(s1/s2 - 1.D0)
                   endif
                endif
                rt = rt * (D * vex(RMAX+1,fl,v))
             enddo
             rt = (rt**dble(nsun)) * vrw(1,v) / vrw(2,v)
             weight = vrw(3,v) * vrw(4,v) * abs( real(phs * rt, kind=Kind(0.d0))/real(phs, kind=Kind(0.d0)) )
             if (weight > vrw(5,v)) then
                accf = 1
                vacc(v) = 1
                phs = phs * rt/sqrt(rt*conjg(rt))
                nsigma_d(n,nt) = vhs(v)
                do fl = 1, nfl
                   r = rr(fl)
                   if (r == 0) cycle
                   do k = 1, r
                      Dl(k) = vex(k,fl,v) - 1.d0
                      do q = 1, r
                         Vp(q,k) = - gp(k,q,fl)
                      enddo
                      Vp(k,k) = 1.d0 - gp(k,k,fl)
                   enddo
                   Xr(:,:,fl) = (0.d0,0.d0); Tr(:,:,fl) = (0.d0,0.d0)
                   Xr(1,1,fl) = Dl(1)/(1.d0 + Vp(1,1)*Dl(1))
                   Tr(1,1,fl) = 1.d0
                   if (r == 2) then
                      Xr(2,2,fl) = Dl(2)
                      Tr(2,2,fl) = 1.d0
                      Zx = 1.d0 + Dl(2)*Vp(2,2)
                      syu = - (Vp(2,1)*Tr(1,1,fl)) * Dl(2)
                      sxv = - (Xr(1,1,fl)*Vp(1,2))
                      Xr(:,2,fl) = Xr(:,2,fl) + Xr(:,1,fl)*syu
                      Tr(:,2,fl) = Tr(:,2,fl) + Tr(:,1,fl)*sxv
                      Zx = Zx - syu*sxv
                      Zx = 1.d0/Zx
                      Xr(:,2,fl) = Xr(:,2,fl) * Zx
                   endif
                   if (iand(fault, 1) == 1) Xr(:,:,fl) = Xr(:,:,fl) * (1.d0 + 1.d-6)     ! negative control ALF_GPU_FAULT=upd (G6)
                enddo
             endif
          endif
          !$omp barrier
          if (accf /= 1) cycle
          if (iand(fault/8, 1) == 1) cycle
          ! ---- new pending columns kc+1..kc+r: q = 1 X = Gs(:,P) Xr, 2 Y = R_S^T Tri, 3 AP = A(:,P) Xr, 4 BP = B(P,:)^T Tri ----
          do fl = 1, nfl
             r = rr(fl)
             if (r == 0) cycle
             do idx = tid, 4*m - 1, nt_
                q = idx/m
                i = idx - q*m + 1
                q = q + 1
                do k = 1, r
                   p1 = sP(k,fl,bf)
                   sm = (0.d0,0.d0)
                   if (q == 1) then
                      do l = 1, kc(fl)
                         sm = sm + pv(i,l,1,fl) * pv(p1,l,2,fl)
                      enddo
                      zz(k) = Gs(i,p1,fl) - sm
                   elseif (q == 2) then
                      do l = 1, kc(fl)
                         sm = sm + pv(p1,l,1,fl) * pv(i,l,2,fl)
                      enddo
                      zz(k) = Gs(p1,i,fl) - sm
                   elseif (q == 3) then
                      do l = 1, kc(fl)
                         sm = sm + pv(i,l,3,fl) * pv(p1,l,2,fl)
                      enddo
                      zz(k) = KA(i,m+p1,fl) - sm
                   else
                      do l = 1, kc(fl)
                         sm = sm + pv(p1,l,1,fl) * pv(i,l,4,fl)
                      enddo
                      zz(k) = Bm(p1,i,fl) + sm
                   endif
                enddo
                do a = 1, r
                   if (q == 1 .or. q == 3) then
                      s2v = zz(1) * Xr(1,a,fl)
                      do k = 2, r
                         s2v = s2v + zz(k) * Xr(k,a,fl)
                      enddo
                   elseif (q == 2) then
                      s2v = (0.d0,0.d0)
                      do k = 1, r
                         rb = - zz(k)
                         if (i == sP(k,fl,bf)) rb = 1.d0 - zz(k)
                         s2v = s2v + Tr(k,a,fl) * rb
                      enddo
                   else
                      s2v = Tr(1,a,fl) * zz(1)
                      do k = 2, r
                         s2v = s2v + Tr(k,a,fl) * zz(k)
                      enddo
                   endif
                   pv(i, kc(fl)+a, q, fl) = s2v
                enddo
             enddo
          enddo
          do fl = 1, nfl
             kc(fl) = kc(fl) + rr(fl)
          enddo
          !$omp barrier
       enddo
    enddo
    if (tid == 0) then
       ph(1) = phs
       kcd(1) = kc(1)
       kcd(2) = kc(2)
    endif
    !$omp end parallel
    !$omp end target teams

  end subroutine k_vertices

!> End of a block (all of the device): Gs = Gs0 - X Y^T, A = Aw - AP Y^T, B = Bw + X BP^T, K = AP BP^T
  Subroutine k_blkend(m, mb, nfl, kcd, Gs, Bm, KA, pv)
    Implicit none
    Integer, intent(in) :: m, mb, nfl
    Integer, intent(in) :: kcd(2)
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gs(mb,mb,nfl), Bm(mb,mb,nfl), KA(mb,2*mb,nfl)
    Complex (Kind=Kind(0.d0)), intent(in) :: pv(mb,mb,4,nfl)
    Integer :: fl, i, j, l
    Complex (Kind=Kind(0.d0)) :: s0, s1, s2, s3
    !$omp target teams distribute parallel do collapse(3) private(l, s0, s1, s2, s3)
    do fl = 1, nfl
       do j = 1, m
          do i = 1, m
             s0 = (0.d0,0.d0); s1 = s0; s2 = s0; s3 = s0
             do l = 1, kcd(fl)
                s0 = s0 + pv(i,l,1,fl) * pv(j,l,2,fl)
                s1 = s1 + pv(i,l,3,fl) * pv(j,l,2,fl)
                s2 = s2 + pv(i,l,1,fl) * pv(j,l,4,fl)
                s3 = s3 + pv(i,l,3,fl) * pv(j,l,4,fl)
             enddo
             Gs(i,j,fl) = Gs(i,j,fl) - s0
             KA(i,m+j,fl) = KA(i,m+j,fl) - s1
             Bm(i,j,fl) = Bm(i,j,fl) + s2
             KA(i,j,fl) = s3
          enddo
       enddo
    enddo
  end subroutine k_blkend

!--------------------------------------------------------------------
!> P2.13: the vertex kernel of block b with the block state kept explicit (G_SS = Gs, A = KA(:,m+1:2m), B = Bm,
!> K = KA(:,1:m), all m x m, updated in place), one team.  Per vertex v:
!>   phase W: the wrap after v - 1 (slot 2 + accept of v - 1) and the wrap before v (slot 1) in one phase:
!>            rows of Gs / B by column items, columns of Gs / A by row items, the corner Gs(Q,Q) (Q = sites of both wraps)
!>            by one thread, which also copies the wrapped Gs(P,P) of v to gpb(:,:,fl,parity of v);   barrier
!>   decision: every thread computes it from gpb (Upgrade2's ratio, the 2x2 determinant branch); no barrier if rejected
!>            (the next phase W writes the other parity of gpb)
!>   accept:  c = Gs(:,P) X, t = Tri^T (E_P^T - Gs(P,:)), aP = A(:,P) X, bP = Tri^T B(P,:) -> pv;   barrier
!>            Gs -= c t, A -= aP t, B += c bP, K += aP bP;   barrier
!> The algebra is that of k_vertices (same wraps, same ratio, same X and Tri); only the order of the sums differs.
  Subroutine k_vx2(b, m, nt, nd, mb, nvx, nfl, nf1, nf2, nth, nsun, nw, fault, vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, &
       & ph, C, Gs, Bm, KA, pv, gpb, WM, WI)
    Implicit none
    Integer, intent(in) :: b, m, nt, nd, mb, nvx, nfl, nf1, nf2, nth, nsun, nw, fault
    Integer, intent(in) :: vn(nvx), vact(nvx), vpl(V_NMAX,nfl,nvx), bv(2,nvx), bS(mb,nvx), WI(3,3,nfl,nvx)
    Integer, intent(inout) :: vacc(nvx)
    Complex (Kind=Kind(0.d0)), intent(in) :: vex(RMAX+1,nfl,nvx), vhs(nvx), C(nd,mb,nfl), WM(nw,nw,2,3,nfl,nvx)
    Real (Kind=Kind(0.d0)), intent(in) :: vrw(5,nvx)
    Complex (Kind=Kind(0.d0)), intent(inout) :: ph(1), Gs(mb,mb,nfl), Bm(mb,mb,nfl), KA(mb,2*mb,nfl), pv(mb,mb,4,nfl)
    Complex (Kind=Kind(0.d0)), intent(inout) :: gpb(RMAX,RMAX,nfl,2)

    Integer, parameter :: QMX = 2*NWS + RMAX
    Integer :: tid, nt_, v, u, n, fl, nf, i, j, a, k, q, l, idx, e, r, w, nq, nqp, pacc, accf, nit, ww
    Integer :: hw(2), N1(2), cf(2), sl(2), vw(2), pq(NWS,2), pr(RMAX), qs(QMX), rr(2)
    Complex (Kind=Kind(0.d0)) :: zz(NWS), zc(QMX,QMX), sm, s1, s2, D, m11, m12, m21, m22, rt, phs, Zx, syu, sxv, rb
    Complex (Kind=Kind(0.d0)) :: gp(RMAX,RMAX,2), Xr(RMAX,RMAX,2), Tr(RMAX,RMAX,2), Vp(RMAX,RMAX), Dl(RMAX)
    Real (Kind=Kind(0.d0)) :: weight
    Logical :: inq, anyw

    !$omp target teams num_teams(1) thread_limit(nth)
    !$omp parallel private(tid, nt_, v, u, n, fl, nf, i, j, a, k, q, l, idx, e, r, w, nq, nqp, pacc, accf, nit, ww, hw, N1, cf, &
    !$omp& sl, vw, pq, pr, qs, rr, zz, zc, sm, s1, s2, D, m11, m12, m21, m22, rt, phs, Zx, syu, sxv, rb, gp, Xr, Tr, Vp, Dl, weight, &
    !$omp& inq, anyw)
    tid = omp_get_thread_num()
    nt_ = omp_get_num_threads()
    ! ---- start of the block: Gs = G0(S,S), A = B = 1, K = 0 ----
    do fl = 1, nfl
       do idx = tid, m*m - 1, nt_
          j = idx/m
          i = idx - j*m + 1
          j = j + 1
          Gs(i,j,fl) = C(bS(i,b), j, fl)
          Bm(i,j,fl) = (0.d0,0.d0)
          KA(i,j,fl) = (0.d0,0.d0)
          KA(i,m+j,fl) = (0.d0,0.d0)
          if (i == j) then
             Bm(i,j,fl) = (1.d0,0.d0)
             KA(i,m+j,fl) = (1.d0,0.d0)
          endif
       enddo
    enddo
    phs = ph(1)
    pacc = 0
    !$omp barrier

    do v = bv(1,b), bv(2,b) + 1
       u = v - 1
       ! ---- phase W: wrap 1 = after u (if u in the block), wrap 2 = before v (if v in the block) ----
       do fl = 1, nfl
          vw(1) = u; sl(1) = 2 + pacc
          vw(2) = v; sl(2) = 1
          do w = 1, 2
             hw(w) = 0; N1(w) = 0; cf(w) = 0
             if ((w == 1 .and. u >= bv(1,b)) .or. (w == 2 .and. v <= bv(2,b))) then
                hw(w) = WI(2,sl(w),fl,vw(w))
                N1(w) = WI(1,sl(w),fl,vw(w))
                cf(w) = WI(3,sl(w),fl,vw(w))
             endif
             if (iand(fault/2, 1) == 1) hw(w) = 0
             if (hw(w) == 0) N1(w) = 0
          enddo
          ! Q = union of the wrapped sites; pq(k,w) = position of site k of wrap w in Q
          nq = 0
          do w = 1, 2
             do k = 1, N1(w)
                i = vpl(k,fl,vw(w))
                e = 0
                do q = 1, nq
                   if (qs(q) == i) e = q
                enddo
                if (e == 0) then
                   nq = nq + 1
                   qs(nq) = i
                   e = nq
                endif
                pq(k,w) = e
             enddo
          enddo
          ! the rank-r sites of v (decision block), appended to the corner copy only
          nqp = nq
          r = 0
          if (v <= bv(2,b)) then
             nf = nf1
             if (fl == 2) nf = nf2
             r = V_meta(5, vn(v), nf)
             do k = 1, r
                i = vpl(k,fl,v)
                e = 0
                do q = 1, nqp
                   if (qs(q) == i) e = q
                enddo
                if (e == 0) then
                   nqp = nqp + 1
                   qs(nqp) = i
                   e = nqp
                endif
                pr(k) = e
             enddo
          endif
          nit = -1
          if (nq > 0) nit = 2*m - 1
          do idx = tid, nit, nt_
             if (idx < m) then
                ! column j: rows Q of B, and of Gs if j is not in Q (E from the left, wrap 1 then wrap 2)
                j = idx + 1
                inq = .false.
                do q = 1, nq
                   if (qs(q) == j) inq = .true.
                enddo
                do e = 1, 2
                   if (e == 2 .and. inq) exit
                   do w = 1, 2
                      if (hw(w) == 0) cycle
                      do k = 1, N1(w)
                         i = qs(pq(k,w))
                         if (e == 1) zz(k) = Bm(i,j,fl)
                         if (e == 2) zz(k) = Gs(i,j,fl)
                      enddo
                      do k = 1, N1(w)
                         if (hw(w) == 2) then
                            sm = WM(k,k,1,sl(w),fl,vw(w)) * zz(k)
                         else
                            sm = WM(k,1,1,sl(w),fl,vw(w)) * zz(1)
                            do q = 2, N1(w)
                               sm = sm + WM(k,q,1,sl(w),fl,vw(w)) * zz(q)
                            enddo
                         endif
                         i = qs(pq(k,w))
                         if (e == 1) Bm(i,j,fl) = sm
                         if (e == 2) Gs(i,j,fl) = sm
                      enddo
                   enddo
                enddo
             elseif (idx < 2*m) then
                ! row i: columns Q of A, and of Gs if i is not in Q (F from the right)
                i = idx - m + 1
                inq = .false.
                do q = 1, nq
                   if (qs(q) == i) inq = .true.
                enddo
                do e = 1, 2
                   if (e == 2 .and. inq) exit
                   do w = 1, 2
                      if (hw(w) == 0) cycle
                      do k = 1, N1(w)
                         j = qs(pq(k,w))
                         if (e == 1) zz(k) = KA(i,m+j,fl)
                         if (e == 2) zz(k) = Gs(i,j,fl)
                      enddo
                      do k = 1, N1(w)
                         if (hw(w) == 2) then
                            sm = zz(k) * WM(k,k,2,sl(w),fl,vw(w))
                         else
                            sm = zz(1) * WM(1,k,2,sl(w),fl,vw(w))
                            do q = 2, N1(w)
                               sm = sm + zz(q) * WM(q,k,2,sl(w),fl,vw(w))
                            enddo
                         endif
                         j = qs(pq(k,w))
                         if (e == 1) KA(i,m+j,fl) = sm
                         if (e == 2) Gs(i,j,fl) = sm
                      enddo
                   enddo
                enddo
             endif
          enddo
          if (tid == 0) then
             ! corner Gs(Q',Q') (Q' = Q + the rank sites of v): both wraps in order, each in Operator_mod's order (cf = 1: columns
             ! first); stores Gs(Q,Q) and the decision block gpb(1:r,1:r) of v
             do l = 1, nqp
                do k = 1, nqp
                   zc(k,l) = Gs(qs(k), qs(l), fl)
                enddo
             enddo
             do w = 1, 2
                if (hw(w) == 0) cycle
                do ww = 1, 2
                   if ((ww == 1) .eqv. (cf(w) == 1)) then
                      do i = 1, nqp                         ! columns: zc(i,P) <- zc(i,P) F
                         do k = 1, N1(w)
                            zz(k) = zc(i, pq(k,w))
                         enddo
                         do k = 1, N1(w)
                            if (hw(w) == 2) then
                               sm = zz(k) * WM(k,k,2,sl(w),fl,vw(w))
                            else
                               sm = zz(1) * WM(1,k,2,sl(w),fl,vw(w))
                               do q = 2, N1(w)
                                  sm = sm + zz(q) * WM(q,k,2,sl(w),fl,vw(w))
                               enddo
                            endif
                            zc(i, pq(k,w)) = sm
                         enddo
                      enddo
                   else
                      do j = 1, nqp                         ! rows: zc(P,j) <- E zc(P,j)
                         do k = 1, N1(w)
                            zz(k) = zc(pq(k,w), j)
                         enddo
                         do k = 1, N1(w)
                            if (hw(w) == 2) then
                               sm = WM(k,k,1,sl(w),fl,vw(w)) * zz(k)
                            else
                               sm = WM(k,1,1,sl(w),fl,vw(w)) * zz(1)
                               do q = 2, N1(w)
                                  sm = sm + WM(k,q,1,sl(w),fl,vw(w)) * zz(q)
                               enddo
                            endif
                            zc(pq(k,w), j) = sm
                         enddo
                      enddo
                   endif
                enddo
             enddo
             do l = 1, nq
                do k = 1, nq
                   Gs(qs(k), qs(l), fl) = zc(k,l)
                enddo
             enddo
             do l = 1, r
                do k = 1, r
                   gpb(k,l,fl,mod(v,2)+1) = zc(pr(k), pr(l))
                enddo
             enddo
          endif
       enddo
       !$omp barrier
       if (v > bv(2,b)) exit
       pacc = 0
       if (vact(v) /= 1) cycle
       n = vn(v)
       ! ---- decision, in every thread (same values, same result) ----
       accf = 0
       if (iand(fault/4, 1) == 1) then
          if (vrw(5,v) < 0.3d0) accf = 1
          do fl = 1, nfl
             nf = nf1
             if (fl == 2) nf = nf2
             rr(fl) = V_meta(5, n, nf)
             r = rr(fl)
             do l = 1, r
                do k = 1, r
                   gp(k,l,fl) = gpb(k,l,fl,mod(v,2)+1)
                enddo
             enddo
          enddo
       else
          rt = (1.d0,0.d0)
          do fl = 1, nfl
             nf = nf1
             if (fl == 2) nf = nf2
             rr(fl) = V_meta(5, n, nf)
             r = rr(fl)
             do l = 1, r
                do k = 1, r
                   gp(k,l,fl) = gpb(k,l,fl,mod(v,2)+1)
                enddo
             enddo
             D = (1.d0,0.d0)
             if (r == 1) then
                D = vex(1,fl,v) + ( - (vex(1,fl,v) - 1.d0) * gp(1,1,fl) )
             elseif (r == 2) then
                m11 = vex(1,fl,v) + ( - (vex(1,fl,v) - 1.d0) * gp(1,1,fl) )
                m22 = vex(2,fl,v) + ( - (vex(2,fl,v) - 1.d0) * gp(2,2,fl) )
                m12 = - (vex(2,fl,v) - 1.d0) * gp(1,2,fl)
                m21 = - (vex(1,fl,v) - 1.d0) * gp(2,1,fl)
                s1 = m11*m22
                s2 = m21*m12
                if (abs(s1) > abs(s2)) then
                   D = s1*(1.D0 - s2/s1)
                else
                   D = s2*(s1/s2 - 1.D0)
                endif
             endif
             rt = rt * (D * vex(RMAX+1,fl,v))
          enddo
          rt = (rt**dble(nsun)) * vrw(1,v) / vrw(2,v)
          weight = vrw(3,v) * vrw(4,v) * abs( real(phs * rt, kind=Kind(0.d0))/real(phs, kind=Kind(0.d0)) )
          if (weight > vrw(5,v)) then
             accf = 1
             phs = phs * rt/sqrt(rt*conjg(rt))
          endif
       endif
       if (accf /= 1) cycle
       pacc = 1
       if (tid == 0) then
          vacc(v) = 1
          nsigma_d(n,nt) = vhs(v)
       endif
       ! Upgrade2's X and Tri (rk_xtri), every thread
       do fl = 1, nfl
          r = rr(fl)
          if (r == 0) cycle
          do k = 1, r
             Dl(k) = vex(k,fl,v) - 1.d0
             do q = 1, r
                Vp(q,k) = - gp(k,q,fl)
             enddo
             Vp(k,k) = 1.d0 - gp(k,k,fl)
          enddo
          Xr(:,:,fl) = (0.d0,0.d0); Tr(:,:,fl) = (0.d0,0.d0)
          Xr(1,1,fl) = Dl(1)/(1.d0 + Vp(1,1)*Dl(1))
          Tr(1,1,fl) = 1.d0
          if (r == 2) then
             Xr(2,2,fl) = Dl(2)
             Tr(2,2,fl) = 1.d0
             Zx = 1.d0 + Dl(2)*Vp(2,2)
             syu = - (Vp(2,1)*Tr(1,1,fl)) * Dl(2)
             sxv = - (Xr(1,1,fl)*Vp(1,2))
             Xr(:,2,fl) = Xr(:,2,fl) + Xr(:,1,fl)*syu
             Tr(:,2,fl) = Tr(:,2,fl) + Tr(:,1,fl)*sxv
             Zx = Zx - syu*sxv
             Zx = 1.d0/Zx
             Xr(:,2,fl) = Xr(:,2,fl) * Zx
          endif
          if (iand(fault, 1) == 1) Xr(:,:,fl) = Xr(:,:,fl) * (1.d0 + 1.d-6)     ! negative control ALF_GPU_FAULT=upd (G6)
       enddo
       if (iand(fault/8, 1) == 1) cycle
       ! ---- accept, step 1: q = 1 c = Gs(:,P) X, 2 t = Tri^T (E_P^T - Gs(P,:)), 3 aP = A(:,P) X, 4 bP = Tri^T B(P,:) ----
       do fl = 1, nfl
          r = rr(fl)
          if (r == 0) cycle
          do idx = tid, 4*m - 1, nt_
             q = idx/m
             i = idx - q*m + 1
             q = q + 1
             do k = 1, r
                j = vpl(k,fl,v)
                if (q == 1) zz(k) = Gs(i,j,fl)
                if (q == 2) then
                   rb = - Gs(j,i,fl)
                   if (i == j) rb = 1.d0 - Gs(j,i,fl)
                   zz(k) = rb
                endif
                if (q == 3) zz(k) = KA(i,m+j,fl)
                if (q == 4) zz(k) = Bm(j,i,fl)
             enddo
             do a = 1, r
                if (q == 1 .or. q == 3) then
                   sm = zz(1) * Xr(1,a,fl)
                   do k = 2, r
                      sm = sm + zz(k) * Xr(k,a,fl)
                   enddo
                else
                   sm = Tr(1,a,fl) * zz(1)
                   do k = 2, r
                      sm = sm + Tr(k,a,fl) * zz(k)
                   enddo
                endif
                pv(i,a,q,fl) = sm
             enddo
          enddo
       enddo
       !$omp barrier
       ! ---- accept, step 2: rank-r update of Gs, A, B, K ----
       do fl = 1, nfl
          r = rr(fl)
          if (r == 0) cycle
          do idx = tid, m*m - 1, nt_
             j = idx/m
             i = idx - j*m + 1
             j = j + 1
             sm = (0.d0,0.d0); s1 = sm; s2 = sm; rt = sm
             do a = 1, r
                sm = sm + pv(i,a,1,fl) * pv(j,a,2,fl)
                s1 = s1 + pv(i,a,3,fl) * pv(j,a,2,fl)
                s2 = s2 + pv(i,a,1,fl) * pv(j,a,4,fl)
                rt = rt + pv(i,a,3,fl) * pv(j,a,4,fl)
             enddo
             Gs(i,j,fl) = Gs(i,j,fl) - sm
             KA(i,m+j,fl) = KA(i,m+j,fl) - s1
             Bm(i,j,fl) = Bm(i,j,fl) + s2
             KA(i,j,fl) = KA(i,j,fl) + rt
          enddo
       enddo
       !$omp barrier
    enddo
    if (tid == 0) ph(1) = phs
    !$omp end parallel
    !$omp end target teams
  end subroutine k_vx2

end Module gpu_vxb_mod
#endif
