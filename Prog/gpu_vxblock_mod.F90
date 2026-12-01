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

  Implicit none

  Private
  Public :: gpu_vxb_on, gpu_vxb_pass, gpu_vxb_finalize

  Integer, Parameter :: RMAX = 2                ! largest update rank (N_non_zero) of the block kernel
  Integer, Save :: vstate = -1                  ! -1 not decided, 0 off, 1 on
  Integer, Save :: MB = 64, NTH = 256, nvmax = 0, nfl = 0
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
  ! device work (per flavour index fl = 1..N_FL_eff)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: Gs(:,:,:), Bm(:,:,:), KA(:,:,:), CT(:,:,:), RT(:,:,:), TC(:,:,:), BR(:,:,:)
  Complex (Kind=Kind(0.d0)), Allocatable, Save :: pv(:,:,:,:)    ! (MB, RMAX, 4, nfl): c, t^T, aP, bP^T of the accept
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
       ok = ok .and. (trim(hn) == 'KONDO' .or. trim(hn) == 'TV')       ! ham%S0 = 1: proposals of a pass are independent
       ok = ok .and. .not. reconstruction_needed .and. N_FL_eff == N_FL .and. N_FL <= 2
       if (ok) then
          do nf = 1, N_FL
             do n = 1, size(Op_V,1)
                if (Op_V(n,nf)%N_non_zero > RMAX .or. Op_V(n,nf)%N > V_NMAX .or. Op_V(n,nf)%get_g_t_alloc()) ok = .false.
             enddo
          enddo
       endif
       vstate = 0
       if (ok) then
          call gpu_env_int('ALF_GPU_VXB_M', MB)
          call gpu_env_int('ALF_GPU_VXB_NT', NTH)
          MB = max(MB, V_NMAX)
          fault_upd = gpu_env_is('ALF_GPU_FAULT', 'upd')
          call vxb_alloc()
          vstate = 1
          write(line,'(A,I0,A,I0,A)') 'GPU vertex blocks (P2.11): ACTIVE (whole vertex update on the device, delayed rank-k ' // &
               & 'update per block of <= ', MB, ' sites, ', NTH, ' threads)'
          call info_line(line)
       endif
    endif
    gpu_vxb_on = (vstate == 1)
  end function gpu_vxb_on

  Subroutine vxb_alloc()
    Implicit none
    nvmax = size(Op_V,1)
    nfl = N_FL_eff
    allocate(vn(nvmax), vact(nvmax), vacc(nvmax), vpl(V_NMAX,nfl,nvmax), vex(RMAX+1,nfl,nvmax), vhs(nvmax), vrw(5,nvmax))
    allocate(bv(2,nvmax), bS(MB,nvmax), bsz(nvmax), ph_d(1), slot(Ndim))
    vn = 0; vact = 0; vacc = 0; vpl = 1; vex = (0.d0,0.d0); vhs = (0.d0,0.d0); vrw = 0.d0
    bv = 1; bS = 1; bsz = 0; ph_d = (1.d0,0.d0); slot = 0
    allocate(Gs(MB,MB,nfl), Bm(MB,MB,nfl), KA(MB,2*MB,nfl), CT(Ndim,MB,nfl), RT(MB,Ndim,nfl), TC(Ndim,2*MB,nfl), &
         & BR(MB,Ndim,nfl), pv(MB,RMAX,4,nfl))
    Gs = (0.d0,0.d0); Bm = Gs(1,1,1); KA = Gs(1,1,1); CT = Gs(1,1,1); RT = Gs(1,1,1); TC = Gs(1,1,1); BR = Gs(1,1,1)
    pv = Gs(1,1,1)
    !$omp target enter data map(to: vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d)
    !$omp target enter data map(to: Gs, Bm, KA, CT, RT, TC, BR, pv)
  end subroutine vxb_alloc

!> @brief Frees the device arrays of the vertex-block pass (no-op if never allocated).
  Subroutine gpu_vxb_finalize()
    Implicit none
    if (.not. allocated(vn)) return
    !$omp target exit data map(delete: vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d)
    !$omp target exit data map(delete: Gs, Bm, KA, CT, RT, TC, BR, pv)
    deallocate(vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, bsz, ph_d, slot, Gs, Bm, KA, CT, RT, TC, BR, pv)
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
          do k = 1, Op_V(n,nf)%N
             if (slot(Op_V(n,nf)%P(k)) == 0) nin = nin + 1
          enddo
       enddo
       if (nb == 0 .or. m + nin > MB) then
          if (nb > 0) then
             do i = 1, m
                slot(bS(i,nb)) = 0
             enddo
             bsz(nb) = m
          endif
          nb = nb + 1
          bv(1,nb) = v
          m = 0
       endif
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

    ! ---- device: one kernel and one flush per block ----
    do b = 1, nb
       call vxb_block(b, bsz(b), nt, dir)
    enddo
    n_blk = n_blk + nb

    ! ---- host: results ----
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
    call k_gather(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, nfl, nf1, nf2, MB, nvmax, bS, CT, RT)
    call k_vertices(b, m, nt, dir, Ndim, MB, nvmax, nfl, nf1, nf2, NTH, N_SUN, merge(1, 0, fault_upd), &
         & vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, ph_d, CT, Gs, Bm, KA, pv)
    do fl = 1, nfl
       nf = Calc_Fl_map(fl)
       ! TC = C [K | A];  G += (C K) Rr;  BR = B Rr
       call la_zgemm('N', 'N', Ndim, 2*m, m, cone, CT(1,1,fl), Ndim, KA(1,1,fl), MB, czero, TC(1,1,fl), Ndim)
       call la_zgemm('N', 'N', Ndim, Ndim, m, cone, TC(1,1,fl), Ndim, RT(1,1,fl), MB, cone, G_d(1,1,nf), size(G_d,1))
       call la_zgemm('N', 'N', m, Ndim, m, cone, Bm(1,1,fl), MB, RT(1,1,fl), MB, czero, BR(1,1,fl), MB)
    enddo
    call k_scatter(G_d, size(G_d,1), size(G_d,3), Ndim, m, b, nfl, nf1, nf2, MB, nvmax, bS, TC, BR, Gs)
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
!> The vertex kernel of block b: one team; thread 0 builds the wrap matrices and takes the decisions, all threads share the
!> O(m) and O(m^2) work (explicit thread loops and barriers; no internal procedures in the device code).
  Subroutine k_vertices(b, m, nt, dir, nd, mb, nvx, nfl, nf1, nf2, nth, nsun, fault, vn, vact, vacc, vpl, vex, vhs, vrw, bv, bS, &
       & ph, C, Gs, Bm, KA, pv)
    Implicit none
    Integer, intent(in) :: b, m, nt, dir, nd, mb, nvx, nfl, nf1, nf2, nth, nsun, fault
    Integer, intent(in) :: vn(nvx), vact(nvx), vpl(V_NMAX,nfl,nvx), bv(2,nvx), bS(mb,nvx)
    Integer, intent(inout) :: vacc(nvx)
    Complex (Kind=Kind(0.d0)), intent(in) :: vex(RMAX+1,nfl,nvx), vhs(nvx), C(nd,mb,nfl)
    Real (Kind=Kind(0.d0)), intent(in) :: vrw(5,nvx)
    Complex (Kind=Kind(0.d0)), intent(inout) :: ph(1), Gs(mb,mb,nfl), Bm(mb,mb,nfl), KA(mb,2*mb,nfl), pv(mb,RMAX,4,nfl)

    ! team-shared
    Complex (Kind=Kind(0.d0)) :: Ew(V_NMAX,V_NMAX,2), Fw(V_NMAX,V_NMAX,2), Xr(RMAX,RMAX,2), Tr(RMAX,RMAX,2), phs
    Integer :: hw(2), nw(2), cf(2), rr(2), accf
    ! per thread
    Integer :: tid, nt_, v, n, fl, nf, i, j, a, w, idx, ntype, l, k, q, N1, p1, sp, eo, po, mt(5), s, mr, mc, sr, sc
    Complex (Kind=Kind(0.d0)) :: zz(V_NMAX), zk(V_NMAX), sm, rb, rt, s1, s2, D, m11, m12, m21, m22
    Complex (Kind=Kind(0.d0)) :: Vp(RMAX,RMAX), Dl(RMAX), syu, sxv, Zx
    Real (Kind=Kind(0.d0)) :: weight
    Logical :: rows

    !$omp target teams num_teams(1) thread_limit(nth) private(Ew, Fw, Xr, Tr, phs, hw, nw, cf, rr, accf)
    !$omp parallel private(tid, nt_, v, n, fl, nf, i, j, a, w, idx, ntype, l, k, q, N1, p1, sp, eo, po, mt, s, mr, mc, sr, sc, &
    !$omp& zz, zk, sm, rb, rt, s1, s2, D, m11, m12, m21, m22, Vp, Dl, syu, sxv, Zx, weight, rows)
    tid = omp_get_thread_num()
    nt_ = omp_get_num_threads()
    ! ---- start of the block: Gs = G0(S,S), A = B = 1, K = 0 ----
    do idx = tid, nfl*m*m - 1, nt_
       fl = idx/(m*m) + 1
       j = mod(idx, m*m)/m + 1
       i = mod(idx, m) + 1
       Gs(i,j,fl) = C(bS(i,b), j, fl)
       Bm(i,j,fl) = (0.d0,0.d0)
       KA(i,j,fl) = (0.d0,0.d0)
       KA(i,m+j,fl) = (0.d0,0.d0)
       if (i == j) then
          Bm(i,j,fl) = (1.d0,0.d0)
          KA(i,m+j,fl) = (1.d0,0.d0)
       endif
    enddo
    if (tid == 0) phs = ph(1)
    !$omp barrier

    do v = bv(1,b), bv(2,b)
       n = vn(v)
       do w = 1, 2
          ! ---- wrap: w = 1 before the update, w = 2 after it (N_Type 1 / 2 as Wrapgr_mod) ----
          ntype = 1
          if ((dir > 0 .and. w == 2) .or. (dir < 0 .and. w == 1)) ntype = 2
          if (tid == 0) then
             do fl = 1, nfl
                nf = nf1
                if (fl == 2) nf = nf2
                ! E(i,l), F(l,i): WORK of k_nd_rows / k_nd_cols (k_vop_wrap_rows / _cols, k_site_wrap for diagonal tables)
                N1 = V_meta(1,n,nf)
                nw(fl) = N1
                hw(fl) = 0
                cf(fl) = 0
                if (V_meta(6,n,nf) == 1 .and. V_type(n) <= 2) then
                   if (ntype == 1) then
                      sp = nint(real(nsigma_d(n,nt)))
                      eo = V_meta(3,n,nf)
                      do i = 1, N1
                         Ew(i,i,fl) = V_exp(eo + i + (dir*sp+V_type(n))*N1)
                         Fw(i,i,fl) = V_exp(eo + i + (-dir*sp+V_type(n))*N1)
                      enddo
                      hw(fl) = 2
                   endif
                elseif (.not. (ntype == 2 .and. V_meta(6,n,nf) == 1)) then
                   po = V_meta(2,n,nf)
                   mt(1) = N1; mt(2) = V_meta(3,n,nf); mt(3) = V_meta(7,n,nf); mt(4) = V_meta(8,n,nf); mt(5) = V_type(n)
                   if (dir > 0 .and. ntype == 1) then
                      mc = 4; sc = -1; mr = 5; sr = 1; cf(fl) = 1
                   elseif (dir > 0) then
                      mr = 6; sr = 1; mc = 7; sc = 1
                   elseif (ntype == 1) then
                      mr = 4; sr = -1; mc = 5; sc = 1
                   else
                      mc = 6; sc = 1; mr = 7; sr = 1; cf(fl) = 1
                   endif
                   call nd_factors(N1, mt(5), V_g(n,nf), V_E(po+1), V_phi4, nsigma_d(n,nt), mr, sr, s, zk)
                   do l = 1, N1
                      do i = 1, N1
                         Ew(i,l,fl) = nd_work(mt, mr, s, i, l, zk, V_M, V_U, V_exp)
                      enddo
                   enddo
                   call nd_factors(N1, mt(5), V_g(n,nf), V_E(po+1), V_phi4, nsigma_d(n,nt), mc, sc, s, zk)
                   do i = 1, N1
                      do l = 1, N1
                         Fw(l,i,fl) = nd_work(mt, mc, s, l, i, zk, V_M, V_U, V_exp)
                      enddo
                   enddo
                   hw(fl) = 1
                endif
             enddo
          endif
          !$omp barrier
          do l = 1, 2
             ! l = 1: the side Operator_mod applies first (columns if cf = 1, else rows)
             do idx = tid, nfl*2*m - 1, nt_
                fl = idx/(2*m) + 1
                if (hw(fl) == 0) cycle
                j = mod(idx, 2*m)
                i = mod(j, m) + 1                      ! column (rows step) / row (columns step) in the block
                a = j/m                                ! 0: Gs, 1: B (rows step) or A (columns step)
                rows = .not. ((l == 1) .eqv. (cf(fl) == 1))
                N1 = nw(fl)
                do k = 1, N1
                   p1 = vpl(k,fl,v)
                   if (rows .and. a == 0) zz(k) = Gs(p1, i, fl)
                   if (rows .and. a == 1) zz(k) = Bm(p1, i, fl)
                   if (.not. rows .and. a == 0) zz(k) = Gs(i, p1, fl)
                   if (.not. rows .and. a == 1) zz(k) = KA(i, m + p1, fl)
                enddo
                do k = 1, N1
                   if (rows) then
                      if (hw(fl) == 2) then
                         sm = Ew(k,k,fl) * zz(k)
                      else
                         sm = Ew(k,1,fl) * zz(1)
                         do q = 2, N1
                            sm = sm + Ew(k,q,fl) * zz(q)
                         enddo
                      endif
                   else
                      if (hw(fl) == 2) then
                         sm = zz(k) * Fw(k,k,fl)
                      else
                         sm = zz(1) * Fw(1,k,fl)
                         do q = 2, N1
                            sm = sm + zz(q) * Fw(q,k,fl)
                         enddo
                      endif
                   endif
                   p1 = vpl(k,fl,v)
                   if (rows .and. a == 0) Gs(p1, i, fl) = sm
                   if (rows .and. a == 1) Bm(p1, i, fl) = sm
                   if (.not. rows .and. a == 0) Gs(i, p1, fl) = sm
                   if (.not. rows .and. a == 1) KA(i, m + p1, fl) = sm
                enddo
             enddo
             !$omp barrier
          enddo
          if (w == 2) exit
          if (vact(v) /= 1) cycle
          ! ---- decision (Upgrade2's ratio), Upgrade2's X and Tri (rk_xtri) ----
          if (tid == 0) then
             accf = 0
             rt = (1.d0,0.d0)
             do fl = 1, nfl
                nf = nf1
                if (fl == 2) nf = nf2
                rr(fl) = V_meta(5,n,nf)
                D = (1.d0,0.d0)
                if (rr(fl) == 1) then
                   p1 = vpl(1,fl,v)
                   D = vex(1,fl,v) + ( - (vex(1,fl,v) - 1.d0) * Gs(p1,p1,fl) )
                elseif (rr(fl) == 2) then
                   m11 = vex(1,fl,v) + ( - (vex(1,fl,v) - 1.d0) * Gs(vpl(1,fl,v), vpl(1,fl,v), fl) )
                   m22 = vex(2,fl,v) + ( - (vex(2,fl,v) - 1.d0) * Gs(vpl(2,fl,v), vpl(2,fl,v), fl) )
                   m12 = - (vex(2,fl,v) - 1.d0) * Gs(vpl(1,fl,v), vpl(2,fl,v), fl)
                   m21 = - (vex(1,fl,v) - 1.d0) * Gs(vpl(2,fl,v), vpl(1,fl,v), fl)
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
                   if (rr(fl) == 0) cycle
                   do k = 1, rr(fl)
                      Dl(k) = vex(k,fl,v) - 1.d0
                      do q = 1, rr(fl)
                         Vp(q,k) = - Gs(vpl(k,fl,v), vpl(q,fl,v), fl)
                      enddo
                      Vp(k,k) = 1.d0 - Gs(vpl(k,fl,v), vpl(k,fl,v), fl)
                   enddo
                   Xr(:,:,fl) = (0.d0,0.d0); Tr(:,:,fl) = (0.d0,0.d0)
                   Xr(1,1,fl) = Dl(1)/(1.d0 + Vp(1,1)*Dl(1))
                   Tr(1,1,fl) = 1.d0
                   if (rr(fl) == 2) then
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
                   if (fault == 1) Xr(:,:,fl) = Xr(:,:,fl) * (1.d0 + 1.d-6)     ! negative control ALF_GPU_FAULT=upd (G6)
                enddo
             endif
          endif
          !$omp barrier
          if (accf /= 1) cycle
          ! vectors: q = 1: c = Gs(:,P) X, 2: t^T (t = Tri^T R_S), 3: aP = A(:,P) X, 4: bP^T (bP = Tri^T B(P,:))
          do idx = tid, nfl*4*m - 1, nt_
             fl = idx/(4*m) + 1
             if (rr(fl) == 0) cycle
             j = mod(idx, 4*m)
             i = mod(j, m) + 1
             q = j/m + 1
             do a = 1, rr(fl)
                if (q == 1) then
                   sm = Gs(i, vpl(1,fl,v), fl) * Xr(1,a,fl)
                   do k = 2, rr(fl)
                      sm = sm + Gs(i, vpl(k,fl,v), fl) * Xr(k,a,fl)
                   enddo
                elseif (q == 2) then
                   sm = (0.d0,0.d0)
                   do k = 1, rr(fl)
                      rb = - Gs(vpl(k,fl,v), i, fl)
                      if (i == vpl(k,fl,v)) rb = 1.d0 - Gs(vpl(k,fl,v), i, fl)
                      sm = sm + Tr(k,a,fl) * rb
                   enddo
                elseif (q == 3) then
                   sm = KA(i, m + vpl(1,fl,v), fl) * Xr(1,a,fl)
                   do k = 2, rr(fl)
                      sm = sm + KA(i, m + vpl(k,fl,v), fl) * Xr(k,a,fl)
                   enddo
                else
                   sm = Tr(1,a,fl) * Bm(vpl(1,fl,v), i, fl)
                   do k = 2, rr(fl)
                      sm = sm + Tr(k,a,fl) * Bm(vpl(k,fl,v), i, fl)
                   enddo
                endif
                pv(i,a,q,fl) = sm
             enddo
          enddo
          !$omp barrier
          ! q = 1: Gs -= c t, 2: A -= aP t, 3: B += c bP, 4: K += aP bP
          do idx = tid, nfl*4*m*m - 1, nt_
             fl = idx/(4*m*m) + 1
             if (rr(fl) == 0) cycle
             j = mod(idx, 4*m*m)
             q = j/(m*m) + 1
             i = mod(j, m) + 1
             j = mod(j, m*m)/m + 1
             mr = 1; mc = 2
             if (q == 2) then
                mr = 3; mc = 2
             elseif (q == 3) then
                mr = 1; mc = 4
             elseif (q == 4) then
                mr = 3; mc = 4
             endif
             sm = pv(i,1,mr,fl) * pv(j,1,mc,fl)
             do a = 2, rr(fl)
                sm = sm + pv(i,a,mr,fl) * pv(j,a,mc,fl)
             enddo
             if (q == 1) then
                Gs(i,j,fl) = Gs(i,j,fl) - sm
             elseif (q == 2) then
                KA(i,m+j,fl) = KA(i,m+j,fl) - sm
             elseif (q == 3) then
                Bm(i,j,fl) = Bm(i,j,fl) + sm
             else
                KA(i,j,fl) = KA(i,j,fl) + sm
             endif
          enddo
          !$omp barrier
       enddo
    enddo
    if (tid == 0) ph(1) = phs
    !$omp end parallel
    !$omp end target teams
  end subroutine k_vertices

end Module gpu_vxb_mod
#endif
