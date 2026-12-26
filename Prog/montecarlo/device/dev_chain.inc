! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
! The kernel of Ker_tile_chain (dev_tile_kernels_mod) and what one thread of a team does in it for walker w. A routine of its own: amdflang (23.0) gives
! wrong values for private arrays of a target region, local arrays of a routine are right. Included for the properties of a tile that
! decide how large the arrays of a thread are, since small ones stay in registers: CHAIN_Q = largest vertex, CHAIN_NF = largest number of
! computed flavours.
! A rejected proposal changes nothing, so the threads judge all open visits at the same time, each its own, with the tile and the phase as
! they are; the first accepted one is applied and the visits behind it are judged again. The decisions are those of one visit after the
! other, with as many dependent steps as accepted moves instead of visits.
#if CHAIN_NF == 1
#define CHAIN_LAST 1
#define CHAIN_AT(x) 1
#else
#define CHAIN_LAST nfe
#define CHAIN_AT(x) x
#endif
#undef TILE_SITE
#if CHAIN_Q == 1
#define TILE_SITE(j) e
#undef TILE_DM
#define TILE_DM(x) d0
#else
#define TILE_SITE(j) tp(o+(j))
#endif
  Subroutine CHAIN_KERNEL(CHAIN_ARGS)
    Integer, intent(in) :: smax, nfe, nfl, nw, nop, n1, n2, step, n_sun, src(nfl), ns(nfe), np(nop,nfe), ps(nop,nfe), ms(nop,nfe), &
         &                 nt, tp(nt), nm
    Real (dp), intent(in) :: inp(N_IN,nw,nop)
    Complex (dp), intent(in) :: dm(nm,nfe), ex(nfe,nw,nop), T(smax,smax,nfe,nw)
    Real (dp), intent(inout) :: ph(2,nw), out(N_OUT,nw,nop)
    Real (dp), intent(inout) :: mv(N_MV,nfe,nw,nop)
    Complex (dp), intent(inout) :: DG(smax,2,nfe,nw), X(2*smax,smax,nfe,nw), Y(2*smax,smax,nfe,nw), RX(smax,smax,nfe,nw), RY(smax,smax,nfe,nw)
    Integer, intent(inout) :: px(smax,nfe,nw), r(nfe,nw), first(nop+1,nw)
    Integer :: w
#ifdef OMP_FLAT_TEAMS
    Integer :: th
#endif
#ifdef OMP_FLAT_TEAMS
    !$omp target teams distribute parallel do collapse(2) OMP_FLAT_TEAMS(nw) &
    !$omp& map(OMP_DEV_ALLOC: src,ns,np,ps,ms,tp,inp,dm,ex,ph,T,DG,X,Y,RX,RY,px,r,out,mv,first)
    Do w = 1, nw
       Do th = 1, TEAM_ROWS
          Call CHAIN_NAME(w, CHAIN_ARGS)
       Enddo
    Enddo
#else
    !$omp target teams distribute map(OMP_DEV_ALLOC: src,ns,np,ps,ms,tp,inp,dm,ex,ph,T,DG,X,Y,RX,RY,px,r,out,mv,first) OMP_TARGET_TL
    Do w = 1, nw
       !$omp parallel
       Call CHAIN_NAME(w, CHAIN_ARGS)
       !$omp end parallel
    Enddo
#endif
  End Subroutine CHAIN_KERNEL

  Subroutine CHAIN_NAME(w, CHAIN_ARGS)
    Use omp_lib, only: omp_get_num_threads, omp_get_thread_num
    !$omp declare target
    Integer, intent(in) :: w
    Integer, intent(in) :: smax, nfe, nfl, nw, nop, n1, n2, step, n_sun, src(nfl), ns(nfe), np(nop,nfe), ps(nop,nfe), ms(nop,nfe), &
         &                 nt, tp(nt), nm
    Real (dp), intent(in) :: inp(N_IN,nw,nop)
    Complex (dp), intent(in) :: dm(nm,nfe), ex(nfe,nw,nop), T(smax,smax,nfe,nw)
    Real (dp), intent(inout) :: ph(2,nw), out(N_OUT,nw,nop)
    Real (dp), intent(inout) :: mv(N_MV,nfe,nw,nop)
    Complex (dp), intent(inout) :: DG(smax,2,nfe,nw), X(2*smax,smax,nfe,nw), Y(2*smax,smax,nfe,nw), RX(smax,smax,nfe,nw), RY(smax,smax,nfe,nw)
    Integer, intent(inout) :: px(smax,nfe,nw), r(nfe,nw), first(nop+1,nw)
    Complex (dp) :: z, c0, c1, C(CHAIN_Q,CHAIN_Q), K(CHAIN_Q,CHAIN_Q), V(CHAIN_Q)
    Real (dp) :: x0, x1, fr(CHAIN_NF), fi(CHAIN_NF), rt_re, rt_im, weight, p1, p2, q1, q2, xm(CHAIN_NF)
    Real (dp) :: er(CHAIN_NF), ei(CHAIN_NF), g_new, g_old, s0, t0, u
    Complex (dp) :: d0, dv(CHAIN_NF)
    Integer :: mo(CHAIN_NF), ov(CHAIN_NF), odv(CHAIN_NF), ev(CHAIN_NF), have
    Logical :: active
    Integer :: vi, nv, vis, lo, turn, f, nf, m, s, o, od, i, i2, j, l, e, nr, nc, nrf(CHAIN_NF), ncf(CHAIN_NF), me, team
    Logical :: accept, ok
    me = omp_get_thread_num()
    team = omp_get_num_threads()
    nv = (n2-n1)/step+1
    p1 = ph(1,w)
    p2 = ph(2,w)
    Do i = TILE_FROM(1), nv+1, TILE_STEP
       first(i,w) = nv+1
    Enddo
    Do f = 1, CHAIN_LAST
#define TILE_BEGIN
#include "dev_tile.inc"
       nrf(f) = nr
       ncf(f) = nc
       xm(f) = x1
    Enddo
    lo = 1
    turn = 1
    have = 0
    Do while (lo <= nv)
       ! ---- the open visits: ratio and decision
       Do vis = TILE_FROM(1), nv, TILE_STEP
          If (vis < lo) cycle
          vi = n1+(vis-1)*step
          If (vis /= have) then                            ! usually once: a thread for every visit
             have = vis
             active = inp(IN_ACTIVE,w,vi) > 0.d0
             g_new = inp(IN_GAMA,w,vi)
             g_old = inp(IN_GAMA+1,w,vi)
             s0 = inp(IN_S0,w,vi)
             t0 = inp(IN_T0,w,vi)
             u = inp(IN_DRAW,w,vi)
             Do f = 1, CHAIN_LAST
                er(f) = real(ex(f,w,vi),dp)
                ei(f) = aimag(ex(f,w,vi))
                mo(f) = np(vi,f)
                ov(f) = ps(vi,f)
                odv(f) = ms(vi,f)*nw+(w-1)*mo(f)*mo(f)
#if CHAIN_Q == 1
                If (mo(f) > 0) then
                   ev(f) = tp(ov(f)+1)
                   dv(f) = dm(odv(f)+1,f)
                Endif
#endif
             Enddo
          Endif
          If (active) then
             Do f = 1, CHAIN_LAST
                m = mo(f)
                z = one
                If (m > 0) then
                   o = ov(f)
                   od = odv(f)
                   nr = nrf(f)
                   nc = ncf(f)
#if CHAIN_Q == 1
                   m = 1                                   ! known to the compiler
                   e = ev(f)
                   d0 = dv(f)
#endif
#define TILE_SOLVE
#include "dev_tile.inc"
#if CHAIN_Q == 1
                   mv(MV_C,f,w,vi) = real(C(1,1),dp)
                   mv(MV_C+1,f,w,vi) = aimag(C(1,1))
                   mv(MV_PIVOT,f,w,vi) = x1
                   mv(MV_SITE,f,w,vi) = real(e,dp)
                else
                   mv(MV_SITE,f,w,vi) = 0.d0
#endif
                Endif
                Call Rule_flavour_factor(real(z,dp), aimag(z), er(f), ei(f), fr(f), fi(f))
             Enddo
             rt_re = 1.d0
             rt_im = 0.d0
             Do nf = 1, nfl
                If (src(nf) > 0) then
                   Call Rule_ratio_product(fr(CHAIN_AT(src(nf))), fi(CHAIN_AT(src(nf))), rt_re, rt_im)
                else
                   Call Rule_ratio_product(fr(CHAIN_AT(-src(nf))), -fi(CHAIN_AT(-src(nf))), rt_re, rt_im)
                Endif
             Enddo
             Call Rule_ratio_total(n_sun, g_new, g_old, 1.d0, 0.d0, rt_re, rt_im)
             q1 = p1
             q2 = p2
             Call Rule_visit(s0, t0, u, rt_re, rt_im, q1, q2, weight, accept, ok)
             out(OUT_RATIO,w,vi) = rt_re
             out(OUT_RATIO+1,w,vi) = rt_im
             out(OUT_WEIGHT,w,vi) = weight
             out(OUT_PHASE,w,vi) = q1
             out(OUT_PHASE+1,w,vi) = q2
             out(OUT_ACCEPT,w,vi) = merge(1.d0, 0.d0, accept)
             If (accept) then
                !$omp atomic update
                first(turn,w) = min(first(turn,w), vis)
             Endif
          else
             Do i = 1, N_OUT
                out(i,w,vi) = 0.d0
             Enddo
          Endif
       Enddo
#ifdef TILE_DEVICE
       OMP_FLUSH
       !$omp barrier
#endif
       ! ---- the first accepted one
       vis = first(turn,w)
       If (vis > nv) exit
       vi = n1+(vis-1)*step
       p1 = out(OUT_PHASE,w,vi)
       p2 = out(OUT_PHASE+1,w,vi)
       Do f = 1, CHAIN_LAST
          s = ns(f)
          nr = nrf(f)
          nc = ncf(f)
#if CHAIN_Q == 1
          e = nint(mv(MV_SITE,f,w,vi))
          If (e > 0) then
             m = 1                                         ! known to the compiler
             C(1,1) = cmplx(mv(MV_C,f,w,vi), mv(MV_C+1,f,w,vi), dp)
             x1 = mv(MV_PIVOT,f,w,vi)
#else
          m = np(vi,f)
          If (m > 0) then
             o = ps(vi,f)
             od = ms(vi,f)*nw+(w-1)*m*m
#define TILE_SOLVE
#include "dev_tile.inc"
#endif
             If (x1 < xm(f)) xm(f) = x1
#define TILE_APPLY
#include "dev_tile.inc"
             nrf(f) = nr
             ncf(f) = nc
          Endif
       Enddo
       lo = vis+1
       turn = turn+1
    Enddo
    !$omp master
    Do f = 1, CHAIN_LAST
       r(f,w) = nrf(f)
       If (xm(f) < SMALL_PIVOT) r(f,w) = -nrf(f)
    Enddo
    ph(1,w) = p1
    ph(2,w) = p2
    !$omp end master
  End Subroutine CHAIN_NAME
#undef TILE_DM
#define TILE_DM(x) dm(x,f)
#undef CHAIN_NAME
#undef CHAIN_KERNEL
#undef CHAIN_Q
#undef CHAIN_NF
#undef CHAIN_LAST
#undef CHAIN_AT
