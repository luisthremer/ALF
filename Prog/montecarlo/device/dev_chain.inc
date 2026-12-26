! The kernel of Ker_tile_chain (dev_tile_kernels_mod) and what one thread of a team does in it for walker w. A routine of its own: amdflang (23.0) gives
! wrong values for private arrays of a target region, local arrays of a routine are right. Included for the properties of a tile that
! decide how large the arrays of a thread are, since small ones stay in registers: CHAIN_Q = largest vertex, CHAIN_NF = largest number of
! computed flavours.
#if CHAIN_NF == 1
#define CHAIN_LAST 1
#define CHAIN_AT(x) 1
#else
#define CHAIN_LAST nfe
#define CHAIN_AT(x) x
#endif
  Subroutine CHAIN_KERNEL(CHAIN_ARGS)
    Integer, intent(in) :: smax, nfe, nfl, nw, nop, n1, n2, step, n_sun, src(nfl), ns(nfe), np(nop,nfe), ps(nop,nfe), ms(nop,nfe), &
         &                 nt, tp(nt), nm
    Real (dp), intent(in) :: inp(N_IN,nw,nop)
    Complex (dp), intent(in) :: dm(nm,nfe), ex(nfe,nw,nop), T(smax,smax,nfe,nw)
    Real (dp), intent(inout) :: ph(2,nw), out(N_OUT,nw,nop)
    Complex (dp), intent(inout) :: DG(smax,2,nfe,nw), X(2*smax,smax,nfe,nw), Y(2*smax,smax,nfe,nw), RX(smax,smax,nfe,nw), RY(smax,smax,nfe,nw)
    Integer, intent(inout) :: px(smax,nfe,nw), r(nfe,nw)
    Integer :: w
#ifdef OMP_FLAT_TEAMS
    Integer :: th
#endif
#ifdef OMP_FLAT_TEAMS
    !$omp target teams distribute parallel do collapse(2) OMP_FLAT_TEAMS(nw) &
    !$omp& map(OMP_DEV_ALLOC: src,ns,np,ps,ms,tp,inp,dm,ex,ph,T,DG,X,Y,RX,RY,px,r,out)
    Do w = 1, nw
       Do th = 1, TEAM_ROWS
          Call CHAIN_NAME(w, CHAIN_ARGS)
       Enddo
    Enddo
#else
    !$omp target teams distribute map(OMP_DEV_ALLOC: src,ns,np,ps,ms,tp,inp,dm,ex,ph,T,DG,X,Y,RX,RY,px,r,out) OMP_TARGET_TL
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
    Complex (dp), intent(inout) :: DG(smax,2,nfe,nw), X(2*smax,smax,nfe,nw), Y(2*smax,smax,nfe,nw), RX(smax,smax,nfe,nw), RY(smax,smax,nfe,nw)
    Integer, intent(inout) :: px(smax,nfe,nw), r(nfe,nw)
    Complex (dp) :: z, c0, c1, C(CHAIN_Q,CHAIN_Q), K(CHAIN_Q,CHAIN_Q), CF(CHAIN_Q,CHAIN_Q,2), V(CHAIN_Q)
    Real (dp) :: x0, x1, fr(CHAIN_NF), fi(CHAIN_NF), rt_re, rt_im, weight, p1, p2, xf(CHAIN_NF), xm(CHAIN_NF)
    Integer :: vi, nv, vis, f, nf, m, s, o, od, i, i2, j, l, e, nr, nc, nrf(CHAIN_NF), ncf(CHAIN_NF), me, team
    Logical :: accept, ok
    me = omp_get_thread_num()
    team = omp_get_num_threads()
    nv = (n2-n1)/step+1
    p1 = ph(1,w)
    p2 = ph(2,w)
    Do f = 1, CHAIN_LAST
#define TILE_BEGIN
#include "dev_tile.inc"
       nrf(f) = nr
       ncf(f) = nc
       xm(f) = x1
       xf(f) = x1
    Enddo
    Do vis = 1, nv
       vi = n1+(vis-1)*step
       If (inp(IN_ACTIVE,w,vi) > 0.d0) then
          Do f = 1, CHAIN_LAST
             m = np(vi,f)
             z = one
             If (m > 0) then
#if CHAIN_Q == 1
                m = 1                                      ! known to the compiler
#endif
                o = ps(vi,f)
                od = ms(vi,f)*nw+(w-1)*m*m
                nr = nrf(f)
                nc = ncf(f)
#define TILE_SOLVE
#include "dev_tile.inc"
                xf(f) = x1
                If (f <= 2) then
                   Do j = 1, m
                      Do i = 1, m
                         CF(i,j,f) = C(i,j)
                      Enddo
                   Enddo
                Endif
             Endif
             Call Rule_flavour_factor(real(z,dp), aimag(z), real(ex(f,w,vi),dp), aimag(ex(f,w,vi)), fr(f), fi(f))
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
          Call Rule_ratio_total(n_sun, inp(IN_GAMA,w,vi), inp(IN_GAMA+1,w,vi), 1.d0, 0.d0, rt_re, rt_im)
          Call Rule_visit(inp(IN_S0,w,vi), inp(IN_T0,w,vi), inp(IN_DRAW,w,vi), rt_re, rt_im, p1, p2, weight, accept, ok)
          !$omp master
          out(OUT_RATIO,w,vi) = rt_re
          out(OUT_RATIO+1,w,vi) = rt_im
          out(OUT_WEIGHT,w,vi) = weight
          out(OUT_PHASE,w,vi) = p1
          out(OUT_PHASE+1,w,vi) = p2
          out(OUT_ACCEPT,w,vi) = merge(1.d0, 0.d0, accept)
          out(OUT_LOST,w,vi) = 0.d0
          If (.not. ok) out(OUT_LOST,w,vi) = 1.d0
          !$omp end master
          If (accept) then
             Do f = 1, CHAIN_LAST
                m = np(vi,f)
                If (m > 0) then
#if CHAIN_Q == 1
                m = 1                                      ! known to the compiler
#endif
                   s = ns(f)
                   nr = nrf(f)
                   nc = ncf(f)
                   If (xf(f) < xm(f)) xm(f) = xf(f)
                   o = ps(vi,f)
                   od = ms(vi,f)*nw+(w-1)*m*m
                   If (f <= 2) then
                      Do j = 1, m
                         Do i = 1, m
                            C(i,j) = CF(i,j,f)
                         Enddo
                      Enddo
                   else
#define TILE_SOLVE
#include "dev_tile.inc"
                   Endif
#define TILE_APPLY
#include "dev_tile.inc"
                   nrf(f) = nr
                   ncf(f) = nc
                Endif
             Enddo
          Endif
       else
          !$omp master
          Do i = 1, N_OUT
             out(i,w,vi) = 0.d0
          Enddo
          !$omp end master
       Endif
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
#undef CHAIN_NAME
#undef CHAIN_KERNEL
#undef CHAIN_Q
#undef CHAIN_NF
#undef CHAIN_LAST
#undef CHAIN_AT
