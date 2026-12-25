!  Copyright (C) 2026 The ALF project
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
!> @author
!> ALF-project
!> @brief
!> Kernels of the block update: the tile of a panel of visits, the chain of decisions on it, the pending low-rank update.
!> @details
!> G = G0 - U W with the pending U(n,cap), W(cap,n) of every walker; off(f,w) columns are in use. The algebra of the tile is in
!> dev_tile.inc, the rules of a decision in vertex_rules_mod. No state here: every array comes from the caller.
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module dev_tile_kernels_mod
  Use vertex_rules_mod, only: Rule_flavour_factor, Rule_ratio_product, Rule_ratio_total, Rule_visit
  Implicit none
  Private
  Public :: Ker_tile_delta, Ker_tile_chain, Ker_tile_gather, Ker_tile_pending, Ker_tile_cols, Ker_tile_put, Ker_tile_zero, Ker_tile_clear
  Public :: Ker_tile_fields, Ker_wrap_factors, Ker_wrap_diagonal, Tile_ratio_host, Tile_begin_host, Tile_accept_host, Tile_finish_host
  Integer, parameter :: dp = kind(0.d0)
  Integer, parameter, public :: Q_SMALL = 8            !< largest vertex of the chain on the device
  !> rows of the table of proposals: change of Phi, Gama new and old, S0, T0, the number of the decision, 1 if active, new Phi
  Integer, parameter, public :: IN_DPHI = 1, IN_GAMA = 3, IN_S0 = 5, IN_T0 = 6, IN_DRAW = 7, IN_ACTIVE = 8, IN_PHI = 9, N_IN = 10
  !> rows of the table of decisions: ratio, weight, phase behind the visit, 1 if accepted, 1 if the phase is lost
  Integer, parameter, public :: OUT_RATIO = 1, OUT_WEIGHT = 3, OUT_PHASE = 4, OUT_ACCEPT = 6, OUT_LOST = 7, N_OUT = 7
  Complex (dp), parameter :: one = (1.d0,0.d0), zero = (0.d0,0.d0)

Contains

  !> D = U (e^x - 1) U^H and e^(dphi g alpha) of the vertices n1..n2 of flavour f for every walker, x = dphi g E.
  Subroutine Ker_tile_delta(nop, nw, nfe, f, n1, n2, np, us, es, ms, g, al, inp, nu, umat, ne, eval, nm, dm, ex)
    Integer, intent(in) :: nop, nw, nfe, f, n1, n2, np(nop), us(nop), es(nop), ms(nop), nu, ne, nm
    Complex (dp), intent(in) :: g(nop), al(nop), umat(nu)
    Real (dp), intent(in) :: inp(N_IN,nw,nop), eval(ne)
    Complex (dp), intent(inout) :: dm(nm), ex(nfe,nw,nop)
    Integer :: w, k, a, b, c, q, o
    Complex (dp) :: s, x
    !$omp target teams distribute parallel do collapse(2) private(a,b,c,q,o,s,x) map(OMP_DEV_ALLOC: np,us,es,ms,g,al,inp,umat,eval,dm,ex) &
    !$omp& OMP_TARGET_TL
    Do k = n1, n2
       Do w = 1, nw
          q = np(k)
          o = ms(k)*nw+(w-1)*q*q
          x = cmplx(inp(IN_DPHI,w,k),inp(IN_DPHI+1,w,k),dp)*g(k)
          ex(f,w,k) = exp(x*al(k))
          Do b = 1, q
             Do a = 1, q
                s = zero
                Do c = 1, q
                   s = s+umat(us(k)+a+(c-1)*q)*(exp(x*eval(es(k)+c))-one)*conjg(umat(us(k)+b+(c-1)*q))
                Enddo
                dm(o+a+(b-1)*q) = s
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_tile_delta


  !> The visits of the vertices n1, n1+step, ..., n2 on the tile: ratio, decision, phase and update for every walker, then M.
  !> src(nf): the computed flavour that gives the ratio of flavour nf, negative: its complex conjugate.
  Subroutine Ker_tile_chain(smax, q, nfe, nfl, nw, nop, n1, n2, step, n_sun, src, ns, np, ps, ms, nt, tp, inp, nm, dm, ex, ph, T, T0, DT, X, Y, &
       & kb, km, px, r, TA, TB, M_, out)
    Integer, intent(in) :: smax, q, nfe, nfl, nw, nop, n1, n2, step, n_sun, src(nfl), ns(nfe), np(nop,nfe), ps(nop,nfe), ms(nop,nfe), &
         &                 nt, tp(nt), nm
    Real (dp), intent(in) :: inp(N_IN,nw,nop)
    Complex (dp), intent(in) :: dm(nm,nfe), ex(nfe,nw,nop)
    Real (dp), intent(inout) :: ph(2,nw), out(N_OUT,nw,nop)
    Complex (dp), intent(inout) :: T(smax,smax,nfe,nw), T0(smax,smax,nfe,nw), DT(smax,smax,nfe,nw), X(smax,q,nfe,nw), Y(smax,q,nfe,nw), &
         &                         TA(smax,smax,nfe,nw), TB(smax,smax,nfe,nw), M_(smax,smax,nfe,nw)
    Integer, intent(inout) :: kb(smax,nfe,nw), km(smax,nfe,nw), px(smax,nfe,nw), r(nfe,nw)
    Complex (dp) :: z, c0, c1, C(Q_SMALL,Q_SMALL), K(Q_SMALL,Q_SMALL), CF(Q_SMALL,Q_SMALL,2)
    Real (dp) :: x0, fr(8), fi(8), rt_re, rt_im, weight
    Integer :: w, v, nv, vis, f, nf, m, s, o, od, i, j, l, e, n_
    Logical :: accept, ok
    nv = (n2-n1)/step+1
#define TILE_DEVICE
#define TILE_DM(x) dm(x,f)
    !$omp target teams distribute private(z,c0,c1,C,K,CF,x0,fr,fi,rt_re,rt_im,weight,v,vis,f,nf,m,s,o,od,i,j,l,e,n_,accept,ok) &
    !$omp& map(OMP_DEV_ALLOC: src,ns,np,ps,ms,tp,inp,dm,ex,ph,T,T0,DT,X,Y,kb,km,px,r,TA,TB,M_,out) OMP_TARGET_TL
    Do w = 1, nw
       r(nfe,w) = 0
       Do f = 1, nfe
          s = ns(f)
#define TILE_BEGIN
#include "dev_tile.inc"
       Enddo
       Do vis = 1, nv
          v = n1+(vis-1)*step
          If (inp(IN_ACTIVE,w,v) > 0.d0) then
             Do f = 1, nfe
                m = np(v,f)
                z = one
                If (m > 0) then
                   o = ps(v,f)
                   od = ms(v,f)*nw+(w-1)*m*m
#define TILE_SOLVE
#include "dev_tile.inc"
                   If (f <= 2) then
                      Do j = 1, m
                         Do i = 1, m
                            CF(i,j,f) = C(i,j)
                         Enddo
                      Enddo
                   Endif
                Endif
                Call Rule_flavour_factor(real(z,dp), aimag(z), real(ex(f,w,v),dp), aimag(ex(f,w,v)), fr(f), fi(f))
             Enddo
             rt_re = 1.d0
             rt_im = 0.d0
             Do nf = 1, nfl
                If (src(nf) > 0) then
                   Call Rule_ratio_product(fr(src(nf)), fi(src(nf)), rt_re, rt_im)
                else
                   Call Rule_ratio_product(fr(-src(nf)), -fi(-src(nf)), rt_re, rt_im)
                Endif
             Enddo
             Call Rule_ratio_total(n_sun, inp(IN_GAMA,w,v), inp(IN_GAMA+1,w,v), 1.d0, 0.d0, rt_re, rt_im)
             Call Rule_visit(inp(IN_S0,w,v), inp(IN_T0,w,v), inp(IN_DRAW,w,v), rt_re, rt_im, ph(1,w), ph(2,w), weight, accept, ok)
             out(OUT_RATIO,w,v) = rt_re
             out(OUT_RATIO+1,w,v) = rt_im
             out(OUT_WEIGHT,w,v) = weight
             out(OUT_PHASE,w,v) = ph(1,w)
             out(OUT_PHASE+1,w,v) = ph(2,w)
             out(OUT_ACCEPT,w,v) = 0.d0
             out(OUT_LOST,w,v) = 0.d0
             If (.not. ok) out(OUT_LOST,w,v) = 1.d0
             If (accept) then
                out(OUT_ACCEPT,w,v) = 1.d0
                Do f = 1, nfe
                   m = np(v,f)
                   If (m > 0) then
                      s = ns(f)
                      o = ps(v,f)
                      od = ms(v,f)*nw+(w-1)*m*m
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
                   Endif
                Enddo
             Endif
          else
             Do i = 1, N_OUT
                out(i,w,v) = 0.d0
             Enddo
          Endif
       Enddo
       Do f = 1, nfe
#define TILE_FINISH
#include "dev_tile.inc"
       Enddo
    Enddo
#undef TILE_DEVICE
#undef TILE_DM
#define TILE_DM(x) dm(x)
  End Subroutine Ker_tile_chain

  ! ---- the same algebra on the host, for one walker w -----------------------------------------------------------------------

  !> det K of flavour f for the change D; C is kept for the acceptance.
  Subroutine Tile_ratio_host(smax, nfe, w, f, m, tp, dm, T, det, C)
    Integer, intent(in) :: smax, nfe, w, f, m, tp(m)
    Complex (dp), intent(in) :: dm(m*m), T(smax,smax,nfe,*)
    Complex (dp), intent(out) :: det, C(m,m)
    Complex (dp) :: z, c0, K(m,m)
    Real (dp) :: x0
    Integer :: i, j, l, e, o, od
    o = 0
    od = 0
#define TILE_SOLVE
#include "dev_tile.inc"
    det = z
  End Subroutine Tile_ratio_host

  !> The tile of flavour f is new: s sites.
  Subroutine Tile_begin_host(smax, nfe, w, f, s, T, T0, DT, km, r)
    Integer, intent(in) :: smax, nfe, w, f, s
    Complex (dp), intent(in) :: T(smax,smax,nfe,*)
    Complex (dp), intent(inout) :: T0(smax,smax,nfe,*), DT(smax,smax,nfe,*)
    Integer, intent(inout) :: km(smax,nfe,*), r(nfe,*)
    Integer :: i, j
#define TILE_BEGIN
#include "dev_tile.inc"
  End Subroutine Tile_begin_host

  Subroutine Tile_accept_host(smax, q, nfe, w, f, s, m, tp, dm, C, T, DT, X, Y, km, px, r)
    Integer, intent(in) :: smax, q, nfe, w, f, s, m, tp(m)
    Complex (dp), intent(in) :: dm(m*m), C(m,m)
    Complex (dp), intent(inout) :: T(smax,smax,nfe,*), DT(smax,smax,nfe,*), X(smax,q,nfe,*), Y(smax,q,nfe,*)
    Integer, intent(inout) :: km(smax,nfe,*), px(smax,nfe,*), r(nfe,*)
    Complex (dp) :: c0, c1, K(m,m)
    Integer :: i, j, l, e, o, od
    o = 0
    od = 0
#define TILE_APPLY
#include "dev_tile.inc"
  End Subroutine Tile_accept_host

  Subroutine Tile_finish_host(smax, nfe, w, f, T0, DT, kb, px, r, TA, TB, M_)
    Integer, intent(in) :: smax, nfe, w, f, px(smax,nfe,*), r(nfe,*)
    Complex (dp), intent(in) :: T0(smax,smax,nfe,*), DT(smax,smax,nfe,*)
    Complex (dp), intent(inout) :: TA(smax,smax,nfe,*), TB(smax,smax,nfe,*), M_(smax,smax,nfe,*)
    Integer, intent(inout) :: kb(smax,nfe,*)
    Complex (dp) :: c0, c1
    Real (dp) :: x0
    Integer :: i, j, l, e, n_
#define TILE_FINISH
#include "dev_tile.inc"
  End Subroutine Tile_finish_host

  ! ---- the tile and the pending update ---------------------------------------------------------------------------------------

  !> T = G0(S,S) of one flavour, S = st(1:s).
  Subroutine Ker_tile_gather(n, sg, nw, G, smax, nfe, f, s, st, T)
    Integer, intent(in) :: n, sg, nw, smax, nfe, f, s, st(smax)
    Complex (dp), intent(in) :: G(n,n,1+(nw-1)*sg)
    Complex (dp), intent(inout) :: T(smax,smax,nfe,nw)
    Integer :: w, i, j
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: G,T,st) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, s
          Do i = 1, s
             T(i,j,f,w) = G(st(i),st(j),1+(w-1)*sg)
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_tile_gather

  !> Us = U(S,1:o), Ws = W(1:o,S) for the sites st of the panel (own = .false.) or the sites of the columns of each walker
  !> (own = .true.: st(px(k,f,w)), k <= r; the rest is zero).
  Subroutine Ker_tile_pending(n, cap, nw, o, U, W_, smax, nfe, f, s, st, own, px, r, Us, Ws)
    Integer, intent(in) :: n, cap, nw, o, smax, nfe, f, s, st(smax), px(smax,nfe,nw), r(nfe,nw)
    Logical, intent(in) :: own
    Complex (dp), intent(in) :: U(n,cap,nw), W_(cap,n,nw)
    Complex (dp), intent(inout) :: Us(smax,cap,nw), Ws(cap,smax,nw)
    Integer :: w, i, j, p
    !$omp target teams distribute parallel do collapse(3) private(p) map(OMP_DEV_ALLOC: U,W_,st,px,r,Us,Ws) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, s
          Do j = 1, o
             p = 0
             If (.not. own) then
                p = st(i)
             else if (i <= r(f,w)) then
                p = st(px(i,f,w))
             Endif
             If (p > 0) then
                Us(i,j,w) = U(p,j,w)
                Ws(j,i,w) = W_(j,p,w)
             else
                Us(i,j,w) = zero
                Ws(j,i,w) = zero
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_tile_pending

  !> XC = G0(:,R), YR = (1-G0)(R,:) for the sites R of the columns of each walker, zero beyond them.
  Subroutine Ker_tile_cols(n, sg, nw, G, smax, nfe, f, rmax, st, px, r, XC, YR)
    Integer, intent(in) :: n, sg, nw, smax, nfe, f, rmax, st(smax), px(smax,nfe,nw), r(nfe,nw)
    Complex (dp), intent(in) :: G(n,n,1+(nw-1)*sg)
    Complex (dp), intent(inout) :: XC(n,smax,nw), YR(smax,n,nw)
    Integer :: w, i, j, p
    !$omp target teams distribute parallel do collapse(3) private(p) map(OMP_DEV_ALLOC: G,st,px,r,XC) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, rmax
          Do i = 1, n
             If (j <= r(f,w)) then
                XC(i,j,w) = G(i,st(px(j,f,w)),1+(w-1)*sg)
             else
                XC(i,j,w) = zero
             Endif
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(3) private(p) map(OMP_DEV_ALLOC: G,st,px,r,YR) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, n
          Do j = 1, rmax
             If (j <= r(f,w)) then
                p = st(px(j,f,w))
                YR(j,i,w) = -G(p,i,1+(w-1)*sg)
                If (p == i) YR(j,i,w) = YR(j,i,w)+one
             else
                YR(j,i,w) = zero
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_tile_cols

  !> The columns XM and rows YR of every walker behind its off(f,w) pending ones; zeros up to column c2.
  Subroutine Ker_tile_put(n, cap, nw, smax, nfe, f, c1, c2, r, off, XM, YR, U, W_)
    Integer, intent(in) :: n, cap, nw, smax, nfe, f, c1, c2, r(nfe,nw), off(nfe,nw)
    Complex (dp), intent(in) :: XM(n,smax,nw), YR(smax,n,nw)
    Complex (dp), intent(inout) :: U(n,cap,nw), W_(cap,n,nw)
    Integer :: w, i, j, k
    !$omp target teams distribute parallel do collapse(3) private(k) map(OMP_DEV_ALLOC: r,off,XM,U) OMP_TARGET_TL
    Do w = 1, nw
       Do j = c1, c2
          Do i = 1, n
             k = j-off(f,w)
             If (k >= 1 .and. k <= r(f,w)) then
                U(i,j,w) = XM(i,k,w)
             else if (k >= 1) then
                U(i,j,w) = zero
             Endif
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(3) private(k) map(OMP_DEV_ALLOC: r,off,YR,W_) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, n
          Do j = c1, c2
             k = j-off(f,w)
             If (k >= 1 .and. k <= r(f,w)) then
                W_(j,i,w) = YR(k,i,w)
             else if (k >= 1) then
                W_(j,i,w) = zero
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_tile_put

  !> Zero pending columns behind off(f,w) up to column c2.
  Subroutine Ker_tile_clear(n, cap, nw, nfe, f, c2, off, U, W_)
    Integer, intent(in) :: n, cap, nw, nfe, f, c2, off(nfe,nw)
    Complex (dp), intent(inout) :: U(n,cap,nw), W_(cap,n,nw)
    Integer :: w, i, j
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: off,U,W_) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, c2
          Do i = 1, n
             If (j > off(f,w)) then
                U(i,j,w) = zero
                W_(j,i,w) = zero
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_tile_clear

  !> M beyond the r(f,w) columns of a walker is zero, so that all walkers share one product.
  Subroutine Ker_tile_zero(smax, nfe, nw, f, rmax, r, M_)
    Integer, intent(in) :: smax, nfe, nw, f, rmax, r(nfe,nw)
    Complex (dp), intent(inout) :: M_(smax,smax,nfe,nw)
    Integer :: w, i, j
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: r,M_) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, rmax
          Do i = 1, rmax
             If (i > r(f,w) .or. j > r(f,w)) M_(i,j,f,w) = zero
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_tile_zero

  !> The fields of the slice take the accepted proposals.
  Subroutine Ker_tile_fields(nop, nw, n1, n2, inp, out, phi)
    Integer, intent(in) :: nop, nw, n1, n2
    Real (dp), intent(in) :: inp(N_IN,nw,nop), out(N_OUT,nw,nop)
    Complex (dp), intent(inout) :: phi(nop,nw)
    Integer :: w, k
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: inp,out,phi) OMP_TARGET_TL
    Do k = n1, n2
       Do w = 1, nw
          If (out(OUT_ACCEPT,w,k) > 0.d0) phi(k,w) = cmplx(inp(IN_PHI,w,k),inp(IN_PHI+1,w,k),dp)
       Enddo
    Enddo
  End Subroutine Ker_tile_fields

  !> d(i,w) = the factor e^(phi g E) of site i from diagonal vertices n1..n2 that share no site; 1 elsewhere.
  Subroutine Ker_wrap_factors(n, nw, nop, n1, n2, np, ps, es, g, ns, sites, ne, eval, phi, d)
    Integer, intent(in) :: n, nw, nop, n1, n2, np(nop), ps(nop), es(nop), ns, sites(ns), ne
    Complex (dp), intent(in) :: g(nop), phi(nop,nw)
    Real (dp), intent(in) :: eval(ne)
    Complex (dp), intent(inout) :: d(n,nw)
    Integer :: w, i, k, a
    !$omp target teams distribute parallel do collapse(2) map(OMP_DEV_ALLOC: d) OMP_TARGET_TL
    Do w = 1, nw
       Do i = 1, n
          d(i,w) = one
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(2) private(a) map(OMP_DEV_ALLOC: np,ps,es,g,sites,eval,phi,d) OMP_TARGET_TL
    Do w = 1, nw
       Do k = n1, n2
          Do a = 1, np(k)
             d(sites(ps(k)+a),w) = exp(phi(k,w)*g(k)*eval(es(k)+a))
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_wrap_factors

  !> up: G <- d G d^-1, else G <- d^-1 G d.
  Subroutine Ker_wrap_diagonal(n, sg, nw, up, d, G)
    Integer, intent(in) :: n, sg, nw
    Logical, intent(in) :: up
    Complex (dp), intent(in) :: d(n,nw)
    Complex (dp), intent(inout) :: G(n,n,1+(nw-1)*sg)
    Integer :: w, i, j
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: d,G) OMP_TARGET_TL
    Do w = 1, nw
       Do j = 1, n
          Do i = 1, n
             If (up) then
                G(i,j,1+(w-1)*sg) = G(i,j,1+(w-1)*sg)*(d(i,w)/d(j,w))
             else
                G(i,j,1+(w-1)*sg) = G(i,j,1+(w-1)*sg)*(d(j,w)/d(i,w))
             Endif
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_wrap_diagonal

End Module dev_tile_kernels_mod
#endif
