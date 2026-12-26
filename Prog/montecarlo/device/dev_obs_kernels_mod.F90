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

!--------------------------------------------------------------------
!> @author
!> ALF-project
!> @brief
!> Kernels of the observables on the device: the predefined correlations, scalar and local formulas and the flavour
!> reconstruction, for all walkers of a group in one launch.
!> @details
!> The formulas are those of the Predefined_Obs helpers; Predefined_Obs_device records which of them a model calls. Every
!> kernel is an OpenMP target region on explicit-shape arguments that the caller has mapped; the module has no state.
!> Z(k,w) is the weight ZP ZS of step k for walker w. With one row of the index table per (unit cell, orbital) and jc(I,d) the
!> cell J with imj(I,J) = d, one team sums over I for one element (d, no, no2) of the correlation.
!> The four correlations of site pairs (Green, spin SU(N), density, spin of two flavours) are formed together: Ker_obs_pairs reads
!> every G(i,j), G(j,i) once, in the order of the memory, and derives a flavour that is not computed on the way.
#ifdef ALF_GPU
#include "omp_capabilities.inc"
Module dev_obs_kernels_mod
  Implicit none
  Private
  Public :: Ker_obs_scalars, Ker_obs_targets, Ker_obs_eq, Ker_obs_tau, Ker_obs_field_sum, Ker_obs_field_corr
  Integer, parameter, public :: OBS_PARTS = 64         !< partial sums of a sum over terms or cells
  Public :: Ker_obs_recon, Ker_obs_recon_tau, Ker_obs_diagonal, Ker_obs_pairs, Ker_obs_collect

  Integer, parameter :: dp = kind(0.d0)
  !> correlation kinds (the first four as in Predefined_Obs_device)
  Integer, parameter, public :: KO_GREEN = 1, KO_SPINSUN = 2, KO_DEN = 3, KO_SPINMZ = 4, KO_DIMER = 5, KO_COTUN = 6
  !> a flavour that is not computed: how it follows from the computed one (rm of the kernels); + 1: with the complex conjugate
  Integer, parameter, public :: KR_NONE = 0, KR_COPY = 1, KR_PH = 3
  Integer, parameter, public :: KO_CELLS = 32      !< cells of the earlier site that one thread of Ker_obs_pairs takes

Contains

  !> The matrix element y of a term: 1 - G(j,i) (0), G(i,j) (1), 1 (-1).
  Complex (dp) Function elem(i, j, f, y, nd, nfl, G, rf, rm, sg)
    !$omp declare target
    Integer, intent(in) :: i, j, f, y, nd, nfl, rf(nfl), rm(nfl)
    Complex (dp), intent(in) :: G(nd,nd,nfl)
    Real (dp), intent(in) :: sg(nd)
    If (y == 0) then
       elem = -value(j, i, f, nd, nfl, G, rf, rm, sg)
       If (i == j) elem = elem+(1.d0,0.d0)
    elseif (y == 1) then
       elem = value(i, j, f, nd, nfl, G, rf, rm, sg)
    else
       elem = (1.d0,0.d0)
    Endif
  End Function elem

  !> G(i,j,f), for a flavour that is not computed from flavour rf(f): copy: op(G(i,j)), ph: delta_ij - sg_i sg_j op(G(j,i))
  Complex (dp) Function value(i, j, f, nd, nfl, G, rf, rm, sg)
    !$omp declare target
    Integer, intent(in) :: i, j, f, nd, nfl, rf(nfl), rm(nfl)
    Complex (dp), intent(in) :: G(nd,nd,nfl)
    Real (dp), intent(in) :: sg(nd)
    If (rm(f) == KR_NONE) then
       value = G(i,j,f)
    elseif (rm(f) < KR_PH) then
       value = G(i,j,rf(f))
       If (rm(f) > KR_COPY) value = conjg(value)
    else
       value = -sg(i)*sg(j)*G(j,i,rf(f))
       If (rm(f) > KR_PH) value = conjg(value)
       If (i == j) value = value+(1.d0,0.d0)
    Endif
  End Function value

  !> S(list(l),w) = sum of the terms t0(l)..t1(l) on G of walker w. R: the partial sums. Two loops without a parallel region inside
  !> a team: one kernel of that form makes amdflang (23.0) keep slow paths in all the others.
  Subroutine Ker_obs_scalars(nl, list, t0, t1, nt, te, tc, nd, nfl, nw, G, rf, rm, sg, ls, S, nr, R)
    Integer, intent(in) :: nl, list(nl), t0(nl), t1(nl), nt, te(8,nt), nd, nfl, nw, rf(nfl), rm(nfl), ls, nr
    Complex (dp), intent(in) :: tc(nt), G(nd,nd,nfl,nw)
    Real (dp), intent(in) :: sg(nd)
    Complex (dp), intent(inout) :: S(ls,nw), R(OBS_PARTS,nr,nw)
    Integer :: l, w, t, c
    Complex (dp) :: z
    !$omp target teams distribute parallel do collapse(3) private(t,z) map(to: t0,t1) map(OMP_DEV_ALLOC: te,tc,G,rf,rm,sg,R) OMP_TARGET_TL
    Do w = 1, nw
       Do l = 1, nl
          Do c = 1, OBS_PARTS
             z = (0.d0,0.d0)
             Do t = t0(l)+c-1, t1(l), OBS_PARTS
                z = z+tc(t)*elem(te(1,t), te(2,t), te(3,t), te(4,t), nd, nfl, G(1,1,1,w), rf, rm, sg) &
                     &     *elem(te(5,t), te(6,t), te(7,t), te(8,t), nd, nfl, G(1,1,1,w), rf, rm, sg)
             Enddo
             R(c,l,w) = z
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(2) private(c,z) map(to: list) map(OMP_DEV_ALLOC: S,R) OMP_TARGET_TL
    Do w = 1, nw
       Do l = 1, nl
          z = (0.d0,0.d0)
          Do c = 1, OBS_PARTS
             z = z+R(c,l,w)
          Enddo
          S(list(l),w) = z
       Enddo
    Enddo
  End Subroutine Ker_obs_scalars

  !> V(g,w) += weight times the terms of target g; they start at tg(3,g) and end before the next target's, the last at t1.
  Subroutine Ker_obs_targets(g0, g1, t1, ng, tg, nt, te, tc, nd, nfl, nw, G, rf, rm, sg, k, ls, Z, V)
    Integer, intent(in) :: g0, g1, t1, ng, tg(3,ng), nt, te(8,nt), nd, nfl, nw, rf(nfl), rm(nfl), k, ls
    Complex (dp), intent(in) :: tc(nt), G(nd,nd,nfl,nw), Z(ls,nw)
    Real (dp), intent(in) :: sg(nd)
    Complex (dp), intent(inout) :: V(ng,nw)
    Integer :: e, w, t, last
    Complex (dp) :: s
    !$omp target teams distribute parallel do collapse(2) private(t,last,s) map(OMP_DEV_ALLOC: tg,te,tc,G,rf,rm,sg,Z,V) OMP_TARGET_TL
    Do w = 1, nw
       Do e = g0, g1
          last = t1
          If (e < g1) last = tg(3,e+1)-1
          s = (0.d0,0.d0)
          Do t = tg(3,e), last
             s = s+tc(t)*elem(te(1,t), te(2,t), te(3,t), te(4,t), nd, nfl, G(1,1,1,w), rf, rm, sg) &
                  &     *elem(te(5,t), te(6,t), te(7,t), te(8,t), nd, nfl, G(1,1,1,w), rf, rm, sg)
          Enddo
          V(e,w) = V(e,w)+s*Z(k,w)
       Enddo
    Enddo
  End Subroutine Ker_obs_targets

  !> Equal-time correlation of kind knd between i (bond i,m) and j (bond j,n).
  Subroutine eq_pair(knd, i, m, j, n, nd, nfl, nsun, G, s1, s2, s3)
    !$omp declare target
    Integer, intent(in) :: knd, i, m, j, n, nd, nfl, nsun
    Complex (dp), intent(in) :: G(nd,nd,nfl)
    Complex (dp), intent(out) :: s1, s2, s3
    Complex (dp) :: a, b, zi, zj
    Real (dp) :: ns
    Integer :: f
    ns = dble(nsun)
    s1 = (0.d0,0.d0)
    s2 = (0.d0,0.d0)
    s3 = (0.d0,0.d0)
    If (knd == KO_GREEN) then
       Do f = 1, nfl
          s1 = s1-G(j,i,f)
          If (i == j) s1 = s1+(1.d0,0.d0)
       Enddo
       s1 = s1*ns
    elseif (knd == KO_SPINSUN) then
       a = -G(j,i,1)
       If (i == j) a = a+(1.d0,0.d0)
       s1 = a*G(i,j,1)*ns
    elseif (knd == KO_DEN) then
       zi = (0.d0,0.d0)
       zj = (0.d0,0.d0)
       Do f = 1, nfl
          zi = zi+((1.d0,0.d0)-G(i,i,f))
          zj = zj+((1.d0,0.d0)-G(j,j,f))
          a = -G(j,i,f)
          If (i == j) a = a+(1.d0,0.d0)
          s1 = s1+a*G(i,j,f)
       Enddo
       s1 = (zi*ns)*(zj*ns)+s1*ns
    elseif (knd == KO_SPINMZ) then
       a = -G(j,i,1)
       b = -G(j,i,2)
       If (i == j) then
          a = a+(1.d0,0.d0)
          b = b+(1.d0,0.d0)
       Endif
       zi = G(i,i,1)-G(i,i,2)
       zj = G(j,j,1)-G(j,j,2)
       s1 = a*G(i,j,1)+b*G(i,j,2)+zi*zj
       s2 = a*G(i,j,2)+b*G(i,j,1)
       s3 = (2.d0*s2+s1)/3.d0
    else
       s1 = dimer_any(i, m, j, n, nd, nfl, nsun, G)
    Endif
  End Subroutine eq_pair

  !> Time-displaced correlation of kind knd between i (bond i,m) at the later and j (bond j,n) at the earlier time.
  Subroutine tau_pair(knd, i, m, j, n, nd, nfl, nsun, GT0, G0T, G00, GTT, s1, s2, s3)
    !$omp declare target
    Integer, intent(in) :: knd, i, m, j, n, nd, nfl, nsun
    Complex (dp), intent(in) :: GT0(nd,nd,nfl), G0T(nd,nd,nfl), G00(nd,nd,nfl), GTT(nd,nd,nfl)
    Complex (dp), intent(out) :: s1, s2, s3
    Complex (dp) :: zi, zj
    Real (dp) :: ns
    Integer :: f
    ns = dble(nsun)
    s1 = (0.d0,0.d0)
    s2 = (0.d0,0.d0)
    s3 = (0.d0,0.d0)
    If (knd == KO_GREEN) then
       Do f = 1, nfl
          s1 = s1+GT0(i,j,f)
       Enddo
       s1 = s1/dble(nfl)
    elseif (knd == KO_SPINSUN) then
       s1 = -ns*G0T(j,i,1)*GT0(i,j,1)
    elseif (knd == KO_DEN) then
       zi = (0.d0,0.d0)
       zj = (0.d0,0.d0)
       Do f = 1, nfl
          zi = zi+((1.d0,0.d0)-GTT(i,i,f))
          zj = zj+((1.d0,0.d0)-G00(j,j,f))
          s1 = s1-G0T(j,i,f)*GT0(i,j,f)
       Enddo
       s1 = (zi*ns)*(zj*ns)+s1*ns
    elseif (knd == KO_SPINMZ) then
       s1 = (GTT(i,i,1)-GTT(i,i,2))*(G00(j,j,1)-G00(j,j,2))-G0T(j,i,1)*GT0(i,j,1)-G0T(j,i,2)*GT0(i,j,2)
       s2 = -G0T(j,i,1)*GT0(i,j,2)-G0T(j,i,2)*GT0(i,j,1)
       s3 = (2.d0*s2+s1)/3.d0
    elseif (knd == KO_DIMER) then
       s1 = dimer_tau_any(i, m, j, n, nd, nfl, nsun, GT0, G0T, G00, GTT)
    else
       s1 = cotun_any(i, m, j, n, nd, nsun, GT0, G0T, G00, GTT)
    Endif
  End Subroutine tau_pair

  !> Background of a correlation at site i (bond i,m), from the Green function at its own time.
  Complex (dp) Function background(knd, i, m, nd, nfl, nsun, G)
    !$omp declare target
    Integer, intent(in) :: knd, i, m, nd, nfl, nsun
    Complex (dp), intent(in) :: G(nd,nd,nfl)
    Integer :: f
    background = (0.d0,0.d0)
    If (knd == KO_DEN) then
       Do f = 1, nfl
          background = background+((1.d0,0.d0)-G(i,i,f))*dble(nsun)
       Enddo
    elseif (knd == KO_SPINMZ) then
       background = G(i,i,1)-G(i,i,2)
    elseif (knd == KO_DIMER) then
       background = dimer0_any(i, m, nd, nfl, dble(nsun), G)
    Endif
  End Function background

  !> A(d,no,no2,o1,w) += equal-time correlation of kind knd, B(no,o1,w) its background; spins with N_FL = 2 also o2, o3.
  !> tab(I,no,1:ne): sites (ne = 1) or bonds (ne = 2).
  Subroutine Ker_obs_eq(knd, nc, no, ne, tab, jc, nsun, nd, nfl, nw, G, k, ls, Z, nb, na, o1, o2, o3, A, B)
    Integer, intent(in) :: knd, nc, no, ne, tab(nc,no,ne), jc(nc,nc), nsun, nd, nfl, nw, k, ls, nb, na, o1, o2, o3
    Complex (dp), intent(in) :: G(nd,nd,nfl,nw), Z(ls,nw)
    Complex (dp), intent(inout) :: A(nc,nb,nb,na,nw), B(nb,na,nw)
    Integer :: w, p, q, d, I, J
    Complex (dp) :: s1, s2, s3, x1, x2, x3
    !$omp target teams distribute parallel do collapse(4) private(I,J,s1,s2,s3,x1,x2,x3) map(OMP_DEV_ALLOC: tab,jc,G,Z,A) OMP_TARGET_TL
    Do w = 1, nw
       Do q = 1, no
          Do p = 1, no
             Do d = 1, nc
                s1 = (0.d0,0.d0)
                s2 = (0.d0,0.d0)
                s3 = (0.d0,0.d0)
                Do I = 1, nc
                   J = jc(I,d)
                   Call eq_pair(knd, tab(I,p,1), tab(I,p,ne), tab(J,q,1), tab(J,q,ne), nd, nfl, nsun, G(1,1,1,w), x1, x2, x3)
                   s1 = s1+x1
                   s2 = s2+x2
                   s3 = s3+x3
                Enddo
                A(d,p,q,o1,w) = A(d,p,q,o1,w)+s1*Z(k,w)
                If (knd == KO_SPINMZ) then
                   A(d,p,q,o2,w) = A(d,p,q,o2,w)+s2*Z(k,w)
                   A(d,p,q,o3,w) = A(d,p,q,o3,w)+s3*Z(k,w)
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
    Call add_background(knd, nc, no, ne, tab, nsun, nd, nfl, nw, G, 1.d0, k, ls, Z, nb, na, o1, o3, B)
  End Subroutine Ker_obs_eq

  !> The same at displacement slice it (1 = equal times): A(d,it,no,no2,o1,w), background from GTT.
  Subroutine Ker_obs_tau(knd, nc, no, ne, tab, jc, nsun, nd, nfl, nw, GT0, G0T, G00, GTT, k, ls, Z, it, nt, nb, na, o1, o2, o3, A, B)
    Integer, intent(in) :: knd, nc, no, ne, tab(nc,no,ne), jc(nc,nc), nsun, nd, nfl, nw, k, ls, it, nt, nb, na, o1, o2, o3
    Complex (dp), intent(in) :: GT0(nd,nd,nfl,nw), G0T(nd,nd,nfl,nw), G00(nd,nd,nfl,nw), GTT(nd,nd,nfl,nw), Z(ls,nw)
    Complex (dp), intent(inout) :: A(nc,nt,nb,nb,na,nw), B(nb,na,nw)
    Integer :: w, p, q, d, I, J
    Complex (dp) :: s1, s2, s3, x1, x2, x3
    !$omp target teams distribute parallel do collapse(4) private(I,J,s1,s2,s3,x1,x2,x3) map(OMP_DEV_ALLOC: tab,jc,GT0,G0T,G00,GTT,Z,A) OMP_TARGET_TL
    Do w = 1, nw
       Do q = 1, no
          Do p = 1, no
             Do d = 1, nc
                s1 = (0.d0,0.d0)
                s2 = (0.d0,0.d0)
                s3 = (0.d0,0.d0)
                Do I = 1, nc
                   J = jc(I,d)
                   Call tau_pair(knd, tab(I,p,1), tab(I,p,ne), tab(J,q,1), tab(J,q,ne), nd, nfl, nsun, &
                        & GT0(1,1,1,w), G0T(1,1,1,w), G00(1,1,1,w), GTT(1,1,1,w), x1, x2, x3)
                   s1 = s1+x1
                   s2 = s2+x2
                   s3 = s3+x3
                Enddo
                A(d,it,p,q,o1,w) = A(d,it,p,q,o1,w)+s1*Z(k,w)
                If (knd == KO_SPINMZ) then
                   A(d,it,p,q,o2,w) = A(d,it,p,q,o2,w)+s2*Z(k,w)
                   A(d,it,p,q,o3,w) = A(d,it,p,q,o3,w)+s3*Z(k,w)
                Endif
             Enddo
          Enddo
       Enddo
    Enddo
    Call add_background(knd, nc, no, ne, tab, nsun, nd, nfl, nw, GTT, -1.d0, k, ls, Z, nb, na, o1, o3, B)
  End Subroutine Ker_obs_tau

  !> spin: the sign of the magnetisation; the helpers take the opposite one for equal and for displaced times.
  Subroutine add_background(knd, nc, no, ne, tab, nsun, nd, nfl, nw, G, spin, k, ls, Z, nb, na, o1, o3, B)
    Integer, intent(in) :: knd, nc, no, ne, tab(nc,no,ne), nsun, nd, nfl, nw, k, ls, nb, na, o1, o3
    Complex (dp), intent(in) :: G(nd,nd,nfl,nw), Z(ls,nw)
    Real (dp), intent(in) :: spin
    Complex (dp), intent(inout) :: B(nb,na,nw)
    Integer :: w, p, I
    Complex (dp) :: s
    If (knd /= KO_DEN .and. knd /= KO_SPINMZ .and. knd /= KO_DIMER) Return
    !$omp target teams distribute parallel do collapse(2) private(I,s) map(OMP_DEV_ALLOC: tab,G,Z,B) OMP_TARGET_TL
    Do w = 1, nw
       Do p = 1, no
          s = (0.d0,0.d0)
          Do I = 1, nc
             s = s+background(knd, tab(I,p,1), tab(I,p,ne), nd, nfl, nsun, G(1,1,1,w))
          Enddo
          If (knd == KO_SPINMZ) s = spin*s
          B(p,o1,w) = B(p,o1,w)+s*Z(k,w)
          If (knd == KO_SPINMZ) B(p,o3,w) = B(p,o3,w)+s*Z(k,w)/sqrt(3.d0)
       Enddo
    Enddo
  End Subroutine add_background

  !> s = sum_i (1 - 2 (1 - G(i,i,1)))^nsun x(i) for one walker; x comes from the bosonic fields.
  Subroutine Ker_obs_field_sum(nc, nsun, nd, nfl, G, nx, x, s)
    Integer, intent(in) :: nc, nsun, nd, nfl, nx
    Complex (dp), intent(in) :: G(nd,nd,nfl)
    Real (dp), intent(in) :: x(nx)
    Complex (dp), intent(out) :: s
    Complex (dp) :: a
    Integer :: i
    s = (0.d0,0.d0)
    !$omp target teams distribute parallel do private(a) reduction(+:s) map(tofrom: s) map(to: x) map(OMP_DEV_ALLOC: G) OMP_TARGET_TL
    Do i = 1, nc
       a = (1.d0,0.d0)-2.d0*((1.d0,0.d0)-G(i,i,1))
       s = s+a**nsun*x(i)
    Enddo
  End Subroutine Ker_obs_field_sum

  !> Correlations with weights x(x0+1:,w) of the bosonic fields on the sites 1..nc. parity: x = pairs (nc,nc), then sites (nc),
  !> with a background; else the Green function with the signs x(1:nc) of the sites.
  Subroutine Ker_obs_field_corr(parity, nc, jc, nsun, nd, nfl, nw, G, nx, x0, x, k, ls, Z, nb, na, o, A, B)
    Logical, intent(in) :: parity
    Integer, intent(in) :: nc, jc(nc,nc), nsun, nd, nfl, nw, nx, x0, k, ls, nb, na, o
    Complex (dp), intent(in) :: G(nd,nd,nfl,nw), Z(ls,nw)
    Real (dp), intent(in) :: x(nx,nw)
    Complex (dp), intent(inout) :: A(nc,nb,nb,na,nw), B(nb,na,nw)
    Integer :: w, d, I, J
    Complex (dp) :: s, c, e, y
    !$omp target teams distribute parallel do collapse(2) private(I,J,s,c,e,y) map(OMP_DEV_ALLOC: jc,G,Z,x,A) OMP_TARGET_TL
    Do w = 1, nw
       Do d = 1, nc
          s = (0.d0,0.d0)
          Do I = 1, nc
             J = jc(I,d)
             If (.not. parity) then
                y = -G(J,I,1,w)
                If (I == J) y = y+(1.d0,0.d0)
                y = y*(dble(nsun)*x(x0+I,w)*x(x0+J,w))
             elseif (I == J) then
                y = (1.d0,0.d0)
             else
                c = (1.d0,0.d0)-2.d0*((1.d0,0.d0)-G(I,I,1,w))
                e = (1.d0,0.d0)-2.d0*((1.d0,0.d0)-G(J,J,1,w))
                y = c*e-4.d0*G(J,I,1,w)*G(I,J,1,w)
                y = y**nsun*x(x0+I+nc*(J-1),w)
             Endif
             s = s+y
          Enddo
          A(d,1,1,o,w) = A(d,1,1,o,w)+s*Z(k,w)
       Enddo
    Enddo
    If (.not. parity) Return
    !$omp target teams distribute parallel do private(I,s,c) map(OMP_DEV_ALLOC: G,Z,x,B) OMP_TARGET_TL
    Do w = 1, nw
       s = (0.d0,0.d0)
       Do I = 1, nc
          c = (1.d0,0.d0)-2.d0*((1.d0,0.d0)-G(I,I,1,w))
          s = s+c**nsun*x(x0+nc*nc+I,w)
       Enddo
       B(1,o,w) = B(1,o,w)+s*Z(k,w)
    Enddo
  End Subroutine Ker_obs_field_corr

  !> Diagonals D(i,f,w) = G(i,i,f) of every flavour, and with them the backgrounds of density and spin:
  !> B(p,o,w) += Z(k,w) times the sum over the cells, (ko, oo) = step and accumulator of the density, of the spin, of the total spin.
  Subroutine Ker_obs_diagonal(nc, no, tab, nsun, spin, nd, nfl, nw, G, rf, rm, sg, D, ko, oo, ls, Z, nb, na, B, nr, R)
    Integer, intent(in) :: nc, no, tab(nc,no), nsun, nd, nfl, nw, rf(nfl), rm(nfl), ko(3), oo(3), ls, nb, na, nr
    Real (dp), intent(in) :: spin, sg(nd)
    Complex (dp), intent(in) :: G(nd,nd,nfl,nw), Z(ls,nw)
    Complex (dp), intent(inout) :: D(nd,nfl,nw), B(nb,na,nw), R(OBS_PARTS,nr,nw)       !< R: partial sums, nr >= 2 no
    Integer :: w, p, i, f, c
    Complex (dp) :: s1, s2
    !$omp target teams distribute parallel do collapse(3) map(OMP_DEV_ALLOC: G,rf,rm,sg,D) OMP_TARGET_TL
    Do w = 1, nw
       Do f = 1, nfl
          Do i = 1, nd
             D(i,f,w) = value(i, i, f, nd, nfl, G(1,1,1,w), rf, rm, sg)
          Enddo
       Enddo
    Enddo
    If (all(oo == 0)) Return
    !$omp target teams distribute parallel do collapse(3) private(i,f,s1,s2) map(OMP_DEV_ALLOC: tab,D,R) OMP_TARGET_TL
    Do w = 1, nw
       Do p = 1, no
          Do c = 1, OBS_PARTS
             s1 = (0.d0,0.d0)
             s2 = (0.d0,0.d0)
             Do i = c, nc, OBS_PARTS
                Do f = 1, nfl
                   s1 = s1+((1.d0,0.d0)-D(tab(i,p),f,w))
                Enddo
                If (nfl == 2) s2 = s2+(D(tab(i,p),1,w)-D(tab(i,p),nfl,w))
             Enddo
             R(c,p,w) = s1
             R(c,no+p,w) = s2
          Enddo
       Enddo
    Enddo
    !$omp target teams distribute parallel do collapse(2) private(c,s1,s2) map(to: ko,oo) map(OMP_DEV_ALLOC: Z,B,R) OMP_TARGET_TL
    Do w = 1, nw
       Do p = 1, no
          s1 = (0.d0,0.d0)
          s2 = (0.d0,0.d0)
          Do c = 1, OBS_PARTS
             s1 = s1+R(c,p,w)
             s2 = s2+R(c,no+p,w)
          Enddo
          If (oo(1) > 0) B(p,oo(1),w) = B(p,oo(1),w)+dble(nsun)*s1*Z(ko(1),w)
          If (oo(2) > 0) B(p,oo(2),w) = B(p,oo(2),w)+spin*s2*Z(ko(2),w)
          If (oo(3) > 0) B(p,oo(3),w) = B(p,oo(3),w)+spin*s2*Z(ko(3),w)/sqrt(3.d0)
       Enddo
    Enddo
  End Subroutine Ker_obs_diagonal

  !> Partial sums P(d,b,s,p,q,w) over the cells J of block b, I = ic(J,d) the cell with imj(I,J) = d, of
  !> s = 1 Green, 2 spin SU(N), 3 density, 4 spin of two flavours z, 5 the same xy, for at most two flavours.
  !> Flavour fr follows from fc by the rule m (KR_*; KR_NONE: it is in the memory).
  !> Displaced times: GA = G0T, GB = GT0, DI, DJ = diagonals at the later and the earlier time. Equal times: GA = GB = G.
  Subroutine Ker_obs_pairs(equal, nc, no, tab, ic, nsun, nd, nfl, nw, GA, GB, DI, DJ, fc, fr, m, sg, nblk, P)
    Logical, intent(in) :: equal
    Integer, intent(in) :: nc, no, tab(nc,no), ic(nc,nc), nsun, nd, nfl, nw, fc, fr, m, nblk
    Complex (dp), intent(in) :: GA(nd,nd,nfl,nw), GB(nd,nd,nfl,nw), DI(nd,nfl,nw), DJ(nd,nfl,nw)
    Real (dp), intent(in) :: sg(nd)
    Complex (dp), intent(inout) :: P(nc,nblk,5,no,no,nw)
    Integer :: w, p1, q1, b, d
    !$omp target teams distribute parallel do collapse(5) map(OMP_DEV_ALLOC: tab,ic,GA,GB,DI,DJ,sg,P) OMP_TARGET_TL
    Do w = 1, nw
       Do q1 = 1, no
          Do p1 = 1, no
             Do b = 1, nblk
                Do d = 1, nc
                   Call pair_block(w, q1, p1, b, d, equal, nc, no, tab, ic, nsun, nd, nfl, nw, GA, GB, DI, DJ, fc, fr, m, sg, nblk, P)
                Enddo
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_obs_pairs

  !> One partial sum of Ker_obs_pairs; a routine because amdflang (23.0) gives wrong values for private arrays of a target region.
  Subroutine pair_block(w, q1, p1, b, d, equal, nc, no, tab, ic, nsun, nd, nfl, nw, GA, GB, DI, DJ, fc, fr, m, sg, nblk, P)
    !$omp declare target
    Integer, intent(in) :: w, q1, p1, b, d
    Logical, intent(in) :: equal
    Integer, intent(in) :: nc, no, tab(nc,no), ic(nc,nc), nsun, nd, nfl, nw, fc, fr, m, nblk
    Complex (dp), intent(in) :: GA(nd,nd,nfl,nw), GB(nd,nd,nfl,nw), DI(nd,nfl,nw), DJ(nd,nfl,nw)
    Real (dp), intent(in) :: sg(nd)
    Complex (dp), intent(inout) :: P(nc,nblk,5,no,no,nw)
    Integer :: c, i, j
    Real (dp) :: ns, e, ar, ai, br, bi, cr, ci, er, ei, t, x, y, gr(5), gi(5)
    Complex (dp) :: zi, zj
    ns = dble(nsun)
    Do c = 1, 5
       gr(c) = 0.d0
       gi(c) = 0.d0
    Enddo
    Do c = (b-1)*KO_CELLS+1, min(b*KO_CELLS, nc)
       i = tab(ic(c,d),p1)
       j = tab(c,q1)
       e = 0.d0
       If (equal .and. i == j) e = 1.d0
       ar = dble(GA(j,i,fc,w))-e          ! a = GA(j,i) - delta, b = GB(i,j) of flavour fc
       ai = aimag(GA(j,i,fc,w))
       br = dble(GB(i,j,fc,w))
       bi = aimag(GB(i,j,fc,w))
       x = ar*br-ai*bi
       y = ar*bi+ai*br
       zi = (1.d0,0.d0)-DI(i,1,w)
       zj = (1.d0,0.d0)-DJ(j,1,w)
       If (nfl == 1) then
          gr(1) = gr(1)+merge(ar, br, equal)
          gi(1) = gi(1)+merge(ai, bi, equal)
          gr(2) = gr(2)-x
          gi(2) = gi(2)-y
       else
          If (m == KR_NONE) then
             cr = dble(GA(j,i,fr,w))-e  ! c, e the same of flavour fr
             ci = aimag(GA(j,i,fr,w))
             er = dble(GB(i,j,fr,w))
             ei = aimag(GB(i,j,fr,w))
          elseif (m < KR_PH) then
             cr = ar
             ci = merge(-ai, ai, m > KR_COPY)
             er = br
             ei = merge(-bi, bi, m > KR_COPY)
          else                           ! G_2(j,i) - delta = -s_i s_j op(G_1(i,j)), G_2(i,j) = -s_i s_j op(G_1(j,i) - delta)
             t = -sg(i)*sg(j)
             cr = t*br
             ci = merge(-t, t, m > KR_PH)*bi
             er = t*ar
             ei = merge(-t, t, m > KR_PH)*ai
          Endif
          gr(1) = gr(1)+merge(ar+cr, br+er, equal)
          gi(1) = gi(1)+merge(ai+ci, bi+ei, equal)
          gr(4) = gr(4)-x-(cr*er-ci*ei)+dble((DI(i,1,w)-DI(i,nfl,w))*(DJ(j,1,w)-DJ(j,nfl,w)))
          gi(4) = gi(4)-y-(cr*ei+ci*er)+aimag((DI(i,1,w)-DI(i,nfl,w))*(DJ(j,1,w)-DJ(j,nfl,w)))
          gr(5) = gr(5)-(ar*er-ai*ei)-(cr*br-ci*bi)
          gi(5) = gi(5)-(ar*ei+ai*er)-(cr*bi+ci*br)
          x = x+cr*er-ci*ei
          y = y+cr*ei+ci*er
          zi = zi+(1.d0,0.d0)-DI(i,nfl,w)
          zj = zj+(1.d0,0.d0)-DJ(j,nfl,w)
       Endif
       gr(3) = gr(3)-x+ns*dble(zi*zj)
       gi(3) = gi(3)-y+ns*aimag(zi*zj)
    Enddo
    e = 1.d0/dble(nfl)
    If (equal) e = -ns
    P(d,b,1,p1,q1,w) = cmplx(e*gr(1), e*gi(1), dp)
    P(d,b,2,p1,q1,w) = cmplx(ns*gr(2), ns*gi(2), dp)
    P(d,b,3,p1,q1,w) = cmplx(ns*gr(3), ns*gi(3), dp)
    P(d,b,4,p1,q1,w) = cmplx(gr(4), gi(4), dp)
    P(d,b,5,p1,q1,w) = cmplx(gr(5), gi(5), dp)
  End Subroutine pair_block

  !> A(d,it,p,q,o,w) += Z(k,w) times the partial sums; k = ko(s), o = oo(s) for s = 1..5 and 6 = total spin (z + 2 xy)/3.
  Subroutine Ker_obs_collect(nc, no, nw, nblk, P, ko, oo, ls, Z, it, nt, nb, na, A)
    Integer, intent(in) :: nc, no, nw, nblk, ko(6), oo(6), ls, it, nt, nb, na
    Complex (dp), intent(in) :: P(nc,nblk,5,no,no,nw), Z(ls,nw)
    Complex (dp), intent(inout) :: A(nc,nt,nb,nb,na,nw)
    Integer :: w, p1, q1, s, d, b
    Complex (dp) :: x
    !$omp target teams distribute parallel do collapse(5) private(b,x) map(to: ko,oo) map(OMP_DEV_ALLOC: P,Z,A) OMP_TARGET_TL
    Do w = 1, nw
       Do s = 1, 6
          Do q1 = 1, no
             Do p1 = 1, no
                Do d = 1, nc
                   If (oo(s) > 0) then
                      x = (0.d0,0.d0)
                      Do b = 1, nblk
                         If (s < 6) then
                            x = x+P(d,b,s,p1,q1,w)
                         else
                            x = x+(2.d0*P(d,b,5,p1,q1,w)+P(d,b,4,p1,q1,w))/3.d0
                         Endif
                      Enddo
                      A(d,it,p1,q1,oo(s),w) = A(d,it,p1,q1,oo(s),w)+x*Z(ko(s),w)
                   Endif
                Enddo
             Enddo
          Enddo
       Enddo
    Enddo
  End Subroutine Ker_obs_collect

  !> flavour nfr of G from nfc on i, j = 1..n: ph: delta_ij - X(i,j) op(G(j,i,nfc,w)), else op(G(i,j,nfc,w)); op = conjg if cj
  Subroutine Ker_obs_recon(ph, cj, nfr, nfc, n, nd, nfl, nw, Gm, nx, X)
    Logical, intent(in) :: ph, cj
    Integer, intent(in) :: nfr, nfc, n, nd, nfl, nw, nx
    Complex (Kind=Kind(0.d0)), intent(inout) :: Gm(nd,nd,nfl,nw)
    Real (Kind=Kind(0.d0)), intent(in) :: X(nx)             ! sign table X(n,n) (ph), else unused
    Integer :: i, j, w
    Complex (Kind=Kind(0.d0)) :: z
    !$omp target teams distribute parallel do collapse(3) private(z) map(OMP_DEV_ALLOC: Gm,X) OMP_TARGET_TL
    do w=1,nw
       do j = 1, n
          do i = 1, n
             if (ph) then
                z = Gm(j,i,nfc,w)
                if (cj) z = conjg(z)
                z = -real(X(i + n*(j-1)), kind(0.d0))*z
                if (i == j) z = z + (1.d0, 0.d0)
             else
                z = Gm(i,j,nfc,w)
                if (cj) z = conjg(z)
             endif
             Gm(i,j,nfr,w) = z
          enddo
       enddo
    enddo
  End Subroutine Ker_obs_recon

  !> GT0, G0T of flavour nfr from nfc on i, j = 1..n: ph: G0T_r(i,j) = -X(i,j) op(GT0_c(j,i)), GT0_r(i,j) = -X(i,j) op(G0T_c(j,i));
  !> else GT0_r = op(GT0_c), G0T_r = op(G0T_c)
  Subroutine Ker_obs_recon_tau(ph, cj, nfr, nfc, n, nd, nfl, nw, GT0, G0T, nx, X)
    Logical, intent(in) :: ph, cj
    Integer, intent(in) :: nfr, nfc, n, nd, nfl, nw, nx
    Complex (Kind=Kind(0.d0)), intent(inout) :: GT0(nd,nd,nfl,nw), G0T(nd,nd,nfl,nw)
    Real (Kind=Kind(0.d0)), intent(in) :: X(nx)             ! sign table X(n,n) (ph), else unused
    Integer :: i, j, w
    Complex (Kind=Kind(0.d0)) :: a, b
    Real (Kind=Kind(0.d0)) :: x1
    !$omp target teams distribute parallel do collapse(3) private(a, b, x1) map(OMP_DEV_ALLOC: GT0,G0T,X) OMP_TARGET_TL
    do w=1,nw
       do j = 1, n
          do i = 1, n
             if (ph) then
                a = GT0(j,i,nfc,w); b = G0T(j,i,nfc,w); x1 = -real(X(i + n*(j-1)), kind(0.d0))
             else
                a = G0T(i,j,nfc,w); b = GT0(i,j,nfc,w); x1 = 1.d0
             endif
             if (cj) then
                a = conjg(a); b = conjg(b)
             endif
             G0T(i,j,nfr,w) = x1*a
             GT0(i,j,nfr,w) = x1*b
          enddo
       enddo
    enddo
  End Subroutine Ker_obs_recon_tau

  ! ---- four-point formulas of the bond correlations (Predefined_Obs_Dimer_mod), N_FL = 1 with N_SUN = 2, 4, 6, 8 or N_FL = 2

!> The N_FL = 1, N_SUN = 2 polynomial of Predefined_Obs_dimer_eq and Predefined_Obs_dimer_tau in their 4 x 4 matrix G
  Complex (Kind=Kind(0.d0)) function dimer_poly(G)
    Implicit none
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G(4,4)
    dimer_poly = (1.0 - 2.0*G(1,3)*G(3,1) + G(2,2)*(-2.0 + 4.0*G(1,3)*G(3,1)) - 2.0*G(3,3) -  &
         &  2.0*G(1,4)*G(4,1) + 4.0*G(2,2)*(G(3,3) + G(1,4)*G(4,1)) +                   &
         &  2.0*(2.0*G(1,4)*G(3,3)*G(4,1) - 4.0*G(1,4)*G(2,2)*G(3,3)*G(4,1) -           &
         &  4.0*G(1,4)*G(2,1)*G(4,2) - G(2,4)*G(4,2) +                                  &
         &  8.0*G(1,4)*G(2,1)*G(3,3)*G(4,2) + 2.0*G(2,4)*G(3,3)*G(4,2) +                &
         &  G(2,3)*(G(3,2)*(-1.0 + 8.0*G(1,4)*G(4,1)) -                                 &
         &  4.0*(G(1,4)*G(3,1) + G(3,4))*G(4,2)) -                                      &
         &  4.0*G(1,3)*((G(2,4)*G(3,2) + G(3,4) - 2.0*G(2,2)*G(3,4))*G(4,1) -           &
         &  2.0*G(2,4)*G(3,1)*G(4,2) + G(2,1)*(G(3,2) + 4.0*G(3,4)*G(4,2))) -           &
         &  4.0*(G(2,4)*G(3,2) + G(1,4)*                                                &
         &  (G(3,1) - 2.0*G(2,2)*G(3,1) + 4.0*G(2,1)*G(3,2)) + G(3,4) -                 &
         &  2.0*G(2,2)*G(3,4))*G(4,3)) - 2.0*G(4,4) +                                   &
         &  4.0*(G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 4.0*G(2,1)*G(3,2)) +                  &
         &  G(2,2)*(1.0 - 2*G(1,3)*G(3,1) - 2.0*G(3,3)) + G(3,3))*G(4,4) -              &
         &  8.0*G(1,2)*(G(2,4)*(G(4,1) - 2.0*G(3,3)*G(4,1) + 4.0*G(3,1)*G(4,3)) +       &
         &  G(2,3)*(G(3,1) + 4.0*G(3,4)*G(4,1) - 2.0*G(3,1)*G(4,4)) +                     &
         &  G(2,1)*(1.0 - 8.0*G(3,4)*G(4,3) - 2.0*G(4,4) + G(3,3)*(-2.0+4.0*G(4,4))))  +  &
         &  2.0*G(1,1)*(-((-1.0 + 2.0*G(3,3))*(-1.0 + 2.0*G(2,4)*G(4,2))) + 2.0*G(4,4)  + &
         &  2.0*G(2,2)*(1.0 - 8.0*G(3,4)*G(4,3) - 2.0*G(4,4) + G(3,3)*(-2.0+4.0*G(4,4)))+ &
         &  2.0*(4.0*(G(2,4)*G(3,2) + G(3,4))*G(4,3) - 2.0*G(3,3)*G(4,4) +                &
         &  G(2,3)*(G(3,2) + 4.0*G(3,4)*G(4,2) - 2.0*G(3,2)*G(4,4)))))/4.0
  end function dimer_poly

!> Predefined_Obs_Cotunneling(i_c, i_f, j_c, j_f) for N_FL = 1, N_SUN = 2 on the device (the same expression)
  Complex (Kind=Kind(0.d0)) function cotun_n2(i_c, i_f, j_c, j_f, nd, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i_c, i_f, j_c, j_f, nd
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(3,3)
    G(1,1) = 1.d0 - GTT(i_f,i_f,1); G(1,2) = - G0T(j_c,i_f,1); G(1,3) = - G0T(j_f,i_f,1)
    G(2,1) = - GTT(i_f,i_c,1);      G(2,2) = - G0T(j_c,i_c,1); G(2,3) = - G0T(j_f,i_c,1)
    G(3,1) = - GT0(i_f,j_f,1);      G(3,2) = - G00(j_c,j_f,1); G(3,3) = 1.d0 - G00(j_f,j_f,1)
    cotun_n2 = (32.0*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))  + &
         &    2.0*((-25.*G(1,3)*G(2,2) - 20.*G(1,2)*G(2,3))*G(3,1)  + &
         &       (-48.*G(1,3)*G(2,1) - 95.*G(1,1)*G(2,3))*G(3,2)    + &
         &       (-84.*G(1,2)*G(2,1) - 21.5*G(1,1)*G(2,2))*G(3,3))  + &
         &    8.0*(2*(-4.*G(1,3)*G(2,1) - 10.*G(1,1)*G(2,3))*G(3,2) + &
         &       (-19.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))   + &
         &    2.0*(9.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)  + &
         &       (9.*G(1,3)*G(2,1) + 21.*G(1,1)*G(2,3))*G(3,2)      + &
         &       (18.*G(1,2)*G(2,1) + 7.5*G(1,1)*G(2,2))*G(3,3))    + &
         &    4.0*((5.*G(1,3)*G(2,2) + 4.*G(1,2)*G(2,3))*G(3,1)     + &
         &       (40.*G(1,3)*G(2,1) + 69.*G(1,1)*G(2,3))*G(3,2)     + &
         &       (63.*G(1,2)*G(2,1) + 10.*G(1,1)*G(2,2))*G(3,3)))/4.
  end function cotun_n2

!> the polynomials of Predefined_Obs_dimer_eq / _dimer_tau (one per case; both routines share it) in their 4 x 4
!> matrix G, N_FL = 1, N_SUN = 4, 6, 8 (N_SUN = 2: dimer_poly). Copied from Predefined_Obs_Dimer_mod; any other N_SUN: 0
  Complex (Kind=Kind(0.d0)) function dimer_poly_sun(G, nsun)
    Implicit none
    Integer (Kind=Kind(1_8)) :: nan_bits
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G(4,4)
    Integer, intent(in) :: nsun
       dimer_poly_sun = (0.d0, 0.d0)
    select case (nsun)
    case (4)
       dimer_poly_sun =    +  1.0 - 2.*G(2,2) - G(1,3)*G(3,1) + 2.*G(1,3)*G(2,2)*G(3,1) -  &
         &   8.*G(1,3)*G(2,1)*G(3,2) - G(2,3)*G(3,2) - 2.*G(3,3) + 4.*G(2,2)*G(3,3) - &
         &   G(1,4)*G(4,1) + 2.*G(1,4)*G(2,2)*G(4,1) + 16.*G(1,4)*G(2,3)*G(3,2)*G(4,1) -   &
         &   4.*G(1,3)*G(2,4)*G(3,2)*G(4,1) + 2.*G(1,4)*G(3,3)*G(4,1) -  &
         &   4.*G(1,4)*G(2,2)*G(3,3)*G(4,1) - 8.*G(1,3)*G(3,4)*G(4,1) +  &
         &   16.*G(1,3)*G(2,2)*G(3,4)*G(4,1) - 8.*G(1,4)*G(2,1)*G(4,2) - G(2,4)*G(4,2) -  &
         &   4.*G(1,4)*G(2,3)*G(3,1)*G(4,2) + 16.*G(1,3)*G(2,4)*G(3,1)*G(4,2) + &
         &   16.*G(1,4)*G(2,1)*G(3,3)*G(4,2) + 2.*G(2,4)*G(3,3)*G(4,2) -   &
         &   64.*G(1,3)*G(2,1)*G(3,4)*G(4,2) - 8.*G(2,3)*G(3,4)*G(4,2) -  &
         &   8.*G(1,4)*G(3,1)*G(4,3) + 16.*G(1,4)*G(2,2)*G(3,1)*G(4,3) -  &
         &   64.*G(1,4)*G(2,1)*G(3,2)*G(4,3) - 8.*G(2,4)*G(3,2)*G(4,3) -   &
         &   16.*G(3,4)*G(4,3) + 32.*G(2,2)*G(3,4)*G(4,3) +  &
         &   2.*(-1. + G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 8.*G(2,1)*G(3,2)) + 2.*G(3,3) -  &
         &   2.*G(2,2)*(-1. + G(1,3)*G(3,1) + 2.*G(3,3)))*G(4,4) -   &
         &   8.*G(1,2)*(G(2,4)*(G(4,1) - 2.*G(3,3)*G(4,1) + 8.*G(3,1)*G(4,3)) +  &
         &   G(2,3)*(G(3,1) + 8.*G(3,4)*G(4,1) - 2.*G(3,1)*G(4,4)) +  &
         &   G(2,1)*(2. - 32.*G(3,4)*G(4,3) - 4.*G(4,4) + G(3,3)*(-4. + 8.*G(4,4)))) +  &
         &   2.*G(1,1)*(-((-1. + 2.*G(3,3))*(-1. + G(2,4)*G(4,2))) +   &
         &   8.*(G(2,4)*G(3,2) + 2.*G(3,4))*G(4,3) +   G(2,3)*(8.*G(3,4)*G(4,2) + &
         &   G(3,2)*(1. - 2.*G(4,4))) + 2.*G(4,4) - 4.*G(3,3)*G(4,4) + G(2,2)* &
         &   (2. - 32.*G(3,4)*G(4,3) - 4.*G(4,4) +   G(3,3)*(-4. + 8.*G(4,4))))
    case (6)
       dimer_poly_sun =   (3*(3 - 2*G(1,3)*G(3,1) + G(2,2)*(-6 + 4*G(1,3)*G(3,1)) -  &
         &      2*(12*G(1,3)*G(2,1) + G(2,3))*G(3,2) - 6*G(3,3) - 2*G(1,4)*G(4,1) + &
         &      4*(G(1,4)*(12*G(2,3)*G(3,2) + (1 - 2*G(2,2))*G(3,3)) - &
         &      2*G(1,3)*(G(2,4)*G(3,2) + 3*(1 - 2*G(2,2))*G(3,4)))*G(4,1) + &
         &      4*G(2,2)*(3*G(3,3) + G(1,4)*G(4,1)) + &
         &      2*(-4*G(1,4)*(G(2,3)*G(3,1) + G(2,1)*(3 - 6*G(3,3))) + &
         &      G(2,4)*(-1 + 24*G(1,3)*G(3,1) + 2*G(3,3)) - &
         &      12*(12*G(1,3)*G(2,1) + G(2,3))*G(3,4))*G(4,2) - &
         &      24*(G(2,4)*G(3,2) + G(1,4)* &
         &      ((1 - 2*G(2,2))*G(3,1) + 12*G(2,1)*G(3,2)) + &
         &      3*(1 - 2*G(2,2))*G(3,4))*G(4,3) - 6*G(4,4) + &
         &      4*(G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 12*G(2,1)*G(3,2)) + &
         &      G(2,2)*(3 - 2*G(1,3)*G(3,1) - 6*G(3,3)) + 3*G(3,3))*G(4,4) - &
         &      24*G(1,2)*(G(2,4)*(G(4,1) - 2*G(3,3)*G(4,1) + 12*G(3,1)*G(4,3)) + &
         &      G(2,3)*(G(3,1) + 12*G(3,4)*G(4,1) - 2*G(3,1)*G(4,4)) + &
         &      3*G(2,1)*(1 - 24*G(3,4)*G(4,3) - 2*G(4,4) + &
         &      G(3,3)*(-2 + 4*G(4,4)))) +  &
         &      2*G(1,1)*(-((-1 + 2*G(3,3))*(-3 + 2*G(2,4)*G(4,2))) + &
         &      24*(G(2,4)*G(3,2) + 3*G(3,4))*G(4,3) + &
         &      2*G(2,3)*(12*G(3,4)*G(4,2) + G(3,2)*(1 - 2*G(4,4))) + 6*G(4,4) - &
         &      12*G(3,3)*G(4,4) + 6*G(2,2)*&
         &      (1 - 24*G(3,4)*G(4,3) - 2*G(4,4) + G(3,3)*(-2 + 4*G(4,4))))))/4.
    case (8)
       dimer_poly_sun = 2*(2 - 4*G(2,2) - G(1,3)*G(3,1) + 2*G(1,3)*G(2,2)*G(3,1) - &
         &    16*G(1,3)*G(2,1)*G(3,2) - G(2,3)*G(3,2) - 4*G(3,3) + 8*G(2,2)*G(3,3) - &
         &    G(1,4)*G(4,1) + 2*G(1,4)*G(2,2)*G(4,1) + &
         &    32*G(1,4)*G(2,3)*G(3,2)*G(4,1) - 4*G(1,3)*G(2,4)*G(3,2)*G(4,1) + &
         &    2*G(1,4)*G(3,3)*G(4,1) - 4*G(1,4)*G(2,2)*G(3,3)*G(4,1) - &
         &    16*G(1,3)*G(3,4)*G(4,1) + 32*G(1,3)*G(2,2)*G(3,4)*G(4,1) - &
         &    16*G(1,4)*G(2,1)*G(4,2) - G(2,4)*G(4,2) - &
         &    4*G(1,4)*G(2,3)*G(3,1)*G(4,2) + 32*G(1,3)*G(2,4)*G(3,1)*G(4,2) + &
         &    32*G(1,4)*G(2,1)*G(3,3)*G(4,2) + 2*G(2,4)*G(3,3)*G(4,2) - &
         &    256*G(1,3)*G(2,1)*G(3,4)*G(4,2) - 16*G(2,3)*G(3,4)*G(4,2) - &
         &    16*G(1,4)*G(3,1)*G(4,3) + 32*G(1,4)*G(2,2)*G(3,1)*G(4,3) - &
         &    256*G(1,4)*G(2,1)*G(3,2)*G(4,3) - 16*G(2,4)*G(3,2)*G(4,3) - &
         &    64*G(3,4)*G(4,3) + 128*G(2,2)*G(3,4)*G(4,3) + &
         &    2*(-2 + G(2,3)*G(3,2) + G(1,3)*(G(3,1) + 16*G(2,1)*G(3,2)) + &
         &    4*G(3,3) - 2*G(2,2)*(-2 + G(1,3)*G(3,1) + 4*G(3,3)))*G(4,4) - &
         &    16*G(1,2)*(G(2,4)*(G(4,1) - 2*G(3,3)*G(4,1) + 16*G(3,1)*G(4,3)) + &
         &    G(2,3)*(G(3,1) + 16*G(3,4)*G(4,1) - 2*G(3,1)*G(4,4)) + &
         &    4*G(2,1)*(1 - 32*G(3,4)*G(4,3) - 2*G(4,4) + G(3,3)*(-2 + 4*G(4,4)))) + &
         &    2*G(1,1)*(-((-1 + 2*G(3,3))*(-2 + G(2,4)*G(4,2))) +  &
         &    16*(G(2,4)*G(3,2) + 4*G(3,4))*G(4,3) + &
         &    G(2,3)*(16*G(3,4)*G(4,2) + G(3,2)*(1 - 2*G(4,4))) + 4*G(4,4) - &
         &    8*G(3,3)*G(4,4) + 4*G(2,2)*&
         &    (1 - 32*G(3,4)*G(4,3) - 2*G(4,4) + G(3,3)*(-2 + 4*G(4,4)))))
    case default
       ! device code cannot stop the run: a NaN is unmistakable; eng_corr / eng_tcorr stop the run on the host first
       nan_bits = int(z'7FF8000000000000', kind(1_8))
       dimer_poly_sun = cmplx(transfer(nan_bits, 0.d0), 0.d0, kind(0.d0))
    end select
  end function dimer_poly_sun

!> the N_FL = 2 polynomial of Predefined_Obs_dimer_eq / _dimer_tau in their matrices G1(4,4,flavour) (the host routines
!> use it for every N_SUN). Copied from Predefined_Obs_Dimer_mod
  Complex (Kind=Kind(0.d0)) function dimer_poly_fl2(G1)
    Implicit none
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G1(4,4,2)
    dimer_poly_fl2 =      (-(G1(1,2,2)*G1(2,1,1)) - G1(1,2,1)*G1(2,1,2) -   &
         &    G1(1,2,2)*G1(2,3,1)*G1(3,1,1) - G1(1,2,1)*G1(2,3,2)*G1(3,1,2) -  &
         &    G1(1,3,1)*G1(2,1,2)*G1(3,2,1) - G1(1,3,2)*G1(2,1,1)*G1(3,2,2) +  &
         &    G1(1,2,2)*G1(2,1,1)*G1(3,3,1) + G1(1,2,1)*G1(2,1,2)*G1(3,3,1) +  &
         &    G1(1,2,2)*G1(2,1,1)*G1(3,3,2) + G1(1,2,1)*G1(2,1,2)*G1(3,3,2) -  &
         &    G1(1,2,2)*G1(2,4,1)*G1(4,1,1) +      2*G1(1,4,2)*G1(2,3,1)*G1(3,2,2)*G1(4,1,1) +  &
         &    2*G1(1,2,2)*G1(2,4,1)*G1(3,3,1)*G1(4,1,1) -      2*G1(1,2,2)*G1(2,3,1)*G1(3,4,1)*G1(4,1,1) -  &
         &    ((G1(1,4,1)*(1 - 4*G1(2,3,1)*G1(3,2,1) - 2*G1(3,3,1) +  &
         &            G1(2,2,1)*(-2 + 4*G1(3,3,1))) +  &
         &         2*G1(1,3,1)*(2*G1(2,4,1)*G1(3,2,1) +  &
         &            (1 - 2*G1(2,2,1))*G1(3,4,1)) +  &
         &         2*G1(1,2,1)*(G1(2,4,1)*(1 - 2*G1(3,3,1)) +  &
         &            2*G1(2,3,1)*G1(3,4,1)))*G1(4,1,1))/2. -  &
         &    G1(1,3,1)*G1(3,4,2)*G1(4,1,1) +  &
         &    2*G1(1,3,1)*G1(2,2,1)*G1(3,4,2)*G1(4,1,1) -  &
         &    2*G1(1,2,1)*G1(2,3,1)*G1(3,4,2)*G1(4,1,1) -  &
         &    2*G1(1,2,2)*G1(2,3,1)*G1(3,4,2)*G1(4,1,1) -  &
         &    G1(1,2,1)*G1(2,4,2)*G1(4,1,2) + &
         &    2*G1(1,4,1)*G1(2,3,2)*G1(3,2,1)*G1(4,1,2) +  &
         &    2*G1(1,2,1)*G1(2,4,2)*G1(3,3,2)*G1(4,1,2) -  &
         &    G1(1,3,2)*G1(3,4,1)*G1(4,1,2) +  &
         &    2*G1(1,3,2)*G1(2,2,2)*G1(3,4,1)*G1(4,1,2) -  &
         &    2*G1(1,2,1)*G1(2,3,2)*G1(3,4,1)*G1(4,1,2) -  &
         &    2*G1(1,2,2)*G1(2,3,2)*G1(3,4,1)*G1(4,1,2) -  &
         &    2*G1(1,2,1)*G1(2,3,2)*G1(3,4,2)*G1(4,1,2) -  &
         &    ((G1(1,4,2)*(1 - 4*G1(2,3,2)*G1(3,2,2) - 2*G1(3,3,2) +  &
         &            G1(2,2,2)*(-2 + 4*G1(3,3,2))) +  &
         &         2*G1(1,3,2)*(2*G1(2,4,2)*G1(3,2,2) +  &
         &            (1 - 2*G1(2,2,2))*G1(3,4,2)) +  &
         &         2*G1(1,2,2)*(G1(2,4,2)*(1 - 2*G1(3,3,2)) +  &
         &            2*G1(2,3,2)*G1(3,4,2)))*G1(4,1,2))/2. -  &
         &    G1(1,4,1)*G1(2,1,2)*G1(4,2,1) +  &
         &    2*G1(1,3,1)*G1(2,4,2)*G1(3,1,2)*G1(4,2,1) +  &
         &    2*G1(1,4,1)*G1(2,1,2)*G1(3,3,1)*G1(4,2,1) -    2*G1(1,3,1)*G1(2,1,2)*G1(3,4,1)*G1(4,2,1) +  &
         &    ((G1(2,4,1)*(-1 + 4*G1(1,3,1)*G1(3,1,1) +             G1(1,1,1)*(2 - 4*G1(3,3,1)) + 2*G1(3,3,1)) +  &
         &         G1(1,4,1)*(-4*G1(2,3,1)*G1(3,1,1) +             G1(2,1,1)*(-2 + 4*G1(3,3,1))) -  &
         &         2*(2*G1(1,3,1)*G1(2,1,1) + (1 - 2*G1(1,1,1))*G1(2,3,1))* &
         &          G1(3,4,1))*G1(4,2,1))/2. -     2*G1(1,3,1)*G1(2,1,1)*G1(3,4,2)*G1(4,2,1) - &
         &    2*G1(1,3,1)*G1(2,1,2)*G1(3,4,2)*G1(4,2,1) -     G1(2,3,1)*G1(3,4,2)*G1(4,2,1) +  &
         &    2*G1(1,1,1)*G1(2,3,1)*G1(3,4,2)*G1(4,2,1) -     G1(1,4,2)*G1(2,1,1)*G1(4,2,2) +  &
         &    2*G1(1,3,2)*G1(2,4,1)*G1(3,1,1)*G1(4,2,2) +      2*G1(1,4,2)*G1(2,1,1)*G1(3,3,2)*G1(4,2,2) -  &
         &    2*G1(1,3,2)*G1(2,1,1)*G1(3,4,1)*G1(4,2,2) -      2*G1(1,3,2)*G1(2,1,2)*G1(3,4,1)*G1(4,2,2) - &
         &    G1(2,3,2)*G1(3,4,1)*G1(4,2,2) +     2*G1(1,1,2)*G1(2,3,2)*G1(3,4,1)*G1(4,2,2) - &
         &    2*G1(1,3,2)*G1(2,1,1)*G1(3,4,2)*G1(4,2,2) +     ((G1(2,4,2)*(-1 + 4*G1(1,3,2)*G1(3,1,2) +  &
         &            G1(1,1,2)*(2 - 4*G1(3,3,2)) + 2*G1(3,3,2)) +           G1(1,4,2)*(-4*G1(2,3,2)*G1(3,1,2) + &
         &            G1(2,1,2)*(-2 + 4*G1(3,3,2))) -           2*(2*G1(1,3,2)*G1(2,1,2) + (1 - 2*G1(1,1,2))*G1(2,3,2))*&
         &          G1(3,4,2))*G1(4,2,2))/2. -     2*G1(1,2,2)*G1(2,4,1)*G1(3,1,1)*G1(4,3,1) - &
         &    G1(1,4,2)*G1(3,1,2)*G1(4,3,1) +     2*G1(1,4,2)*G1(2,2,2)*G1(3,1,2)*G1(4,3,1) - &
         &    2*G1(1,2,1)*G1(2,4,2)*G1(3,1,2)*G1(4,3,1) -     2*G1(1,2,2)*G1(2,4,2)*G1(3,1,2)*G1(4,3,1) - &
         &    2*G1(1,4,1)*G1(2,1,2)*G1(3,2,1)*G1(4,3,1) -     2*G1(1,4,2)*G1(2,1,1)*G1(3,2,2)*G1(4,3,1) - &
         &    2*G1(1,4,2)*G1(2,1,2)*G1(3,2,2)*G1(4,3,1) -     G1(2,4,2)*G1(3,2,2)*G1(4,3,1) + &
         &    2*G1(1,1,2)*G1(2,4,2)*G1(3,2,2)*G1(4,3,1) +     2*G1(1,2,2)*G1(2,1,1)*G1(3,4,1)*G1(4,3,1) + &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,4,1)*G1(4,3,1) +     ((-1 + 4*G1(1,2,2)*G1(2,1,2) + G1(1,1,2)*(2 - 4*G1(2,2,2)) + &
         &         2*G1(2,2,2))*G1(3,4,1)*G1(4,3,1))/2. +     ((G1(1,4,1)*((-2 + 4*G1(2,2,1))*G1(3,1,1) - 4*G1(2,1,1)*G1(3,2,1)) + &
         &         G1(1,2,1)*(-4*G1(2,4,1)*G1(3,1,1) + 4*G1(2,1,1)*G1(3,4,1)) +          (-1 + 2*G1(1,1,1))*(2*G1(2,4,1)*G1(3,2,1) + &
         &            (1 - 2*G1(2,2,1))*G1(3,4,1)))*G1(4,3,1))/2. -     G1(3,4,2)*G1(4,3,1) + G1(1,1,1)*G1(3,4,2)*G1(4,3,1) + &
         &    G1(1,1,2)*G1(3,4,2)*G1(4,3,1) +     2*G1(1,2,1)*G1(2,1,1)*G1(3,4,2)*G1(4,3,1) + &
         &    2*G1(1,2,2)*G1(2,1,1)*G1(3,4,2)*G1(4,3,1) +     2*G1(1,2,1)*G1(2,1,2)*G1(3,4,2)*G1(4,3,1) + &
         &    2*G1(1,2,2)*G1(2,1,2)*G1(3,4,2)*G1(4,3,1) +     G1(2,2,1)*G1(3,4,2)*G1(4,3,1) - &
         &    2*G1(1,1,1)*G1(2,2,1)*G1(3,4,2)*G1(4,3,1) +     G1(2,2,2)*G1(3,4,2)*G1(4,3,1) - &
         &    2*G1(1,1,2)*G1(2,2,2)*G1(3,4,2)*G1(4,3,1) -     G1(1,4,1)*G1(3,1,1)*G1(4,3,2) + &
         &    2*G1(1,4,1)*G1(2,2,1)*G1(3,1,1)*G1(4,3,2) -     2*G1(1,2,1)*G1(2,4,1)*G1(3,1,1)*G1(4,3,2) - &
         &    2*G1(1,2,2)*G1(2,4,1)*G1(3,1,1)*G1(4,3,2) -     2*G1(1,2,1)*G1(2,4,2)*G1(3,1,2)*G1(4,3,2) - &
         &    2*G1(1,4,1)*G1(2,1,1)*G1(3,2,1)*G1(4,3,2) -     2*G1(1,4,1)*G1(2,1,2)*G1(3,2,1)*G1(4,3,2) - &
         &    G1(2,4,1)*G1(3,2,1)*G1(4,3,2) +     2*G1(1,1,1)*G1(2,4,1)*G1(3,2,1)*G1(4,3,2) - &
         &    2*G1(1,4,2)*G1(2,1,1)*G1(3,2,2)*G1(4,3,2) - G1(3,4,1)*G1(4,3,2) +   &
         &  G1(1,1,1)*G1(3,4,1)*G1(4,3,2) + G1(1,1,2)*G1(3,4,1)*G1(4,3,2) +     2*G1(1,2,1)*G1(2,1,1)*G1(3,4,1)*G1(4,3,2) + &
         &    2*G1(1,2,2)*G1(2,1,1)*G1(3,4,1)*G1(4,3,2) +     2*G1(1,2,1)*G1(2,1,2)*G1(3,4,1)*G1(4,3,2) + &
         &    2*G1(1,2,2)*G1(2,1,2)*G1(3,4,1)*G1(4,3,2) +     G1(2,2,1)*G1(3,4,1)*G1(4,3,2) - &
         &    2*G1(1,1,1)*G1(2,2,1)*G1(3,4,1)*G1(4,3,2) +     G1(2,2,2)*G1(3,4,1)*G1(4,3,2) - &
         &    2*G1(1,1,2)*G1(2,2,2)*G1(3,4,1)*G1(4,3,2) +     2*G1(1,2,2)*G1(2,1,1)*G1(3,4,2)*G1(4,3,2) + &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,4,2)*G1(4,3,2) +     ((-1 + 4*G1(1,2,1)*G1(2,1,1) + G1(1,1,1)*(2 - 4*G1(2,2,1)) + &
         &         2*G1(2,2,1))*G1(3,4,2)*G1(4,3,2))/2. +     ((G1(1,4,2)*((-2 + 4*G1(2,2,2))*G1(3,1,2) - 4*G1(2,1,2)*G1(3,2,2)) + &
         &         G1(1,2,2)*(-4*G1(2,4,2)*G1(3,1,2) + 4*G1(2,1,2)*G1(3,4,2)) +          (-1 + 2*G1(1,1,2))*(2*G1(2,4,2)*G1(3,2,2) + &
         &            (1 - 2*G1(2,2,2))*G1(3,4,2)))*G1(4,3,2))/2. +     2*((G1(1,3,1)*(0.5 - G1(2,2,1)) + G1(1,2,1)*G1(2,3,1))*G1(3,1,1) + &
         &       ((2*G1(1,3,1)*G1(2,1,1) + (1 - 2*G1(1,1,1))*G1(2,3,1))*G1(3,2,1))/        2. + ((1 - 4*G1(1,2,1)*G1(2,1,1) - 2*G1(2,2,1) + &
         &            G1(1,1,1)*(-2 + 4*G1(2,2,1)))*(-1 + 2*G1(3,3,1)))/8.)*     (-0.5 + G1(4,4,1)) + G1(1,2,2)*G1(2,1,1)*G1(4,4,1) + &
         &    G1(1,2,1)*G1(2,1,2)*G1(4,4,1) +     2*G1(1,2,2)*G1(2,3,1)*G1(3,1,1)*G1(4,4,1) + &
         &    2*G1(1,3,1)*G1(2,1,2)*G1(3,2,1)*G1(4,4,1) -     2*G1(1,2,2)*G1(2,1,1)*G1(3,3,1)*G1(4,4,1) - &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,3,1)*G1(4,4,1) +     ((1 - 4*G1(1,2,2)*G1(2,1,2) - 2*G1(2,2,2) + &
         &         G1(1,1,2)*(-2 + 4*G1(2,2,2)))*(-1 + 2*G1(3,3,1))*       (-1 + 2*G1(4,4,1)))/8. + &
         &    2*((G1(1,3,2)*(0.5 - G1(2,2,2)) + G1(1,2,2)*G1(2,3,2))*G1(3,1,2) + &
         &       ((2*G1(1,3,2)*G1(2,1,2) + (1 - 2*G1(1,1,2))*G1(2,3,2))*G1(3,2,2))/        2. + ((1 - 4*G1(1,2,2)*G1(2,1,2) - 2*G1(2,2,2) + &
         &            G1(1,1,2)*(-2 + 4*G1(2,2,2)))*(-1 + 2*G1(3,3,2)))/8.)*     (-0.5 + G1(4,4,2)) + G1(1,2,2)*G1(2,1,1)*G1(4,4,2) + &
         &    G1(1,2,1)*G1(2,1,2)*G1(4,4,2) +     2*G1(1,2,1)*G1(2,3,2)*G1(3,1,2)*G1(4,4,2) + &
         &    2*G1(1,3,2)*G1(2,1,1)*G1(3,2,2)*G1(4,4,2) -     2*G1(1,2,2)*G1(2,1,1)*G1(3,3,2)*G1(4,4,2) - &
         &    2*G1(1,2,1)*G1(2,1,2)*G1(3,3,2)*G1(4,4,2) +     ((1 - 4*G1(1,2,1)*G1(2,1,1) - 2*G1(2,2,1) + &
         &         G1(1,1,1)*(-2 + 4*G1(2,2,1)))*(-1 + 2*G1(3,3,2))*       (-1 + 2*G1(4,4,2)))/8.)/2.
  end function dimer_poly_fl2

!> the polynomials of Predefined_Obs_Cotunneling in its 3 x 3 matrix G, N_FL = 1, N_SUN = 4, 6, 8 (N_SUN = 2: cotun_n2).
!> Copied from Predefined_Obs_Dimer_mod; any other N_SUN: 0
  Complex (Kind=Kind(0.d0)) function cotun_poly_sun(G, nsun)
    Implicit none
    Integer (Kind=Kind(1_8)) :: nan_bits
    !$omp declare target
    Complex (Kind=Kind(0.d0)), intent(in) :: G(3,3)
    Integer, intent(in) :: nsun
       cotun_poly_sun = (0.d0, 0.d0)
    select case (nsun)
    case (4)
       cotun_poly_sun =  (1024.*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))   + &
         &    4.*((-153.*G(1,3)*G(2,2) - 72.*G(1,2)*G(2,3))*G(3,1)    + &
         &       (-280.*G(1,3)*G(2,1) - 517.*G(1,1)*G(2,3))*G(3,2)    + &
         &       (-459.*G(1,2)*G(2,1) - 70.5*G(1,1)*G(2,2))*G(3,3))   + &
         &    64.*(4.*(-8.*G(1,3)*G(2,1) - 14.*G(1,1)*G(2,3))*G(3,2)  + &
         &       (-54.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))     + &
         &    16.*((17.*G(1,3)*G(2,2) + 8.*G(1,2)*G(2,3))*G(3,1)      + &
         &       (248.*G(1,3)*G(2,1) + 273.*G(1,1)*G(2,3))*G(3,2)     + &
         &       (253.*G(1,2)*G(2,1) + 18.*G(1,1)*G(2,2))*G(3,3))     + &
         &    4.*(25.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)    + &
         &       (25.*G(1,3)*G(2,1) + 65.*G(1,1)*G(2,3))*G(3,2)       + &
         &       (55.*G(1,2)*G(2,1) + 22.5*G(1,1)*G(2,2))*G(3,3)))/16.
    case (6)
       cotun_poly_sun = (7776.*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))    + &
         &    6.*((-481.*G(1,3)*G(2,2) - 156.*G(1,2)*G(2,3))*G(3,1)   + &
         &       (-840.*G(1,3)*G(2,1) - 1507.*G(1,1)*G(2,3))*G(3,2)   + &
         &       (-1342.*G(1,2)*G(2,1) - 147.5*G(1,1)*G(2,2))*G(3,3)) + &
         &    216.*(6*(-12.*G(1,3)*G(2,1) - 18.*G(1,1)*G(2,3))*G(3,2) + &
         &       (-105.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))    + &
         &    36.*((37.*G(1,3)*G(2,2) + 12.*G(1,2)*G(2,3))*G(3,1)     + &
         &       (768.*G(1,3)*G(2,1) + 661.*G(1,1)*G(2,3))*G(3,2)     + &
         &       (619.*G(1,2)*G(2,1) + 26.*G(1,1)*G(2,2))*G(3,3))     + &
         &    6.*(49.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)    + &
         &       (49.*G(1,3)*G(2,1) + 133.*G(1,1)*G(2,3))*G(3,2)      + &
         &       (112.*G(1,2)*G(2,1) + 45.5*G(1,1)*G(2,2))*G(3,3)))/36.
    case (8)
       cotun_poly_sun = (32768*(1.*G(1,1)*G(2,3)*G(3,2) + 1.*G(1,2)*G(2,1)*G(3,3))    + &
         &    8*((-1105.*G(1,3)*G(2,2) - 272.*G(1,2)*G(2,3))*G(3,1)   + &
         &       (-1872.*G(1,3)*G(2,1) - 3305.*G(1,1)*G(2,3))*G(3,2)  + &
         &       (-2949.*G(1,2)*G(2,1) - 252.5*G(1,1)*G(2,2))*G(3,3)) + &
         &    512*(8*(-16.*G(1,3)*G(2,1) - 22.*G(1,1)*G(2,3))*G(3,2)  + &
         &       (-172.*G(1,2)*G(2,1) - 1.5*G(1,1)*G(2,2))*G(3,3))    + &
         &    64*((65.*G(1,3)*G(2,2) + 16.*G(1,2)*G(2,3))*G(3,1)      + &
         &       (1744.*G(1,3)*G(2,1) + 1281.*G(1,1)*G(2,3))*G(3,2)   + &
         &       (1209.*G(1,2)*G(2,1) + 34.*G(1,1)*G(2,2))*G(3,3))    + &
         &    8*(81.*(1.*G(1,3)*G(2,2) + 1.*G(1,2)*G(2,3))*G(3,1)     + &
         &       (81.*G(1,3)*G(2,1) + 225.*G(1,1)*G(2,3))*G(3,2)      + &
         &       (189.*G(1,2)*G(2,1) + 76.5*G(1,1)*G(2,2))*G(3,3)))/64.
    case default
       ! device code cannot stop the run: a NaN is unmistakable; eng_corr / eng_tcorr stop the run on the host first
       nan_bits = int(z'7FF8000000000000', kind(1_8))
       cotun_poly_sun = cmplx(transfer(nan_bits, 0.d0), 0.d0, kind(0.d0))
    end select
  end function cotun_poly_sun


!> the matrices of Predefined_Obs_dimer_eq(i,m,j,n) (GRC(a,b) = delta - G(b,a)) and its value, N_FL = 1 with
!> N_SUN = 4, 6, 8, or N_FL = 2
  Complex (Kind=Kind(0.d0)) function dimer_any(i, m, j, n, nd, nfl, nsun, Gm)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd, nfl, nsun
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)) :: G1(4,4,2)
    Integer :: p(4), a, c, f
    p(1) = i; p(2) = m; p(3) = j; p(4) = n
    do f = 1, min(nfl, 2)
       do a = 1, 4
          do c = 1, 4
             G1(a,c,f) = - Gm(p(c),p(a),f)               ! c >= a: grc(p(a),p(c)); c < a: -gr(p(c),p(a))
             if (c >= a .and. p(a) == p(c)) G1(a,c,f) = G1(a,c,f) + 1.d0
          enddo
       enddo
    enddo
    if (nfl == 1) then
       if (nsun == 2) then
          dimer_any = dimer_poly(G1(:,:,1))
       else
          dimer_any = dimer_poly_sun(G1(:,:,1), nsun)
       endif
    else
       dimer_any = dimer_poly_fl2(G1)
    endif
  end function dimer_any

!> Predefined_Obs_dimer_tau(i,m,j,n), N_FL = 1 with N_SUN = 4, 6, 8, or N_FL = 2 (the matrices of that routine)
  Complex (Kind=Kind(0.d0)) function dimer_tau_any(i, m, j, n, nd, nfl, nsun, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, j, n, nd, nfl, nsun
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,nfl), G0T(nd,nd,nfl), G00(nd,nd,nfl), GTT(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)) :: G1(4,4,2), zmi, zjn
    Integer :: f
    zmi = (0.d0, 0.d0); if (m == i) zmi = (1.d0, 0.d0)
    zjn = (0.d0, 0.d0); if (j == n) zjn = (1.d0, 0.d0)
    do f = 1, min(nfl, 2)
       G1(1,1,f) = 1.d0 - GTT(i,i,f); G1(1,2,f) = zmi - GTT(m,i,f);  G1(1,3,f) = - G0T(j,i,f);       G1(1,4,f) = - G0T(n,i,f)
       G1(2,1,f) = - GTT(i,m,f);      G1(2,2,f) = 1.d0 - GTT(m,m,f); G1(2,3,f) = - G0T(j,m,f);       G1(2,4,f) = - G0T(n,m,f)
       G1(3,1,f) = - GT0(i,j,f);      G1(3,2,f) = - GT0(m,j,f);      G1(3,3,f) = 1.d0 - G00(j,j,f); G1(3,4,f) = zjn - G00(n,j,f)
       G1(4,1,f) = - GT0(i,n,f);      G1(4,2,f) = - GT0(m,n,f);      G1(4,3,f) = - G00(j,n,f);      G1(4,4,f) = 1.d0 - G00(n,n,f)
    enddo
    if (nfl == 1) then
       if (nsun == 2) then
          dimer_tau_any = dimer_poly(G1(:,:,1))
       else
          dimer_tau_any = dimer_poly_sun(G1(:,:,1), nsun)
       endif
    else
       dimer_tau_any = dimer_poly_fl2(G1)
    endif
  end function dimer_tau_any

!> Predefined_Obs_Cotunneling(i_c, i_f, j_c, j_f), N_FL = 1 with N_SUN = 4, 6, 8 (the matrix of that routine; N_FL = 2 has no
!> device form: plan_ok)
  Complex (Kind=Kind(0.d0)) function cotun_any(i_c, i_f, j_c, j_f, nd, nsun, GT0, G0T, G00, GTT)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i_c, i_f, j_c, j_f, nd, nsun
    Complex (Kind=Kind(0.d0)), intent(in) :: GT0(nd,nd,1), G0T(nd,nd,1), G00(nd,nd,1), GTT(nd,nd,1)
    Complex (Kind=Kind(0.d0)) :: G(3,3)
    G(1,1) = 1.d0 - GTT(i_f,i_f,1); G(1,2) = - G0T(j_c,i_f,1); G(1,3) = - G0T(j_f,i_f,1)
    G(2,1) = - GTT(i_f,i_c,1);      G(2,2) = - G0T(j_c,i_c,1); G(2,3) = - G0T(j_f,i_c,1)
    G(3,1) = - GT0(i_f,j_f,1);      G(3,2) = - G00(j_c,j_f,1); G(3,3) = 1.d0 - G00(j_f,j_f,1)
    if (nsun == 2) then
       cotun_any = cotun_n2(i_c, i_f, j_c, j_f, nd, GT0, G0T, G00, GTT)
    else
       cotun_any = cotun_poly_sun(G, nsun)
    endif
  end function cotun_any

!> Predefined_Obs_dimer0_eq(i, m) of G, N_FL = 1 (any N_SUN) or N_FL = 2
  Complex (Kind=Kind(0.d0)) function dimer0_any(i, m, nd, nfl, ns, Gm)
    Implicit none
    !$omp declare target
    Integer, intent(in) :: i, m, nd, nfl
    Real (Kind=Kind(0.d0)), intent(in) :: ns
    Complex (Kind=Kind(0.d0)), intent(in) :: Gm(nd,nd,nfl)
    Complex (Kind=Kind(0.d0)) :: zk, zn
    zk = (0.d0, 0.d0); if (i == m) zk = (1.d0, 0.d0)
    zn = cmplx(ns, 0.d0, kind(0.d0))
    if (nfl == 1) then
       dimer0_any = zn*(0.5d0 - Gm(i,i,1))*(0.5d0 - Gm(m,m,1)) + zn*zn*(zk - Gm(m,i,1))*Gm(i,m,1)
    else
       dimer0_any = (0.5d0 - Gm(i,i,1))*(0.5d0 - Gm(m,m,1)) + (0.5d0 - Gm(i,i,2))*(0.5d0 - Gm(m,m,2)) + &
            &       (2.d0*zk - Gm(m,i,1) - Gm(m,i,2))*(Gm(i,m,1) + Gm(i,m,2))
    endif
  end function dimer0_any

End Module dev_obs_kernels_mod
#endif
