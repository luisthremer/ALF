#if 0
   Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.

   The algebra of a tile, written once. A tile is T = G(S,S) for the sites S of a panel of visits, T(:,:,f,w) for flavour f
   and walker w. The including file (dev_tile_kernels_mod) has it twice: on the device (TILE_DEVICE), where all threads of a team run
   the same visits with private scalars, share the loops over a tile and leave the writing of shared scalars to the master thread,
   and on the host, where a model procedure takes part in each decision.

   With D = U (e^x - 1) U^H on the m sites p of a visit and the Green function T_ = T - X Y^T behind the visits before it:
     TILE_BEGIN    no column yet
     TILE_SOLVE    K = 1 + (1 - T_pp) D,  z = det K,  C = D K^-1 (z = 0: C = 0), x1 = the smallest pivot
     TILE_APPLY    an accepted visit appends the columns T_(:,p) C to X and (1 - T_)(p,:) to Y. T stays. The rows smax+1 ... of X and Y
                   are the same recursion started from the unit vectors: G' = G - G(:,R) M L (1-G)(R,:) with M = X(smax+1:,:) and
                   L^T = Y(smax+1:,:), R = the sites px of the columns. The two are never multiplied: M L grows like G, and
                   G M L G would lose digits with the square of G
     TILE_ZERO, TILE_CHANGE   DT = 0 and no site; an accepted visit: DT <- (1+D)(1+DT) - 1, km(site) = 1
     TILE_PIVOT    the same M and L for a tile with a small pivot x1, where the columns of the visits are nearly dependent: from T and
                   DT, (1+DT) = the product of the (1+D), on the different sites R of the accepted visits: K = 1 + (1 - T) DT = P^T L U
                   with row exchange, M = DT U^-1, L^-1 P for the rows
   Names the including file declares: T DT TA TB M_(smax,smax,nfe,nw), X Y(2*smax,smax,nfe,nw), RX RY(smax,smax,nfe,nw): the
   first smax rows of X and Y with the column as first index, DG(smax,2,nfe,nw): the diagonal of T_,
   kb km px(smax,nfe,nw), r(nfe,nw), tp(*), the macros TILE_DM(x) = element x of the matrices D, TILE_SITE(j) = tp(o+j) and TILE_NEXT(nc) = the copy of the
   diagonal that is written (on the device the other one: a thread may still read the present one); s, m, nr columns, nc the present
   diagonal, o (offset of p in tp), od (offset of D), z, x0, x1, C K(q,q), V(q), c0, c1, loop indices.
   TILE_FROM(a), TILE_STEP: the share of a thread in a loop, a+me and the number of threads (host: a and 1), with a barrier behind the
   loop. No "omp do": amdflang (23.0) does not wait at its end in a called routine, and ifx 2025.3 takes a wrong trip count for a
   collapsed loop inside a team whose bound is a private scalar.
#endif
#if defined(TILE_BEGIN)
          Do j = TILE_FROM(1), smax, TILE_STEP
             DG(j,1,f,w) = T(j,j,f,w)
             Do i = 1, smax
                X(smax+i,j,f,w) = zero
                Y(smax+i,j,f,w) = zero
             Enddo
          Enddo
#ifdef TILE_DEVICE
          OMP_FLUSH
          !$omp barrier
#endif
          nr = 0
          nc = 1
          x1 = 1.d0
#undef TILE_BEGIN

#elif defined(TILE_SOLVE)
          If (m == 1) then
             z = one+(one-DG(TILE_SITE(1),nc,f,w))*TILE_DM(od+1)
             x0 = max(abs(real(z,dp)), abs(aimag(z)))      ! abs(z) and D/z with one division each, for every size of z
             x1 = 0.d0
             C(1,1) = zero
             If (x0 > 0.d0) then
                x1 = 1.d0/x0
                c0 = x1*z
                x1 = x1/(real(c0,dp)**2+aimag(c0)**2)
                C(1,1) = TILE_DM(od+1)*(x1*conjg(c0))
                x1 = x0*sqrt(real(c0,dp)**2+aimag(c0)**2)
             Endif
          else
             Do j = 1, m                                   ! T_pp
                Do i = 1, m
                   c0 = T(TILE_SITE(i),TILE_SITE(j),f,w)
                   Do l = 1, nr
                      c0 = c0-RX(l,TILE_SITE(i),f,w)*RY(l,TILE_SITE(j),f,w)
                   Enddo
                   C(i,j) = c0
                Enddo
             Enddo
             Do j = 1, m
                Do i = 1, m
                   c0 = zero
                   Do l = 1, m
                      c0 = c0-C(i,l)*TILE_DM(od+l+(j-1)*m)
                   Enddo
                   K(i,j) = c0+TILE_DM(od+i+(j-1)*m)
                Enddo
                K(j,j) = K(j,j)+one
             Enddo
             Do j = 1, m
                Do i = 1, m
                   C(i,j) = zero
                Enddo
                C(j,j) = one
             Enddo
             z = one
             x1 = abs(K(1,1))
             Do l = 1, m
                e = l
                x0 = abs(K(l,l))
                Do i = l+1, m
                   If (abs(K(i,l)) > x0) then
                      x0 = abs(K(i,l))
                      e = i
                   Endif
                Enddo
                If (e /= l) then
                   z = -z
                   Do j = 1, m
                      c0 = K(l,j)
                      K(l,j) = K(e,j)
                      K(e,j) = c0
                      c0 = C(l,j)
                      C(l,j) = C(e,j)
                      C(e,j) = c0
                   Enddo
                Endif
                z = z*K(l,l)
                If (l == 1 .or. x0 < x1) x1 = x0
                If (x0 > 0.d0) then
                   c0 = one/K(l,l)
                   Do j = 1, m
                      K(l,j) = K(l,j)*c0
                      C(l,j) = C(l,j)*c0
                   Enddo
                   Do i = 1, m
                      If (i /= l) then
                         c0 = K(i,l)
                         Do j = 1, m
                            K(i,j) = K(i,j)-c0*K(l,j)
                            C(i,j) = C(i,j)-c0*C(l,j)
                         Enddo
                      Endif
                   Enddo
                Endif
             Enddo
             Do j = 1, m                                   ! K = K^-1, C = D K
                Do i = 1, m
                   K(i,j) = C(i,j)
                Enddo
             Enddo
             Do j = 1, m
                Do i = 1, m
                   c0 = zero
                   Do l = 1, m
                      c0 = c0+TILE_DM(od+i+(l-1)*m)*K(l,j)
                   Enddo
                   C(i,j) = c0
                Enddo
             Enddo
          Endif
#undef TILE_SOLVE

#elif defined(TILE_APPLY)
#ifdef TILE_DEVICE
          !$omp master
#endif
          Do l = 1, m
             px(nr+l,f,w) = TILE_SITE(l)
          Enddo
#ifdef TILE_DEVICE
          !$omp end master
#endif
          Do i = TILE_FROM(1), s+nr+m, TILE_STEP
             i2 = i
             If (i > s) i2 = smax+i-s
             Do j = 1, m
                e = TILE_SITE(j)
                If (i <= s) then
                   c0 = T(i,e,f,w)
                   c1 = -T(e,i,f,w)
                   If (i == e) c1 = c1+one
                else
                   c0 = zero
                   If (i-s == nr+j) c0 = one
                   c1 = c0
                Endif
                Do l = 1, nr-7, 8                          ! by eight: the loads overlap
                   c0 = c0-(X(i2,l+0,f,w)*RY(l+0,e,f,w)+X(i2,l+1,f,w)*RY(l+1,e,f,w)+X(i2,l+2,f,w)*RY(l+2,e,f,w) &
                        & +X(i2,l+3,f,w)*RY(l+3,e,f,w)+X(i2,l+4,f,w)*RY(l+4,e,f,w)+X(i2,l+5,f,w)*RY(l+5,e,f,w) &
                        & +X(i2,l+6,f,w)*RY(l+6,e,f,w)+X(i2,l+7,f,w)*RY(l+7,e,f,w))
                   c1 = c1+(RX(l+0,e,f,w)*Y(i2,l+0,f,w)+RX(l+1,e,f,w)*Y(i2,l+1,f,w)+RX(l+2,e,f,w)*Y(i2,l+2,f,w) &
                        & +RX(l+3,e,f,w)*Y(i2,l+3,f,w)+RX(l+4,e,f,w)*Y(i2,l+4,f,w)+RX(l+5,e,f,w)*Y(i2,l+5,f,w) &
                        & +RX(l+6,e,f,w)*Y(i2,l+6,f,w)+RX(l+7,e,f,w)*Y(i2,l+7,f,w))
                Enddo
                Do l = nr-mod(nr,8)+1, nr
                   c0 = c0-X(i2,l,f,w)*RY(l,e,f,w)
                   c1 = c1+RX(l,e,f,w)*Y(i2,l,f,w)
                Enddo
                V(j) = c0
                Y(i2,nr+j,f,w) = c1
                If (i <= s) RY(nr+j,i,f,w) = c1
             Enddo
             c1 = zero
             Do j = 1, m
                c0 = zero
                Do l = 1, m
                   c0 = c0+V(l)*C(l,j)
                Enddo
                X(i2,nr+j,f,w) = c0
                If (i <= s) RX(nr+j,i,f,w) = c0
                c1 = c1+c0*Y(i2,nr+j,f,w)
             Enddo
             If (i <= s) DG(i,TILE_NEXT(nc),f,w) = DG(i,nc,f,w)-c1
          Enddo
#ifdef TILE_DEVICE
          OMP_FLUSH
          !$omp barrier
#endif
          nr = nr+m
          nc = TILE_NEXT(nc)
#undef TILE_APPLY

#elif defined(TILE_ZERO)
          Do j = 1, smax
             km(j,f,w) = 0
             Do i = 1, smax
                DT(i,j,f,w) = zero
             Enddo
          Enddo
#undef TILE_ZERO

#elif defined(TILE_CHANGE)
          Do l = 1, m
             km(tp(o+l),f,w) = 1
          Enddo
          Do j = 1, m
             Do i = 1, m
                K(i,j) = DT(tp(o+i),tp(o+j),f,w)+TILE_DM(od+i+(j-1)*m)
                Do l = 1, m
                   K(i,j) = K(i,j)+TILE_DM(od+i+(l-1)*m)*DT(tp(o+l),tp(o+j),f,w)
                Enddo
             Enddo
          Enddo
          Do j = 1, m
             Do i = 1, m
                DT(tp(o+i),tp(o+j),f,w) = K(i,j)
             Enddo
          Enddo
#undef TILE_CHANGE

#elif defined(TILE_PIVOT)
          n_ = 0                                           ! every thread counts: r(f,w) may be kept in a register across the barrier
          Do i = 1, smax
             If (km(i,f,w) /= 0) n_ = n_+1
          Enddo
#ifdef TILE_DEVICE
          !$omp barrier
          !$omp master
#endif
          j = 0
          Do i = 1, smax
             If (km(i,f,w) /= 0) then
                j = j+1
                px(j,f,w) = i
             Endif
          Enddo
          r(f,w) = n_
#ifdef TILE_DEVICE
          !$omp end master
          !$omp barrier
#endif
          Do u = TILE_FROM(0), n_*n_-1, TILE_STEP
             j = u/n_+1
             i = mod(u,n_)+1
             c1 = zero
             If (i == j) c1 = one
             TB(i,j,f,w) = c1
             c1 = c1+DT(px(i,f,w),px(j,f,w),f,w)
             Do l = 1, n_
                c1 = c1-T(px(i,f,w),px(l,f,w),f,w)*DT(px(l,f,w),px(j,f,w),f,w)
             Enddo
             TA(i,j,f,w) = c1
          Enddo
#ifdef TILE_DEVICE
          OMP_FLUSH
          !$omp barrier
#endif
#ifdef TILE_DEVICE
          !$omp master
#endif
          Do i = 1, n_
             kb(i,f,w) = i
          Enddo
#ifdef TILE_DEVICE
          !$omp end master
          !$omp barrier
#endif
          Do l = 1, n_
             e = l
             x0 = abs(TA(kb(l,f,w),l,f,w))
             Do i = l+1, n_
                If (abs(TA(kb(i,f,w),l,f,w)) > x0) then
                   x0 = abs(TA(kb(i,f,w),l,f,w))
                   e = i
                Endif
             Enddo
             i = kb(e,f,w)
             If (e /= l) then
#ifdef TILE_DEVICE
          !$omp barrier
          !$omp master
#endif
             kb(e,f,w) = kb(l,f,w)
             kb(l,f,w) = i
#ifdef TILE_DEVICE
          !$omp end master
          !$omp barrier
#endif
             Endif
             c0 = one/TA(i,l,f,w)
             e = i
             Do u = TILE_FROM(0), (2*n_-l)*(n_-l)-1, TILE_STEP
                j = l+1+u/(n_-l)
                i = l+1+mod(u,n_-l)
                c1 = TA(kb(i,f,w),l,f,w)*c0
                If (j <= n_) then
                   TA(kb(i,f,w),j,f,w) = TA(kb(i,f,w),j,f,w)-c1*TA(e,j,f,w)
                else
                   TB(kb(i,f,w),j-n_,f,w) = TB(kb(i,f,w),j-n_,f,w)-c1*TB(e,j-n_,f,w)
                Endif
             Enddo
#ifdef TILE_DEVICE
          OMP_FLUSH
          !$omp barrier
#endif
          Enddo
          Do i = TILE_FROM(1), n_, TILE_STEP
             Do j = 1, n_
                c1 = DT(px(i,f,w),px(j,f,w),f,w)
                Do l = 1, j-1
                   c1 = c1-M_(i,l,f,w)*TA(kb(l,f,w),j,f,w)
                Enddo
                M_(i,j,f,w) = c1/TA(kb(j,f,w),j,f,w)
             Enddo
          Enddo
#ifdef TILE_DEVICE
          OMP_FLUSH
          !$omp barrier
#endif
          Do j = TILE_FROM(1), smax, TILE_STEP
             Do i = 1, smax
                If (i <= n_ .and. j <= n_) then
                   X(smax+i,j,f,w) = M_(i,j,f,w)
                   Y(smax+i,j,f,w) = TB(kb(j,f,w),i,f,w)
                else
                   X(smax+i,j,f,w) = zero
                   Y(smax+i,j,f,w) = zero
                Endif
             Enddo
          Enddo
#ifdef TILE_DEVICE
          OMP_FLUSH
          !$omp barrier
#endif
#undef TILE_PIVOT
#else
#error "dev_tile.inc: define the name of one section before the include"
#endif
