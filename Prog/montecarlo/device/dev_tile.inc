#if 0
   Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.

   The algebra of a tile, written once. A tile is T = G(S,S) for the sites S of a panel of visits, T(:,:,f,w) for flavour f
   and walker w. The including file (dev_tile_kernels_mod) has it twice: inside a target region (TILE_DEVICE: the loops over a
   tile are parallel loops of the team) and on the host, where a model procedure takes part in each decision.

   With D = U (e^x - 1) U^H on the m sites p of a visit:
     TILE_BEGIN    T0 = T, DT = 0, no column yet
     TILE_SOLVE    K = 1 + (1 - T_pp) D,  z = det K,  C = D K^-1 (z = 0: C = 0)
     TILE_APPLY    an accepted visit: T <- T - T(:,p) C (1 - T)(p,:), DT <- (1+D)(1+DT) - 1. The sites of the accepted visits are the
                   columns 1 ... r of the panel, px(k) is the site of column k and km(i) the column of site i
     TILE_FINISH   G' = G - G(:,R) DT K^-1 (1-G)(R,:) with K = 1 + (1 - T0) DT on these sites R. K = P^T L U with row exchange gives
                   M = DT U^-1 for the columns and TA = L^-1 P for the rows. The two are never multiplied: the first pivots take the
                   large part out of each side when G is large, while G M TA G would lose digits with the square of G. T0 and not the
                   recursion for T is used: an accepted ratio near zero makes T large for some visits.
   Names the including file declares: T T0 DT TA TB M_(smax,smax,nfe,nw), X Y(smax,q,nfe,nw), kb km px(smax,nfe,nw), r(nr,nw), tp(*),
   the macros TILE_DM(x) = element x of the matrices D, TILE_S and TILE_M = s and m as array elements (ifx 2025.3 takes a wrong
   trip count for a collapsed parallel loop inside a team whose bound is a private scalar); s, m, o (offset of p in tp), od (offset of D), z, C(q,q), K(q,q), loop indices.
#endif
#if defined(TILE_BEGIN)
          r(f,w) = 0
#ifdef TILE_DEVICE
          !$omp parallel do private(i)
#endif
          Do j = 1, s
             km(j,f,w) = 0
             Do i = 1, s
                T0(i,j,f,w) = T(i,j,f,w)
                DT(i,j,f,w) = zero
             Enddo
          Enddo
#undef TILE_BEGIN

#elif defined(TILE_SOLVE)
          If (m == 1) then
             z = one+(one-T(tp(o+1),tp(o+1),f,w))*TILE_DM(od+1)
             C(1,1) = zero
             If (abs(z) > 0.d0) C(1,1) = TILE_DM(od+1)/z
          else
             Do j = 1, m
                Do i = 1, m
                   c0 = zero
                   Do l = 1, m
                      c0 = c0-T(tp(o+i),tp(o+l),f,w)*TILE_DM(od+l+(j-1)*m)
                   Enddo
                   K(i,j) = c0+TILE_DM(od+i+(j-1)*m)
                   C(i,j) = zero
                Enddo
                K(j,j) = K(j,j)+one
                C(j,j) = one
             Enddo
             z = one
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
          Do l = 1, m
             e = tp(o+l)
             If (km(e,f,w) == 0) then
                r(f,w) = r(f,w)+1
                km(e,f,w) = r(f,w)
                px(r(f,w),f,w) = e
             Endif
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
          If (m == 1) then
             e = tp(o+1)
             c0 = C(1,1)
#ifdef TILE_DEVICE
             !$omp parallel do
#endif
             Do i = 1, s
                X(i,1,f,w) = T(i,e,f,w)*c0
                Y(i,1,f,w) = -T(e,i,f,w)
                If (i == e) Y(i,1,f,w) = Y(i,1,f,w)+one
             Enddo
#ifdef TILE_DEVICE
             !$omp parallel do collapse(2)
#endif
             Do j = 1, TILE_S
                Do i = 1, TILE_S
                   T(i,j,f,w) = T(i,j,f,w)-X(i,1,f,w)*Y(j,1,f,w)
                Enddo
             Enddo
          else
#ifdef TILE_DEVICE
             !$omp parallel do collapse(2) private(c1,l)
#endif
             Do j = 1, TILE_M
                Do i = 1, TILE_S
                   c1 = zero
                   Do l = 1, m
                      c1 = c1+T(i,tp(o+l),f,w)*C(l,j)
                   Enddo
                   X(i,j,f,w) = c1
                   Y(i,j,f,w) = -T(tp(o+j),i,f,w)
                   If (i == tp(o+j)) Y(i,j,f,w) = Y(i,j,f,w)+one
                Enddo
             Enddo
#ifdef TILE_DEVICE
             !$omp parallel do collapse(2) private(c1,l)
#endif
             Do j = 1, TILE_S
                Do i = 1, TILE_S
                   c1 = zero
                   Do l = 1, m
                      c1 = c1+X(i,l,f,w)*Y(j,l,f,w)
                   Enddo
                   T(i,j,f,w) = T(i,j,f,w)-c1
                Enddo
             Enddo
          Endif
#undef TILE_APPLY

#elif defined(TILE_FINISH)
          n_ = r(f,w)
#ifdef TILE_DEVICE
          !$omp parallel do collapse(2) private(l,c1)
#endif
          Do j = 1, r(f,w)
             Do i = 1, r(f,w)
                c1 = zero
                If (i == j) c1 = one
                TB(i,j,f,w) = c1
                c1 = c1+DT(px(i,f,w),px(j,f,w),f,w)
                Do l = 1, n_
                   c1 = c1-T0(px(i,f,w),px(l,f,w),f,w)*DT(px(l,f,w),px(j,f,w),f,w)
                Enddo
                TA(i,j,f,w) = c1
             Enddo
          Enddo
          Do i = 1, n_
             kb(i,f,w) = i
          Enddo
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
             kb(e,f,w) = kb(l,f,w)
             kb(l,f,w) = i
             c0 = one/TA(i,l,f,w)
             e = i
#ifdef TILE_DEVICE
             !$omp parallel do collapse(2) private(c1)
#endif
             Do j = l+1, 2*r(f,w)
                Do i = l+1, r(f,w)
                   c1 = TA(kb(i,f,w),l,f,w)*c0
                   If (j <= n_) then
                      TA(kb(i,f,w),j,f,w) = TA(kb(i,f,w),j,f,w)-c1*TA(e,j,f,w)
                   else
                      TB(kb(i,f,w),j-n_,f,w) = TB(kb(i,f,w),j-n_,f,w)-c1*TB(e,j-n_,f,w)
                   Endif
                Enddo
             Enddo
          Enddo
#ifdef TILE_DEVICE
          !$omp parallel do private(j,l,c1)
#endif
          Do i = 1, n_
             Do j = 1, n_
                c1 = DT(px(i,f,w),px(j,f,w),f,w)
                Do l = 1, j-1
                   c1 = c1-M_(i,l,f,w)*TA(kb(l,f,w),j,f,w)
                Enddo
                M_(i,j,f,w) = c1/TA(kb(j,f,w),j,f,w)
             Enddo
          Enddo
#ifdef TILE_DEVICE
          !$omp parallel do collapse(2)
#endif
          Do j = 1, r(f,w)
             Do i = 1, r(f,w)
                TA(i,j,f,w) = TB(kb(i,f,w),j,f,w)
             Enddo
          Enddo
#undef TILE_FINISH
#else
#error "dev_tile.inc: define the name of one section before the include"
#endif
