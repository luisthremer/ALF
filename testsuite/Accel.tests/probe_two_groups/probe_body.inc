! Work of the walker groups glist, steps 1..nsteps. Included twice by probe_mod.F90: DEFER empty (every region
! blocks) and DEFER = nowait depend(inout:tag(g)) (one chain of target tasks per group).
! All regions stand in this one frame, which lives until the last taskwait: a deferred task never outlives
! the dummies it refers to.
    integer :: s, ig, g, w1, w, i, j, k, v, p, a, b
    real(dp) :: zr, zi      ! no private complex: amdflang 23.0.0git copies one (16 bytes) to the device per launch
    do s = 1, nsteps
       a = 1 + mod(s-1, 2); b = 3 - a
       do ig = 1, ng
          g = glist(ig); w1 = (g-1)*wg
          call mark(g, 1, s, 0)
          !$omp target teams distribute parallel do collapse(3) private(zr,zi,k) &
          !$omp& MAPPED(PT,Gr) DEFER
          do w = 1, wg
             do j = 1, n
                do i = 1, n
                   zr = 0.d0; zi = 0.d0
                   do k = 1, n
                      zr = zr + dble(PT(k,i))*dble(Gr(k,j,w1+w,a)) - aimag(PT(k,i))*aimag(Gr(k,j,w1+w,a))
                      zi = zi + dble(PT(k,i))*aimag(Gr(k,j,w1+w,a)) + aimag(PT(k,i))*dble(Gr(k,j,w1+w,a))
                   enddo
                   Gr(i,j,w1+w,b) = cmplx(zr, zi, dp)
                enddo
             enddo
          enddo
          call mark(g, 1, s, 1)
       enddo
       do v = 1, nv
          p = 1 + mod(7*(v-1) + s, n)
          do ig = 1, ng
             g = glist(ig); w1 = (g-1)*wg
             call mark(g, 2, s, 0)
             ! ratio and decision (host = .true.: ratio down, decision on the host, decision up, as ALF does today)
             !$omp target teams distribute parallel do MAPPED1(Gr) map(alloc:R,D) DEFER
             do w = 1, wg
                R(w1+w) = dble(Gr(p,p,w1+w,b))
                D(w1+w) = merge(1.d0, -1.d0, R(w1+w) > 0.d0)*0.1d0/n
             enddo
#ifndef PROBE_ASYNC
             if (host) then
                !$omp target update from(R(w1+1:w1+wg))
                do w = 1, wg
                   D(w1+w) = merge(1.d0, -1.d0, R(w1+w) > 0.d0)*0.1d0/n
                enddo
                !$omp target update to(D(w1+1:w1+wg))
             endif
#endif
             call mark(g, 2, s, 1)
             call mark(g, 3, s, 0)
             !$omp target teams distribute parallel do collapse(2) MAPPED3(Gr,X,Y) DEFER
             do w = 1, wg
                do i = 1, n
                   X(i,w1+w) = Gr(i,p,w1+w,b)
                   Y(i,w1+w) = Gr(p,i,w1+w,b)
                enddo
             enddo
             call mark(g, 3, s, 1)
             call mark(g, 4, s, 0)
             !$omp target teams distribute parallel do collapse(3) &
             !$omp& MAPPED3(Gr,X,Y) map(alloc:D) DEFER
             do w = 1, wg
                do j = 1, n
                   do i = 1, n
                      Gr(i,j,w1+w,b) = Gr(i,j,w1+w,b) + X(i,w1+w)*(D(w1+w)*Y(j,w1+w))
                   enddo
                enddo
             enddo
             call mark(g, 4, s, 1)
          enddo
       enddo
#ifdef PROBE_ASYNC
       if (mod(s, kwait) == 0 .or. s == nsteps) then
          call mark(glist(1), 5, s, 0)
          !$omp taskwait
          call mark(glist(1), 5, s, 1)
       endif
#endif
       ! one host read per step and group where the host has waited anyway
       if (mod(s, kwait) == 0 .or. s == nsteps) then
          do ig = 1, ng
             w1 = (glist(ig)-1)*wg
             !$omp target update from(R(w1+1:w1+wg))
          enddo
       endif
    enddo
