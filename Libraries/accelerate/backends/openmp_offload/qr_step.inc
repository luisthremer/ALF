! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
! Column J_ of the panel of qr_thread: totals, reflector, rows. J_ is a constant and every loop over the columns has constant
! bounds, so that the compiler keeps the small arrays in registers; with a variable index they are in memory and the kernel is
! ten times slower. In a panel of ib < PANEL columns the columns behind the last repeat it, min(l,ib-1), without a branch; they are
! written in falling order, so that the last one keeps its own value. "flush" before a barrier: ifx does not make data in global memory visible to the other threads without it.
      if (J_ < ib) then
        d = i0 + J_
        if (id < nt) then
          do l = 0, PANEL-1
            tp(id + (2*l)*SLOTS) = zr(l)
            tp(id + (2*l+1)*SLOTS) = zi(l)
          enddo
        endif
        OMP_FLUSH
        !$omp barrier
        do q = id, 2*PANEL*(TEAM/FAN)-1, nt     ! no "omp do": in a called routine amdflang does not wait at its end
          k = mod(q, TEAM/FAN)
          xr = 0.d0
          do i = 0, FAN-1                       ! constant bounds: the loads overlap
            xr = xr + merge(tp(k*FAN + i + (q/(TEAM/FAN))*SLOTS), 0.d0, k*FAN + i < nt)
          enddo
          tp(TEAM + k + (q/(TEAM/FAN))*SLOTS) = xr
        enddo
        OMP_FLUSH
        !$omp barrier
        do q = id, 2*PANEL-1, nt
          xr = 0.d0
          do k = 0, TEAM/FAN-1
            xr = xr + tp(TEAM + k + q*SLOTS)
          enddo
          tp(SLOTS-1 + q*SLOTS) = xr
        enddo
        OMP_FLUSH
        !$omp barrier
        do l = 0, PANEL-1
          zr(l) = tp(SLOTS-1 + (2*l)*SLOTS)
          zi(l) = tp(SLOTS-1 + (2*l+1)*SLOTS)
          rr(l) = dble(a(o + d + min(l,ib-1)*lda))
          ri(l) = aimag(a(o + d + min(l,ib-1)*lda))
        enddo
        ar = rr(J_)
        ai = ri(J_)
        beta = ar
        tr = 0.d0
        ti = 0.d0
        pr = 0.d0
        pi = 0.d0
        if (zr(J_) > 0.d0 .or. abs(ai) > 0.d0) then
          beta = -sign(sqrt(ar*ar + ai*ai + zr(J_)), ar)
          tr = (beta - ar)/beta
          ti = -ai/beta
          er = ar - beta
          den = er*er + ai*ai
          pr = er/den
          pi = -ai/den
        endif
        do l = J_+1, PANEL-1                       ! f = conj(tau) v^H a_l
          xr = rr(l) + pr*zr(l) + pi*zi(l)
          xi = ri(l) + pr*zi(l) - pi*zr(l)
          fr(l) = tr*xr + ti*xi
          fi(l) = tr*xi - ti*xr
        enddo
        !$omp barrier
        !$omp master
        tau(1 + w*st + d) = cmplx(tr, ti, dp)
        do l = PANEL-1, J_+1, -1
          a(o + d + min(l,ib-1)*lda) = cmplx(rr(l) - fr(l), ri(l) - fi(l), dp)
        enddo
        a(o + d + J_*lda) = cmplx(beta, 0.d0, dp)
        do l = 0, J_-1
          g(og + l + J_*QR_BLOCK) = cmplx(rr(l) + pr*zr(l) - pi*zi(l), -ri(l) + pr*zi(l) + pi*zr(l), dp)
        enddo
        !$omp end master
        do l = 0, PANEL-1
          zr(l) = 0.d0
          zi(l) = 0.d0
        enddo
        if (id < nt) then
          do i = d+1+id, m-1, nt
            do l = 0, PANEL-1
              rr(l) = dble(a(o + i + min(l,ib-1)*lda))
              ri(l) = aimag(a(o + i + min(l,ib-1)*lda))
            enddo
            xr = rr(J_)*pr - ri(J_)*pi
            xi = rr(J_)*pi + ri(J_)*pr
            rr(J_) = xr
            ri(J_) = xi
            do l = PANEL-1, J_+1, -1
              rr(l) = rr(l) - (xr*fr(l) - xi*fi(l))
              ri(l) = ri(l) - (xr*fi(l) + xi*fr(l))
              a(o + i + min(l,ib-1)*lda) = cmplx(rr(l), ri(l), dp)
            enddo
            a(o + i + J_*lda) = cmplx(xr, xi, dp)
#if J_ < 7
            if (i > d+1) then
              yr = rr(J_+1)
              yi = ri(J_+1)
              do l = 0, J_
                zr(l) = zr(l) + rr(l)*yr + ri(l)*yi
                zi(l) = zi(l) + rr(l)*yi - ri(l)*yr
              enddo
              do l = J_+1, PANEL-1
                zr(l) = zr(l) + yr*rr(l) + yi*ri(l)
                zi(l) = zi(l) + yr*ri(l) - yi*rr(l)
              enddo
            endif
#endif
          enddo
        endif
      endif
#undef J_
