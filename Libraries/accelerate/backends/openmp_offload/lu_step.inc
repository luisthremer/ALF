! Copyright (C) 2026 The ALF project. GPL v3 or later, see LICENSE.
! Column J_ of the panel of lu_panel: pivot, exchange of the rows, elimination. See qr_step.inc for J_, min(l,ib-1) and "flush".
      if (J_ < ib) then
        d = i0 + J_
        if (id < nt) then
          tp(id) = big
          tp(ROW + id) = at
        endif
        OMP_FLUSH
        !$omp barrier
        do k = id, TEAM/FAN-1, nt               ! no "omp do": in a called routine amdflang does not wait at its end
          big = -1.d0
          at = 0
          do i = k*FAN, min(k*FAN + FAN, nt) - 1    ! no constant bound: unrolled, the device linker of LLVM needs minutes for it
            more = tp(i) > big .or. (tp(i) == big .and. int(tp(ROW + i)) < at)
            big = merge(tp(i), big, more)
            at = merge(int(tp(ROW + i)), at, more)
          enddo
          tp(TEAM + k) = big
          tp(ROW + TEAM + k) = at
        enddo
        OMP_FLUSH
        !$omp barrier
        big = -1.d0
        p = d
        do k = 0, (nt-1)/FAN
          more = tp(TEAM + k) > big .or. (tp(TEAM + k) == big .and. int(tp(ROW + TEAM + k)) < p)
          big = merge(tp(TEAM + k), big, more)
          p = merge(int(tp(ROW + TEAM + k)), p, more)
        enddo
        do l = 0, PANEL-1
          ur(l) = dble(a(o + p + min(l,ib-1)*lda))
          ui(l) = aimag(a(o + p + min(l,ib-1)*lda))
          rr(l) = dble(a(o + d + min(l,ib-1)*lda))
          ri(l) = aimag(a(o + d + min(l,ib-1)*lda))
        enddo
        !$omp barrier
        !$omp master                           ! every thread has both rows: exchange them
        ipiv(d+1) = p + 1
        if (.not. big > 0.d0 .and. stat == 0) stat = d + 1
        do l = PANEL-1, 0, -1
          a(o + p + min(l,ib-1)*lda) = cmplx(rr(l), ri(l), dp)
          a(o + d + min(l,ib-1)*lda) = cmplx(ur(l), ui(l), dp)
        enddo
        !$omp end master
        OMP_FLUSH
        !$omp barrier
        den = max(abs(ur(J_)), abs(ui(J_)))
        yr = 1.d0
        yi = 0.d0
        if (big > 0.d0) then                   ! 1/pivot = (yr, yi)/s; big is known to every thread
          s = den
          yr = ur(J_)/s
          yi = -ui(J_)/s
          den = yr*yr + yi*yi
          yr = yr/den
          yi = yi/den
        else
          s = 1.d0
        endif
        big = -1.d0
        at = 0
        if (id < nt) then
          do i = d+1+id, m-1, nt
            do l = 0, PANEL-1
              xr(l) = dble(a(o + i + min(l,ib-1)*lda))
              xi(l) = aimag(a(o + i + min(l,ib-1)*lda))
            enddo
            tr = (xr(J_)*yr - xi(J_)*yi)/s
            ti = (xr(J_)*yi + xi(J_)*yr)/s
            do l = PANEL-1, J_+1, -1
              xr(l) = xr(l) - (tr*ur(l) - ti*ui(l))
              xi(l) = xi(l) - (tr*ui(l) + ti*ur(l))
              a(o + i + min(l,ib-1)*lda) = cmplx(xr(l), xi(l), dp)
            enddo
            a(o + i + J_*lda) = cmplx(tr, ti, dp)
#if J_ < 7
            tr = abs(xr(J_+1)) + abs(xi(J_+1))
            if (transfer(tr, 0_i8) >= INFBITS) tr = huge(tr)
            more = tr > big
            big = merge(tr, big, more)
            at = merge(i, at, more)
#endif
          enddo
        endif
      endif
#undef J_
