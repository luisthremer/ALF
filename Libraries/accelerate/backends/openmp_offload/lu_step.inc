! Column J_ of the panel of lu_panel: pivot, exchange of the rows, elimination. See qr_step.inc for J_ and "flush".
      if (J_ < ib) then
        d = i0 + J_
        if (id < nt) then
          tp(id) = big
          tq(id) = at
        endif
        OMP_FLUSH
        !$omp barrier
        !$omp do
        do k = 0, TEAM/FAN-1
          big = -1.d0
          at = 0
          do i = k*FAN, k*FAN + FAN-1
            if (i < nt) then
              if (tp(i) > big .or. (tp(i) >= big .and. tq(i) < at)) then
                big = tp(i)
                at = tq(i)
              endif
            endif
          enddo
          tp(TEAM + k) = big
          tq(TEAM + k) = at
        enddo
        big = -1.d0
        p = d
        do k = 0, TEAM/FAN-1
          if (tp(TEAM + k) > big .or. (tp(TEAM + k) >= big .and. tq(TEAM + k) < p)) then
            big = tp(TEAM + k)
            p = tq(TEAM + k)
          endif
        enddo
        do l = 0, PANEL-1
          ur(l) = 0.d0
          ui(l) = 0.d0
          rr(l) = 0.d0
          ri(l) = 0.d0
          if (l < ib) then
            ur(l) = dble(a(o + p + l*lda))
            ui(l) = aimag(a(o + p + l*lda))
            rr(l) = dble(a(o + d + l*lda))
            ri(l) = aimag(a(o + d + l*lda))
          endif
        enddo
        !$omp barrier
        ! every thread has the pivot row (u) and row d (r); row d takes u here, row p takes r in the loop
        !$omp master
        ipiv(d+1,w+1) = p + 1
        if (.not. big > 0.d0 .and. stat(w+1) == 0) stat(w+1) = d + 1
        do l = 0, PANEL-1
          if (l < ib) a(o + d + l*lda) = cmplx(ur(l), ui(l), dp)
        enddo
        !$omp end master
        s = max(abs(ur(J_)), abs(ui(J_)))
        yr = 1.d0
        yi = 0.d0
        if (s > 0.d0) then                     ! 1/pivot = (yr, yi)/s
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
              xr(l) = 0.d0
              xi(l) = 0.d0
              if (l < ib .and. i /= p) then
                xr(l) = dble(a(o + i + l*lda))
                xi(l) = aimag(a(o + i + l*lda))
              endif
            enddo
            if (i == p) then
              do l = 0, PANEL-1
                xr(l) = rr(l)
                xi(l) = ri(l)
              enddo
              do l = 0, J_-1
                a(o + i + l*lda) = cmplx(xr(l), xi(l), dp)
              enddo
            endif
            tr = (xr(J_)*yr - xi(J_)*yi)/s
            ti = (xr(J_)*yi + xi(J_)*yr)/s
            a(o + i + J_*lda) = cmplx(tr, ti, dp)
            do l = J_+1, PANEL-1
              xr(l) = xr(l) - (tr*ur(l) - ti*ui(l))
              xi(l) = xi(l) - (tr*ui(l) + ti*ur(l))
              if (l < ib) a(o + i + l*lda) = cmplx(xr(l), xi(l), dp)
            enddo
#if J_ < 7
            tr = abs(xr(J_+1)) + abs(xi(J_+1))
            if (tr > big) then
              big = tr
              at = i
            endif
#endif
          enddo
        endif
      endif
#undef J_
